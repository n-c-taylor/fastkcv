// Exact kriging cross-validation from one Cholesky factorization of C.
//
// With C = R'R (R upper triangular), W = R^{-1} and Wt = W' = R^{-T}
// (lower triangular, the matrix that is stored), C^{-1} = W W' = Wt' Wt. For
// ordinary/universal kriging, B = W'F = Wt F, A = F'C^{-1}F = B'B = S'S and
// G = S^{-T} (C^{-1}F)', so that
//   Q = C^{-1} - C^{-1}F A^{-1} F'C^{-1} = Wt' Wt - G'G.
// Q depends on F only through its column space, and the R side passes an
// orthonormal basis of it (the raw F only for simple kriging, as F beta).
// Only the diagonal blocks Q[I, I] = Wt[, I]' Wt[, I] - G[, I]' G[, I] are
// formed, never the full n x n matrix Q. Storing Wt rather than W makes the
// columns Wt[, I] contiguous in memory. For simple kriging B, S and G are
// empty.
//
// The work is split in two stages so that one factorization can serve many
// fold schemes and responses:
//   prepare: Wt (overwriting a single n x n buffer), B, S, G and the diagonal
//            of Q used by leave-one-out;
//   run:     Qy and the per-fold solves (run_cpp() for a partition into
//            folds, run_buffer_cpp() for buffered leave-one-out, where the
//            hold-out sets overlap and only one point per set is scored).
//
// Errors are returned as a status code (and the position of the offending
// fold) so that the R wrapper raises exactly the same conditions as the R
// engine:
//   1 C not positive definite        4 fold leaves the trend unidentifiable
//   2 F'C^{-1}F numerically singular 5 Q[I, I] numerically singular
//   3 fold contains every observation 6 out of memory
//   7 C not symmetric                 8 C has a non-finite entry
//   9 eigendecomposition failed (nugget path)
// A successful run also returns `weak` and `weak_ev` (see Weak) for the
// R wrapper's warning.

#include <RcppArmadillo.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <vector>

#include "covariance.h"
#include "lapack.h"

namespace {

// Folds whose remaining trend Gram matrix (in the orthonormal basis of F)
// has an eigenvalue below this are declared unidentifiable.
const double ident_tol = 1e-12;
// Below this eigenvalue, a hold-out set of more than one point loses
// accuracy in Q[I, I] (cancellation between (C^{-1})_II and the trend term)
// without a small rcond of C or of Q[I, I], so the first such set is
// reported for a warning. Size-one sets stay accurate.
const double weak_tol = 1e-9;

// `size` (buffered leave-one-out only) is the size of the hold-out set.
Rcpp::List fail(int status, int fold, int size = 0) {
  Rcpp::List out = Rcpp::List::create(Rcpp::Named("status") = status,
                                      Rcpp::Named("fold") = fold);
  if (size > 0) out["size"] = size;
  return out;
}

// Leave-one-out at point i: 0, or the status of its failure (4: the trend
// is not identifiable without i; 5: non-positive diagonal of Q).
int loo_status(const arma::vec& lev, const arma::vec& qdiag, arma::uword i,
               bool simple) {
  if (!simple && 1.0 - lev[i] < ident_tol) return 4;
  if (!(qdiag[i] > 0.0) || !std::isfinite(qdiag[i])) return 5;
  return 0;
}

// Triangular systems must not fall back silently. Below rcond eps,
// Armadillo's solve() without solve_opts::no_approx prints a warning to the
// R console (not an R condition, so R's handlers cannot catch it) and
// returns an approximate (SVD) solution. Every triangular solve therefore
// uses the bool form with no_approx, which returns false instead (the
// LAPACK path is the same, dtrtrs with dtrcon), and the caller maps a
// failure to a status code.
bool solve_tri(arma::mat& X, const arma::mat& A, const arma::mat& B,
               bool upper) {
  return upper ? arma::solve(X, arma::trimatu(A), B, arma::solve_opts::no_approx)
               : arma::solve(X, arma::trimatl(A), B, arma::solve_opts::no_approx);
}

// Inverse of a small symmetric positive definite matrix through its
// Cholesky factor; false if the factorization fails or the factor has
// rcond below eps (inv() with an rcond output: dtrtri, as plain inv(), plus
// dtrcon).
bool fold_inverse(const arma::mat& Qii, arma::mat& V) {
  arma::mat Rq;
  if (!arma::chol(Rq, arma::symmatu(Qii))) return false;
  arma::mat Ri;
  double rc = 0.0;
  if (!arma::inv(Ri, rc, arma::trimatu(Rq)) || !(rc >= DBL_EPSILON)) {
    return false;
  }
  V = Ri * Ri.t();
  return true;
}

// The first hold-out set (1-based position, 0 if none) that leaves the trend
// barely identifiable, and its eigenvalue.
struct Weak {
  int pos = 0;
  double ev = 0.0;
};

// Is the trend identifiable from the rows of F outside `idx`? U is an
// orthonormal basis of the column space of F, so this holds exactly when
// U[-idx, ]' U[-idx, ] is nonsingular. Computed from the smaller of the fold
// and its complement. Set `pos` is recorded in `weak` if it is the first
// with more than one point and an eigenvalue below weak_tol.
bool identifiable(const arma::mat& U, const arma::uvec& idx, int pos,
                  Weak& weak) {
  const arma::uword n = U.n_rows, p = U.n_cols;
  arma::mat Gm;
  if (2 * idx.n_elem <= n) {
    arma::mat Ui = U.rows(idx);
    Gm = arma::eye(p, p) - Ui.t() * Ui;
  } else {
    std::vector<char> in(n, 0);
    for (arma::uword i : idx) in[i] = 1;
    arma::uvec rest(n - idx.n_elem);
    arma::uword r = 0;
    for (arma::uword i = 0; i < n; ++i) {
      if (!in[i]) rest[r++] = i;
    }
    arma::mat Ur = U.rows(rest);
    Gm = Ur.t() * Ur;
  }
  const double ev = arma::eig_sym(arma::symmatu(Gm)).min();
  if (ev < ident_tol) return false;
  if (ev < weak_tol && idx.n_elem > 1 && weak.pos == 0) {
    weak.pos = pos;
    weak.ev = ev;
  }
  return true;
}

void add_weak(Rcpp::List& out, const Weak& weak) {
  out["weak"] = weak.pos;
  out["weak_ev"] = weak.ev;
}

// Q y for ordinary/universal kriging, Q (y - F beta) for simple kriging,
// with C^{-1} = Wt' Wt. `ok` is false if the solve with S fails (rcond(S) <
// eps, which the prepare stage already rejects; a backstop for modified
// prepared objects). `Beta` is p x 1 (shared by every column of Y) or
// p x T (column t for response t); F * Beta.col(t) is a gemv per column, as
// for a single response.
arma::mat compute_Qy(const arma::mat& Wt, const arma::mat& B,
                     const arma::mat& S, const arma::mat& G,
                     const arma::mat& F, const arma::mat& Y, bool simple,
                     const arma::mat& Beta, bool& ok) {
  ok = true;
  if (simple) {
    arma::mat Yt = Y;
    if (Beta.n_cols == 1) {
      Yt.each_col() -= F * arma::vec(Beta.unsafe_col(0));
    } else {
      for (arma::uword t = 0; t < Yt.n_cols; ++t) {
        Yt.col(t) -= F * arma::vec(Beta.unsafe_col(t));
      }
    }
    return Wt.t() * (Wt * Yt);
  }
  arma::mat Z = Wt * Y;
  arma::mat X;
  ok = solve_tri(X, S.t(), B.t() * Z, false);
  if (!ok) return X;
  return Wt.t() * Z - G.t() * X;
}

// Columns `idx` (sorted) of the lower triangular Wt, rows c..n-1 only: with
// c = min(idx), the rows above c are zero in every gathered column. Each
// column segment is contiguous.
arma::mat gather_cols(const arma::mat& Wt, const arma::uvec& idx) {
  const arma::uword n = Wt.n_rows, c = idx[0], m = idx.n_elem;
  arma::mat Wi(n - c, m);
  for (arma::uword a = 0; a < m; ++a) {
    std::copy(Wt.colptr(idx[a]) + c, Wt.colptr(idx[a]) + n, Wi.colptr(a));
  }
  return Wi;
}

// Q[I, I] = Wt[, I]' Wt[, I] - G[, I]' G[, I].
arma::mat q_block(const arma::mat& Wt, const arma::mat& G,
                  const arma::uvec& idx, bool simple) {
  arma::mat Wi = gather_cols(Wt, idx);
  arma::mat Qii = Wi.t() * Wi;
  if (!simple) {
    arma::mat Gi = G.cols(idx);
    Qii -= Gi.t() * Gi;
  }
  return Qii;
}

// Single entry Q[j, k], j <= k: the columns of Wt are zero above their own
// index, so only rows k..n-1 contribute.
double q_entry(const arma::mat& Wt, const arma::mat& G, arma::uword j,
               arma::uword k, bool simple) {
  const arma::uword n = Wt.n_rows;
  const double* a = Wt.colptr(j);
  const double* b = Wt.colptr(k);
  // Four independent partial sums: a single running sum is limited by the
  // latency of each add (the compiler may not reorder a floating-point
  // reduction), and this loop dominates the cost of the pair cache.
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  arma::uword r = std::max(j, k);
  for (; r + 4 <= n; r += 4) {
    s0 += a[r] * b[r];
    s1 += a[r + 1] * b[r + 1];
    s2 += a[r + 2] * b[r + 2];
    s3 += a[r + 3] * b[r + 3];
  }
  for (; r < n; ++r) s0 += a[r] * b[r];
  double s = (s0 + s1) + (s2 + s3);
  if (!simple) s -= arma::dot(G.col(j), G.col(k));
  return s;
}

// Solves Q[I, I] x = e_pos through the Cholesky factor of Q[I, I], giving
// the row of Q[I, I]^{-1} for the scored point; false if the factorization
// fails or either triangular solve has rcond below eps.
bool solve_unit(const arma::mat& Qii, arma::uword pos, arma::vec& x) {
  arma::mat Rq;
  if (!arma::chol(Rq, arma::symmatu(Qii))) return false;
  arma::mat e(Qii.n_rows, 1, arma::fill::zeros);
  e[pos] = 1.0;
  arma::mat z, xm;
  if (!solve_tri(z, Rq.t(), e, false)) return false;
  if (!solve_tri(xm, Rq, z, true)) return false;
  x = arma::vectorise(xm);
  return true;
}

// 1-norm (largest absolute column sum) of the symmetric n x n matrix whose
// upper triangle is in `a`.
double norm1_upper(const double* a, std::size_t n) {
  std::vector<double> colsum(n, 0.0);
  for (std::size_t j = 0; j < n; ++j) {
    const double* col = a + j * n;
    double s = std::fabs(col[j]);
    for (std::size_t i = 0; i < j; ++i) {
      s += std::fabs(col[i]);
      colsum[i] += std::fabs(col[i]);
    }
    colsum[j] += s;
  }
  double norm = 0.0;
  for (double c : colsum) norm = std::max(norm, c);
  return norm;
}

// Factorizes the covariance matrix held in the upper triangle of `Wr` in
// place (the strict lower triangle is never read) and returns the prepared
// object, or a failure status. With C = R'R, the buffer ends up holding
// Wt = R^{-T} (lower triangular), so that C^{-1} = Wt' Wt and the rows of
// W = R^{-1} needed for Q[I, I] are contiguous columns of Wt.
Rcpp::List factor_inplace(Rcpp::NumericMatrix& Wr, const arma::mat& F,
                          bool simple) {
  const int n = Wr.nrow();
  // dpocon needs the 1-norm of C, which is lost once dpotrf overwrites it.
  const double anorm = norm1_upper(Wr.begin(), n);
  if (chol_upper_inplace(Wr.begin(), n) != 0) return fail(1, 0);
  // Estimated reciprocal condition number of C: predictions and variances
  // lose about log10(1 / rcond) digits. The R side warns when it is small.
  const double rcond = chol_rcond_upper(Wr.begin(), n, anorm);
  if (tri_inverse_upper_inplace(Wr.begin(), n) != 0) return fail(1, 0);
  // One pass in cache blocks: move R^{-1} from the upper into the lower
  // triangle (Wt = R^{-T}), zero the upper one, and accumulate the diagonal
  // of C^{-1}, qdiag[i] = sum_j R^{-1}[i, j]^2 (the squared norm of column i
  // of Wt). std::size_t, not arma::uword (32 bits here), so that i + j n
  // cannot wrap. dtrtri on the upper triangle rather than dtrtri("L") on a
  // lower factor (no transpose needed): reference LAPACK's lower dtrtri is
  // about 25% slower, which costs more than this pass.
  double* w = Wr.begin();
  const std::size_t N = n, bs = 64;
  arma::vec qdiag(n, arma::fill::zeros);
  for (std::size_t jb = 0; jb < N; jb += bs) {
    for (std::size_t ib = 0; ib <= jb; ib += bs) {
      const std::size_t jmax = std::min(jb + bs, N);
      for (std::size_t j = jb; j < jmax; ++j) {
        const std::size_t imax = std::min(ib + bs, j + 1);
        for (std::size_t i = ib; i < imax; ++i) {
          const double v = w[i + j * N];
          qdiag[i] += v * v;
          if (i != j) {
            w[j + i * N] = v;
            w[i + j * N] = 0.0;
          }
        }
      }
    }
  }
  arma::mat Wt(w, n, n, false, true);

  arma::mat B, S, G;
  if (!simple) {
    // F is an orthonormal basis of the trend here (trend_basis() in R), so
    // cond(B'B) <= cond(C). A factor S with rcond below eps would make the
    // solves with it inaccurate, so it is refused (status 2) rather than
    // passed to an approximate solution.
    B = Wt * F;
    if (!arma::chol(S, arma::symmatu(B.t() * B))) return fail(2, 0);
    // rcond of S' (1-norm), the matrix that solve() below works with.
    const double rc = arma::rcond(arma::mat(S.t()));
    if (!(rc >= DBL_EPSILON)) return fail(2, 0);
    if (!solve_tri(G, S.t(), (Wt.t() * B).t(), false)) return fail(2, 0);
    qdiag -= arma::sum(arma::square(G), 0).t();
  }
  return Rcpp::List::create(
      Rcpp::Named("status") = 0, Rcpp::Named("Wt") = Wr,
      Rcpp::Named("B") = B, Rcpp::Named("S") = S, Rcpp::Named("G") = G,
      Rcpp::Named("qdiag") =
          Rcpp::NumericVector(qdiag.begin(), qdiag.end()),
      Rcpp::Named("rcond") = rcond);
}

// Points within `radius` of point i (Euclidean), from candidates sorted by
// x: `ord` holds point indices and `xs` their x coordinates. Appends to
// `out` in arbitrary order. The x window is widened by a few ulps: x[i] +
// radius is rounded independently of the distance test, and without the
// slack a point at distance about `radius` could be dropped here although
// the test accepts it (and accepts i from that point's side).
void neighbors(const arma::vec& x, const arma::vec& y, const arma::uvec& ord,
                const arma::vec& xs, arma::uword i, double radius,
                std::vector<arma::uword>& out) {
  const double w = radius + 4.0 * DBL_EPSILON * (std::fabs(x[i]) + radius);
  const double* lo = std::lower_bound(xs.begin(), xs.end(), x[i] - w);
  const double* hi = std::upper_bound(xs.begin(), xs.end(), x[i] + w);
  for (arma::uword k = lo - xs.begin(); k < arma::uword(hi - xs.begin());
       ++k) {
    const arma::uword j = ord[k];
    const double dx = x[j] - x[i], dy = y[j] - y[i];
    if (j == i || std::sqrt(dx * dx + dy * dy) <= radius) out.push_back(j);
  }
}

// Checks the n x n column-major matrix `a`: 0 if every entry is finite and
// it is symmetric up to 1e-8 times its largest diagonal entry, else the
// failure status (8 a non-finite entry, 7 asymmetric). dpotrf reads only
// the upper triangle, so an asymmetric matrix would otherwise be used
// silently, and some LAPACK builds (OpenBLAS) do not flag a NaN on the
// diagonal. Visits the pairs in cache blocks without allocating.
int check_matrix(const double* a, std::size_t n) {
  double dmax = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    const double d = a[j + j * n];
    if (!std::isfinite(d)) return 8;
    dmax = std::max(dmax, std::fabs(d));
  }
  const double tol = 1e-8 * dmax;
  bool symmetric = true;
  const std::size_t bs = 64;
  for (std::size_t jb = 0; jb < n; jb += bs) {
    for (std::size_t ib = 0; ib <= jb; ib += bs) {
      const std::size_t jmax = std::min(jb + bs, n);
      for (std::size_t j = jb; j < jmax; ++j) {
        const std::size_t imax = std::min(ib + bs, j);
        for (std::size_t i = ib; i < imax; ++i) {
          const double u = a[i + j * n], l = a[j + i * n];
          if (!std::isfinite(u) || !std::isfinite(l)) return 8;
          if (!(std::fabs(u - l) <= tol)) symmetric = false;
        }
      }
    }
  }
  return symmetric ? 0 : 7;
}


}  // namespace

// Builds the covariance matrix of `coords` directly in the buffer that is
// then factorized, so only one n x n matrix is ever allocated.
// [[Rcpp::export]]
Rcpp::List prepare_model_cpp(const Rcpp::NumericMatrix& coords,
                             const Rcpp::IntegerVector& type,
                             const Rcpp::NumericVector& psill,
                             const Rcpp::NumericVector& range,
                             const Rcpp::NumericVector& kappa,
                             const Rcpp::NumericVector& ang1,
                             const Rcpp::NumericVector& anis1,
                             const arma::mat& F, bool simple) {
  try {
    std::vector<fastkcv::Component> comp =
        fastkcv::make_components(type, psill, range, kappa, ang1, anis1);
    Rcpp::NumericMatrix W(Rcpp::no_init(coords.nrow(), coords.nrow()));
    fastkcv::fill_cov_upper(W.begin(), coords, comp);
    return factor_inplace(W, F, simple);
  } catch (std::bad_alloc&) {
    return fail(6, 0);
  }
}

// Factorizes a user-supplied covariance matrix; C itself is not modified.
// [[Rcpp::export]]
Rcpp::List prepare_matrix_cpp(const Rcpp::NumericMatrix& C,
                              const arma::mat& F, bool simple) {
  try {
    // One explicit copy into an uninitialized matrix, so the peak is two
    // n x n matrices (C and the factor).
    const int n = C.nrow();
    const int status = check_matrix(C.begin(), n);
    if (status != 0) return fail(status, 0);
    Rcpp::NumericMatrix W(Rcpp::no_init(n, n));
    std::copy(C.begin(), C.end(), W.begin());
    return factor_inplace(W, F, simple);
  } catch (std::bad_alloc&) {
    return fail(6, 0);
  }
}

// Cross-validation residuals and variances for one fold scheme, from a
// prepared factorization. `fold_idx` is a list of 0-based row indices, one
// element per fold, in the order in which folds are checked. With
// `return_cov`, the result also holds `cov`: per fold, Q[I, I]^{-1} with
// rows and columns in increasing row order.
// [[Rcpp::export]]
Rcpp::List run_cpp(const Rcpp::NumericMatrix& Wr, const arma::mat& B,
                   const arma::mat& S, const arma::mat& G,
                   const arma::mat& U, const arma::vec& qdiag,
                   const arma::mat& F, const arma::mat& Y,
                   const Rcpp::List& fold_idx, bool simple,
                   const arma::mat& beta, bool return_cov) {
  try {
    const int n = Wr.nrow();
    const arma::uword T = Y.n_cols;
    const int nf = fold_idx.size();
    const arma::mat Wt(const_cast<double*>(Wr.begin()), n, n, false, true);

    bool qy_ok;
    const arma::mat Qy = compute_Qy(Wt, B, S, G, F, Y, simple, beta, qy_ok);
    if (!qy_ok) return fail(2, 0);

    arma::mat pred(n, T);
    arma::vec var(n);
    Rcpp::List cov(return_cov ? nf : 0);

    Weak weak;
    bool loo = true;
    for (int f = 0; f < nf && loo; ++f) {
      loo = Rcpp::as<Rcpp::IntegerVector>(fold_idx[f]).size() == 1;
    }

    if (loo) {
      if (n == 1) return fail(3, 1);
      arma::vec lev;
      if (!simple) lev = arma::sum(arma::square(U), 1);
      for (int f = 0; f < nf; ++f) {
        const int i = Rcpp::as<Rcpp::IntegerVector>(fold_idx[f])[0];
        const int status = loo_status(lev, qdiag, i, simple);
        if (status != 0) return fail(status, f + 1);
        var[i] = 1.0 / qdiag[i];
        pred.row(i) = Y.row(i) - Qy.row(i) / qdiag[i];
        if (return_cov) cov[f] = Rcpp::NumericMatrix(1, 1, &var[i]);
      }
    } else {
      for (int f = 0; f < nf; ++f) {
        Rcpp::IntegerVector iv = fold_idx[f];
        arma::uvec idx = arma::sort(Rcpp::as<arma::uvec>(iv));
        if (idx.n_elem == static_cast<arma::uword>(n)) return fail(3, f + 1);
        if (!simple && !identifiable(U, idx, f + 1, weak)) {
          return fail(4, f + 1);
        }
        arma::mat Qii = q_block(Wt, G, idx, simple);
        arma::mat V;
        if (!fold_inverse(Qii, V)) return fail(5, f + 1);
        pred.rows(idx) = Y.rows(idx) - V * Qy.rows(idx);
        var.elem(idx) = V.diag();
        if (return_cov) cov[f] = V;
        Rcpp::checkUserInterrupt();
      }
    }
    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("status") = 0, Rcpp::Named("pred") = pred,
        Rcpp::Named("var") = Rcpp::NumericVector(var.begin(), var.end()));
    if (return_cov) out["cov"] = cov;
    add_weak(out, weak);
    return out;
  } catch (std::bad_alloc&) {
    return fail(6, 0);
  }
}

// Buffered leave-one-out: for every target point i, the hold-out set is
// I = {j : ||s_j - s_i|| <= radius} (Euclidean distance on the coordinates,
// over all points) and only i is scored. The sets overlap, so this is not a
// partition and cannot go through run_cpp(). A set of size one uses the
// leave-one-out formulas, so radius 0 reproduces run_cpp() exactly.
//
// Q[I, I] comes from one of two strategies (`method`: 0 auto, 1 pairs,
// 2 points):
//   points: per target, gather the m columns of Wt and form the block,
//           about m^2 (n - min I) flops each;
//   pairs:  every pair of points that share a hold-out set lies within
//           2 radius, so Q[j, k] is computed once for all such pairs (about
//           n - k flops each) and cached (12 bytes per pair); each block is
//           then assembled from the cache by a merge walk per row.
// Auto picks the cheaper by flop count among the strategies whose memory
// fits in `max_bytes` together with the hold-out sets (4 bytes per member):
// points needs 8 ((n - min I) m + m^2) bytes for the gathered columns and
// Q[I, I], pairs the cache plus 16 m^2 bytes for Q[I, I] and its factor, for
// the largest scored set. Status 6 if neither fits. The forced methods
// (tests only) ignore the budget.
//
// Errors are reported for the first failing target in `targets` order. On
// failure, `fold` is the 1-based point and `size` the size of its set.
// [[Rcpp::export]]
Rcpp::List run_buffer_cpp(const Rcpp::NumericMatrix& Wr, const arma::mat& B,
                          const arma::mat& S, const arma::mat& G,
                          const arma::mat& U, const arma::vec& qdiag,
                          const arma::mat& F, const arma::mat& Y,
                          const arma::mat& coords, double radius,
                          const arma::uvec& targets, bool simple,
                          const arma::mat& beta, int method,
                          double max_bytes) {
  try {
    const arma::uword n = Wr.nrow();
    const arma::uword T = Y.n_cols;
    const arma::uword nt = targets.n_elem;
    const arma::mat Wt(const_cast<double*>(Wr.begin()), n, n, false, true);

    arma::vec lev;
    if (!simple) lev = arma::sum(arma::square(U), 1);
    const arma::vec x = coords.col(0), y = coords.col(1);
    const arma::uvec ord = arma::sort_index(x);
    const arma::vec xs = x.elem(ord);

    // Hold-out sets of all targets (sorted), as offsets into `members`.
    std::vector<arma::uword> members, buf;
    std::vector<std::size_t> off(nt + 1, 0);
    for (arma::uword t = 0; t < nt; ++t) {
      buf.clear();
      neighbors(x, y, ord, xs, targets[t], radius, buf);
      std::sort(buf.begin(), buf.end());
      members.insert(members.end(), buf.begin(), buf.end());
      off[t + 1] = members.size();
      // Stop before the sets alone outgrow the budget.
      if (method == 0 &&
          double(members.capacity()) * sizeof(arma::uword) > max_bytes) {
        return fail(6, 0);
      }
      if (t % 256 == 0) Rcpp::checkUserInterrupt();
    }
    auto set_of = [&](arma::uword t) {
      arma::uvec idx(off[t + 1] - off[t]);
      for (std::size_t a = off[t]; a < off[t + 1]; ++a) {
        idx[a - off[t]] = members[a];
      }
      return idx;
    };

    // Statuses 3 and 4 (and 5 for sets of size one) for every target, so
    // that the first failing target in order is reported.
    arma::uword first_fail = nt;
    int fail_status = 0;
    Weak weak;
    double cost_points = 0.0, bytes_points = 0.0, m_max = 0.0;
    for (arma::uword t = 0; t < nt && first_fail == nt; ++t) {
      const arma::uword i = targets[t], m = off[t + 1] - off[t];
      if (m == n) {
        first_fail = t;
        fail_status = 3;
      } else if (m == 1) {
        fail_status = loo_status(lev, qdiag, i, simple);
        if (fail_status != 0) first_fail = t;
      } else {
        if (!simple && !identifiable(U, set_of(t), int(t + 1), weak)) {
          first_fail = t;
          fail_status = 4;
        }
        cost_points += double(m) * m * (n - members[off[t]]);
        if (first_fail == nt) {
          bytes_points = std::max(
              bytes_points, 8.0 * m * (double(n - members[off[t]]) + m));
          m_max = std::max(m_max, double(m));
        }
      }
    }
    const arma::uword n_score = first_fail;
    const double avail =
        max_bytes - double(members.capacity()) * sizeof(arma::uword);
    const bool points_fit = bytes_points <= avail;

    // Pair cache over the points that occur in some hold-out set of a
    // target that is scored with a block (|I| > 1).
    bool use_pairs = false;
    std::vector<std::size_t> poff;
    std::vector<arma::uword> pidx;   // sorted partner k >= j, per j
    std::vector<double> pval;
    std::vector<std::size_t> pstart(n, 0), pend(n, 0);
    if (method != 2 && radius > 0.0) {
      std::vector<char> in_union(n, 0);
      for (arma::uword t = 0; t < n_score; ++t) {
        if (off[t + 1] - off[t] > 1) {
          for (std::size_t a = off[t]; a < off[t + 1]; ++a) {
            in_union[members[a]] = 1;
          }
        }
      }
      arma::uvec uord_all(n);
      arma::uword nu = 0;
      for (arma::uword k = 0; k < n; ++k) {
        if (in_union[ord[k]]) uord_all[nu++] = ord[k];
      }
      if (nu > 0) {
        const arma::uvec uord = uord_all.head(nu);
        const arma::vec uxs = x.elem(uord);
        // Slightly above 2 radius, so rounding in the distances cannot drop
        // a pair that shares a hold-out set; a missing pair would still be
        // computed on the fly below.
        const double r2 = 2.0 * radius * (1.0 + 1e-12);
        const double max_pairs = (avail - 16.0 * m_max * m_max) / 12.0;
        // Pass 1 counts the pairs and their cost, so that the cache is
        // allocated once at its exact size (growing it by push_back could
        // briefly need twice the memory that the budget allows for).
        double cost_pairs = 0.0;
        std::size_t n_pairs = 0;
        bool fits = true;
        for (arma::uword k = 0; k < nu && fits; ++k) {
          const arma::uword j = uord[k];
          buf.clear();
          neighbors(x, y, uord, uxs, j, r2, buf);
          pstart[j] = n_pairs;
          for (arma::uword kk : buf) {
            if (kk >= j) {
              ++n_pairs;
              cost_pairs += double(n - kk);
            }
          }
          pend[j] = n_pairs;
          if (method == 0 && double(n_pairs) > max_pairs) fits = false;
          if (k % 256 == 0) Rcpp::checkUserInterrupt();
        }
        use_pairs =
            method == 1 || (fits && (cost_pairs < cost_points || !points_fit));
        if (use_pairs) {
          // Pass 2 stores the sorted partners and the entries Q[j, k].
          pidx.resize(n_pairs);
          pval.resize(n_pairs);
          for (arma::uword k = 0; k < nu; ++k) {
            const arma::uword j = uord[k];
            buf.clear();
            neighbors(x, y, uord, uxs, j, r2, buf);
            std::sort(buf.begin(), buf.end());
            std::size_t a = pstart[j];
            for (arma::uword kk : buf) {
              if (kk >= j) {
                pidx[a] = kk;
                pval[a] = q_entry(Wt, G, j, kk, simple);
                ++a;
              }
            }
            if (k % 64 == 0) Rcpp::checkUserInterrupt();
          }
        }
      }
    }
    if (method == 0 && !use_pairs && !points_fit) return fail(6, 0);
    bool qy_ok;
    const arma::mat Qy = compute_Qy(Wt, B, S, G, F, Y, simple, beta, qy_ok);
    if (!qy_ok) return fail(2, 0);
    arma::mat pred(nt, T);
    arma::vec var(nt);
    arma::ivec size(nt);
    for (arma::uword t = 0; t < n_score; ++t) {
      const arma::uword i = targets[t], m = off[t + 1] - off[t];
      size[t] = m;
      if (m == 1) {
        var[t] = 1.0 / qdiag[i];
        pred.row(t) = Y.row(i) - Qy.row(i) / qdiag[i];
        continue;
      }
      const arma::uvec idx = set_of(t);
      arma::uword pos = 0;
      while (idx[pos] != i) ++pos;
      arma::mat Qii;
      if (use_pairs) {
        // Row a: the partners of idx[a] (sorted) are walked in step with
        // idx[a..m) (also sorted), a linear merge (O(m + partners) per row
        // rather than a binary search per entry).
        Qii.set_size(m, m);
        for (arma::uword a = 0; a < m; ++a) {
          const arma::uword j = idx[a];
          std::size_t c = pstart[j];
          const std::size_t e = pend[j];
          for (arma::uword b = a; b < m; ++b) {
            const arma::uword k = idx[b];
            while (c < e && pidx[c] < k) ++c;
            const double q = (c < e && pidx[c] == k)
                                 ? pval[c]
                                 : q_entry(Wt, G, j, k, simple);
            Qii(a, b) = Qii(b, a) = q;
          }
        }
      } else {
        Qii = q_block(Wt, G, idx, simple);
      }
      arma::vec v;
      if (!solve_unit(Qii, pos, v)) return fail(5, int(i + 1), int(m));
      var[t] = v[pos];
      pred.row(t) = Y.row(i) - v.t() * Qy.rows(idx);
      if (t % 64 == 0) Rcpp::checkUserInterrupt();
    }
    if (first_fail < nt) {
      return fail(fail_status, int(targets[first_fail] + 1),
                  int(off[first_fail + 1] - off[first_fail]));
    }
    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("status") = 0, Rcpp::Named("pred") = pred,
        Rcpp::Named("var") = Rcpp::NumericVector(var.begin(), var.end()),
        Rcpp::Named("size") = Rcpp::IntegerVector(size.begin(), size.end()),
        Rcpp::Named("method") = use_pairs ? "pairs" : "points");
    add_weak(out, weak);
    return out;
  } catch (std::bad_alloc&) {
    return fail(6, 0);
  }
}

// Cross-validation along a nugget path: C = S + g I for several nugget
// values g, from one eigendecomposition S = V diag(l) V' of the structured
// covariance (the model without its nugget). With d = 1 / (l + g),
// C^{-1} = V diag(d) V', so
//   diag(C^{-1})_i = sum_k V_ik^2 d_k,   C^{-1} y = V (d % V'y),
// and for ordinary/universal kriging, with P = V'U (U the orthonormal trend
// basis), A = U'C^{-1}U = P' diag(d) P, S_A = chol(A) and
// G = S_A^{-T} (V diag(d) P)', so that Q = V diag(d) V' - G'G; diag(Q) and
// Q y then follow as in factor_inplace() and compute_Qy(), in O(n^2 p) per
// value instead of a new factorization. A hold-out set I of size m > 1
// takes Q[I, I] = V_I diag(d) V_I' - G_I' G_I, O(m^2 n) per value.
//
// prepare_eigen_cpp() fills the upper triangle of S in place (one n x n
// buffer, which dsyevd overwrites with V) and precomputes P and z = V'y
// (y - F beta for simple kriging). The statuses that do not depend on g (3, 4) are checked first
// for every hold-out set in `sets` (0-based rows), before the fill.
// [[Rcpp::export]]
Rcpp::List prepare_eigen_cpp(const Rcpp::NumericMatrix& coords,
                             const Rcpp::IntegerVector& type,
                             const Rcpp::NumericVector& psill,
                             const Rcpp::NumericVector& range,
                             const Rcpp::NumericVector& kappa,
                             const Rcpp::NumericVector& ang1,
                             const Rcpp::NumericVector& anis1,
                             const arma::mat& U, const arma::vec& y,
                             bool simple, const Rcpp::List& sets) {
  try {
    const int n = coords.nrow();
    Weak weak;
    for (int f = 0; f < sets.size(); ++f) {
      const arma::uvec idx = Rcpp::as<arma::uvec>(sets[f]);
      if (idx.n_elem == arma::uword(n)) return fail(3, f + 1);
      if (!simple && !identifiable(U, idx, f + 1, weak)) {
        return fail(4, f + 1);
      }
    }
    std::vector<fastkcv::Component> comp =
        fastkcv::make_components(type, psill, range, kappa, ang1, anis1);
    Rcpp::NumericMatrix V(Rcpp::no_init(n, n));
    fastkcv::fill_cov_upper(V.begin(), coords, comp);
    Rcpp::NumericVector l(n);
    if (sym_eigen_inplace(V.begin(), l.begin(), n) != 0) return fail(9, 0);
    const arma::mat Vm(V.begin(), n, n, false, true);
    arma::mat P;
    if (!simple) P = Vm.t() * U;
    const arma::vec z = Vm.t() * y;
    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("status") = 0, Rcpp::Named("V") = V,
        Rcpp::Named("values") = l, Rcpp::Named("P") = P,
        Rcpp::Named("z") = Rcpp::NumericVector(z.begin(), z.end()));
    add_weak(out, weak);
    return out;
  } catch (std::bad_alloc&) {
    return fail(6, 0);
  }
}

// Cross-validation residuals and variances for one nugget value g, with
// l_min + g > 0 (checked in R), over the hold-out sets `sets` (0-based,
// sorted rows). Without `targets` the sets partition the rows into folds
// and every row is scored; with `targets` (buffered leave-one-out) set f is
// scored at row targets[f] only, as in run_buffer_cpp(). A set of size one
// takes the leave-one-out formulas. Status 2 or 5 (at the 1-based set
// `fold`) as in factor_inplace() and run_cpp().
// [[Rcpp::export]]
Rcpp::List nugget_cv_cpp(const Rcpp::NumericMatrix& Vr, const arma::vec& l,
                         const arma::mat& P, const arma::vec& z, double g,
                         bool simple, const Rcpp::List& sets,
                         const arma::uvec& targets) {
  const arma::uword n = Vr.nrow(), ns = sets.size();
  const bool buffered = targets.n_elem > 0;
  const arma::mat V(const_cast<double*>(Vr.begin()), n, n, false, true);
  const arma::vec d = 1.0 / (l + g);
  arma::vec qdiag(n, arma::fill::zeros);
  for (arma::uword k = 0; k < n; ++k) {
    const double* col = V.colptr(k);
    for (arma::uword i = 0; i < n; ++i) qdiag[i] += d[k] * col[i] * col[i];
  }
  arma::vec Qy = V * (d % z);
  arma::mat G;
  if (!simple) {
    const arma::mat DP = P.each_col() % d;
    arma::mat S, x;
    if (!arma::chol(S, arma::symmatu(P.t() * DP))) return fail(2, 0);
    if (!(arma::rcond(arma::mat(S.t())) >= DBL_EPSILON)) return fail(2, 0);
    if (!solve_tri(G, S.t(), (V * DP).t(), false)) return fail(2, 0);
    if (!solve_tri(x, S.t(), DP.t() * z, false)) return fail(2, 0);
    qdiag -= arma::sum(arma::square(G), 0).t();
    Qy -= G.t() * x;
  }
  const arma::rowvec sd = arma::sqrt(d).t();
  arma::vec e(buffered ? ns : n), var(buffered ? ns : n);
  for (arma::uword f = 0; f < ns; ++f) {
    const arma::uvec idx = Rcpp::as<arma::uvec>(sets[f]);
    if (idx.n_elem == 1) {
      const arma::uword i = idx[0], o = buffered ? f : i;
      if (!(qdiag[i] > 0.0) || !std::isfinite(qdiag[i])) {
        return fail(5, int(f + 1));
      }
      e[o] = Qy[i] / qdiag[i];
      var[o] = 1.0 / qdiag[i];
      continue;
    }
    // V_I diag(d) V_I' as X X' with X = V_I diag(sqrt(d)), so the product
    // goes to dsyrk. shortcut: one block per set, also when buffered sets
    // overlap (no pair cache as in run_buffer_cpp()); add one if a benchmark
    // shows buffered paths dominate.
    arma::mat X = V.rows(idx);
    X.each_row() %= sd;
    arma::mat Qii = X * X.t();
    if (!simple) {
      const arma::mat Gi = G.cols(idx);
      Qii -= Gi.t() * Gi;
    }
    const arma::vec qi = Qy.elem(idx);
    if (buffered) {
      arma::uword pos = 0;
      while (idx[pos] != targets[f]) ++pos;
      arma::vec v;
      if (!solve_unit(Qii, pos, v)) return fail(5, int(f + 1));
      e[f] = arma::dot(v, qi);
      var[f] = v[pos];
    } else {
      arma::mat Vf;
      if (!fold_inverse(Qii, Vf)) return fail(5, int(f + 1));
      e.elem(idx) = Vf * qi;
      var.elem(idx) = Vf.diag();
    }
    Rcpp::checkUserInterrupt();
  }
  return Rcpp::List::create(
      Rcpp::Named("status") = 0,
      Rcpp::Named("residual") = Rcpp::NumericVector(e.begin(), e.end()),
      Rcpp::Named("var") = Rcpp::NumericVector(var.begin(), var.end()));
}

// Hold-out sets of buffered leave-one-out for `targets` (0-based), each
// sorted, as run_buffer_cpp() forms them. They take at most 4 n^2 bytes, less
// than the budget left once the three matrices of the path fit.
// [[Rcpp::export]]
Rcpp::List buffer_sets_cpp(const arma::mat& coords, double radius,
                           const arma::uvec& targets) {
  const arma::vec x = coords.col(0), y = coords.col(1);
  const arma::uvec ord = arma::sort_index(x);
  const arma::vec xs = x.elem(ord);
  Rcpp::List sets(targets.n_elem);
  std::vector<arma::uword> buf;
  for (arma::uword t = 0; t < targets.n_elem; ++t) {
    buf.clear();
    neighbors(x, y, ord, xs, targets[t], radius, buf);
    std::sort(buf.begin(), buf.end());
    sets[t] = Rcpp::IntegerVector(buf.begin(), buf.end());
    if (t % 256 == 0) Rcpp::checkUserInterrupt();
  }
  return sets;
}

// Test-only hook for the numerically singular Q[I, I] branch of
// run_buffer_cpp(): the row of Q[I, I]^{-1} for position `pos` (0-based),
// or NULL.
// [[Rcpp::export]]
SEXP buffer_solve_cpp(const arma::mat& Qii, int pos) {
  arma::vec x;
  if (!solve_unit(Qii, pos, x)) return R_NilValue;
  return Rcpp::wrap(x);
}

// Test-only hook for the numerically singular Q[I, I] branch of run_cpp().
// [[Rcpp::export]]
SEXP fold_inverse_cpp(const arma::mat& Qii) {
  arma::mat V;
  if (!fold_inverse(Qii, V)) return R_NilValue;
  return Rcpp::wrap(V);
}
