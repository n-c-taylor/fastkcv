#ifndef FASTKCV_COVARIANCE_H
#define FASTKCV_COVARIANCE_H

// Covariance matrices C(h) = total sill - gamma(h) for gstat variogram models.
//
// Parameterizations follow gstat (checked against
// gstat::variogramLine(covariance = TRUE)); with a = range, h the
// (anisotropy-reduced) lag distance and k = kappa, the correlation of each
// component is
//   Nug  1 if the lag vector is exactly zero, else 0
//   Exp  exp(-h / a)
//   Sph  1 - 1.5 h/a + 0.5 (h/a)^3 for h < a, else 0
//   Gau  exp(-(h / a)^2)
//   Mat  x^k K_k(x) / (2^(k-1) Gamma(k)),  x = h / a
//   Ste  as Mat with x = 2 sqrt(k) h / a  (Stein's parameterization)
//   Cir  1 - (2/pi) (r sqrt(1 - r^2) + asin r) for r = h/a < 1, else 0
//   Pen  1 - (15/8 r - 5/4 r^3 + 3/8 r^5) for r = h/a < 1, else 0
//   Bes  r K_1(r), r = h / a (1 at r = 0)
//   Wav  sin(pi r) / (pi r), r = h / a (1 at r = 0)
//   Hol  sin(r) / r, r = h / a (1 at r = 0)
// All are positive (semi)definite in two dimensions. Bounded Lin is not
// (its triangular covariance is valid in one dimension only), so it is
// rejected in R.
// Mat and Ste are evaluated on the log scale with the exponentially scaled
// Bessel function, which stays finite where the direct product
// x^k * K_k(x) underflows times overflows (large kappa, small lags); where
// even the scaled Bessel function overflows, the small-x series is used.
// For kappa = 0.5, 1.5 and 2.5 the correlation has the closed forms e^-x,
// (1 + x) e^-x and (1 + x + x^2 / 3) e^-x, used instead of the Bessel
// function (several times cheaper per pair).

#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace fastkcv {

// Codes are positions in R's `supported_models` minus 1; new models are
// appended so that the existing codes never change.
enum ModelType {
  NUG = 0, EXP = 1, SPH = 2, GAU = 3, MAT = 4, STE = 5,
  CIR = 6, PEN = 7, BES = 8, WAV = 9, HOL = 10
};

// Regular part of the small-x series of the Matern correlation,
//   sum_j (-1)^j (x/2)^(2j) / (j! (k-1)(k-2)...(k-j)),  j < k.
// Used only where K_k(x) overflows a double, i.e. tiny x relative to a large
// kappa; the neglected singular part is then of order (x/2)^(2k), far below
// double precision.
inline double matern_series(double x, double k) {
  double q = 0.25 * x * x, term = 1.0, sum = 1.0;
  for (int j = 1; j < k; ++j) {
    term *= -q / (j * (k - j));
    sum += term;
    if (std::fabs(term) < 1e-17 * std::fabs(sum)) break;
  }
  return sum;
}

struct Component {
  int type;
  double psill, kappa, sin_a, cos_a, ratio;
  bool iso;
  // Per-component constants: 1 / range; for Mat and Ste the scale of
  // x = xscale * h, the log of the normalizing constant 1 / (2^(k-1)
  // Gamma(k)) and `half` = kappa + 0.5 for kappa in {0.5, 1.5, 2.5}, else 0.
  double inv_range, xscale, log_norm;
  int half;
};

// `bk` is the workspace of R::bessel_k_ex(), at least floor(kappa) + 1
// doubles (R::bessel_k() would allocate it on every call).
inline double matern_corr(double x, const Component& c, double* bk) {
  if (x == 0.0) return 1.0;
  switch (c.half) {
  case 1:
    return std::exp(-x);
  case 2:
    return (1.0 + x) * std::exp(-x);
  case 3:
    return (1.0 + x + x * x / 3.0) * std::exp(-x);
  }
  double kb = R::bessel_k_ex(x, c.kappa, 2.0, bk);  // exp(x) * K_k(x)
  if (!std::isfinite(kb)) return matern_series(x, c.kappa);
  if (kb <= 0.0) return 0.0;
  return std::exp(c.kappa * std::log(x) + c.log_norm + std::log(kb) - x);
}

// Correlation of component `c` (of model type T) at lag distance h.
template <int T>
inline double corr(double h, const Component& c, double* bk) {
  const double r = h * c.inv_range;
  switch (T) {
  case EXP:
    return std::exp(-r);
  case SPH:
    if (r >= 1.0) return 0.0;
    return 1.0 - 1.5 * r + 0.5 * r * r * r;
  case GAU:
    return std::exp(-r * r);
  case MAT:
  case STE:
    return matern_corr(h * c.xscale, c, bk);
  case CIR:
    if (r >= 1.0) return 0.0;
    return 1.0 - M_2_PI * (r * std::sqrt(1.0 - r * r) + std::asin(r));
  case PEN: {
    if (r >= 1.0) return 0.0;
    const double r2 = r * r;
    return 1.0 - r * (1.875 - r2 * (1.25 - 0.375 * r2));
  }
  case BES:
    if (r == 0.0) return 1.0;
    // exp(r) K_1(r) (scaled) times r exp(-r); r K_1(r) -> 1 as r -> 0.
    return r * R::bessel_k_ex(r, 1.0, 2.0, bk) * std::exp(-r);
  case WAV: {
    const double w = M_PI * r;
    return w == 0.0 ? 1.0 : std::sin(w) / w;
  }
  case HOL:
    return r == 0.0 ? 1.0 : std::sin(r) / r;
  default:
    return 0.0;
  }
}

// Adds component `c` to rows i < j of column j: col[i] += C_c(lag(i, j)).
template <int T>
inline void add_column(double* col, const double* x, const double* y,
                       std::size_t j, const Component& c, double* bk) {
  for (std::size_t i = 0; i < j; ++i) {
    const double dx = x[i] - x[j], dy = y[i] - y[j];
    double h;
    if (c.iso) {
      h = std::sqrt(dx * dx + dy * dy);
    } else {
      const double h_major = dx * c.sin_a + dy * c.cos_a;
      const double h_minor = (dx * c.cos_a - dy * c.sin_a) / c.ratio;
      h = std::sqrt(h_major * h_major + h_minor * h_minor);
    }
    col[i] += c.psill * corr<T>(h, c, bk);
  }
}

// The model type is dispatched once per column, not once per pair.
inline void add_component(double* col, const double* x, const double* y,
                          std::size_t j, const Component& c, double* bk) {
  switch (c.type) {
  case NUG:
    // Only at a lag vector of exactly zero.
    for (std::size_t i = 0; i < j; ++i) {
      if (x[i] == x[j] && y[i] == y[j]) col[i] += c.psill;
    }
    return;
  case EXP: return add_column<EXP>(col, x, y, j, c, bk);
  case SPH: return add_column<SPH>(col, x, y, j, c, bk);
  case GAU: return add_column<GAU>(col, x, y, j, c, bk);
  case MAT: return add_column<MAT>(col, x, y, j, c, bk);
  case STE: return add_column<STE>(col, x, y, j, c, bk);
  case CIR: return add_column<CIR>(col, x, y, j, c, bk);
  case PEN: return add_column<PEN>(col, x, y, j, c, bk);
  case BES: return add_column<BES>(col, x, y, j, c, bk);
  case WAV: return add_column<WAV>(col, x, y, j, c, bk);
  case HOL: return add_column<HOL>(col, x, y, j, c, bk);
  default: return;
  }
}

// Builds the covariance components from the vgm columns passed from R.
inline std::vector<Component> make_components(const Rcpp::IntegerVector& type,
                                              const Rcpp::NumericVector& psill,
                                              const Rcpp::NumericVector& range,
                                              const Rcpp::NumericVector& kappa,
                                              const Rcpp::NumericVector& ang1,
                                              const Rcpp::NumericVector& anis1) {
  const int K = type.size();
  std::vector<Component> comp(K);
  for (int j = 0; j < K; ++j) {
    Component& c = comp[j];
    double a = ang1[j] * M_PI / 180.0;
    c.type = type[j];
    c.psill = psill[j];
    c.kappa = kappa[j];
    c.sin_a = std::sin(a);
    c.cos_a = std::cos(a);
    c.ratio = anis1[j];
    c.iso = (ang1[j] == 0.0 && anis1[j] == 1.0);
    c.inv_range = 1.0 / range[j];
    c.xscale =
        c.type == STE ? 2.0 * std::sqrt(c.kappa) / range[j] : c.inv_range;
    c.log_norm = (c.type == MAT || c.type == STE)
                     ? -(c.kappa - 1.0) * M_LN2 - R::lgammafn(c.kappa)
                     : 0.0;
    c.half = 0;
    if ((c.type == MAT || c.type == STE) &&
        (c.kappa == 0.5 || c.kappa == 1.5 || c.kappa == 2.5)) {
      c.half = int(c.kappa + 0.5);
    }
  }
  return comp;
}

// Writes the n x n covariance matrix of `coords` (column-major) into the
// diagonal (the total sill) and the upper triangle of `out`, the part that
// dpotrf("U") and dsyevd("U") read; the strict lower triangle is not touched.
// Column j holds rows i < j, so every write is contiguous.
inline void fill_cov_upper(double* out, const Rcpp::NumericMatrix& coords,
                           const std::vector<Component>& comp) {
  const std::size_t n = coords.nrow();
  const double* x = coords.begin();
  const double* y = x + n;
  double total = 0.0;
  std::size_t nbk = 2;  // Bes: K_1
  for (const Component& c : comp) {
    total += c.psill;
    if (c.type == MAT || c.type == STE) {
      nbk = std::max(nbk, std::size_t(std::floor(c.kappa)) + 1);
    }
  }
  std::vector<double> bk(nbk);
  for (std::size_t j = 0; j < n; ++j) {
    double* col = out + j * n;
    std::fill(col, col + j, 0.0);
    col[j] = total;
    for (const Component& c : comp) add_component(col, x, y, j, c, bk.data());
    if (j % 256 == 0) Rcpp::checkUserInterrupt();
  }
}

}  // namespace fastkcv

#endif
