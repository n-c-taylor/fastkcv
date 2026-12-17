// Covariance matrix of a gstat variogram model at a set of locations; see
// covariance.h. Used by the tests (against gstat::variogramLine()) and the
// benchmarks; the package itself builds the matrix in place
// (prepare_model_cpp() in engine.cpp).

#include "covariance.h"

// [[Rcpp::export]]
Rcpp::NumericMatrix cov_matrix_cpp(Rcpp::NumericMatrix coords,
                                   Rcpp::IntegerVector type,
                                   Rcpp::NumericVector psill,
                                   Rcpp::NumericVector range,
                                   Rcpp::NumericVector kappa,
                                   Rcpp::NumericVector ang1,
                                   Rcpp::NumericVector anis1) {
  std::vector<fastkcv::Component> comp =
      fastkcv::make_components(type, psill, range, kappa, ang1, anis1);
  const std::size_t n = coords.nrow();
  Rcpp::NumericMatrix out(Rcpp::no_init(n, n));
  fastkcv::fill_cov_upper(out.begin(), coords, comp);
  // Mirror, so that the matrix is exactly symmetric.
  double* a = out.begin();
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t i = 0; i < j; ++i) a[j + i * n] = a[i + j * n];
  }
  return out;
}
