sim_setup <- function(seed = 123, n = 80) {
  m <- gstat::vgm(1, "Exp", 250, 0.2)
  d <- simulate_field(n, m, seed)
  xy <- as.matrix(d[, c("x", "y")])
  list(
    C = covariance_matrix(m, xy),
    F_ok = matrix(1, n, 1),
    F_uk = cbind(1, d$x, d$cov1),
    y = d$z,
    n = n
  )
}

engine_folds <- function(n) {
  list(
    loo = seq_len(n),
    k7 = withr::with_seed(1, sample(rep(1:7, length.out = n))),
    # uneven sizes, one fold of size 1, labels not 1..k
    uneven = c(rep(10L, 30), 99L, rep(3L, n - 41), rep(-2L, 10)),
    # character labels
    chr = rep(c("b", "a", "c"), length.out = n),
    # one fold larger than n / 2
    big = c(rep(1L, 50), rep(2L, n - 50))
  )
}

expect_engines_agree <- function(C, F, y, folds, beta = NULL) {
  a <- cov_cv(C, F, y, folds, beta = beta)
  b <- kcv_engine_r(C, F, y, folds, beta = beta)
  r <- kcv_reference(C, F, y, folds, beta = beta)
  expect_pred_var(a, b)
  expect_pred_var(a, r)
  expect_identical(a$folds, folds)
}

test_that("C++ kcv_cov matches kcv_engine_r and kcv_reference (OK, UK, SK)", {
  s <- sim_setup()
  for (nm in names(engine_folds(s$n))) {
    folds <- engine_folds(s$n)[[nm]]
    expect_engines_agree(s$C, s$F_ok, s$y, folds)
    expect_engines_agree(s$C, s$F_uk, s$y, folds)
    expect_engines_agree(s$C, s$F_uk, s$y, folds, beta = c(2, 0.001, 0.5))
    expect_engines_agree(s$C, s$F_ok, s$y, folds, beta = 2)
  }
})

test_that("matrix-valued y equals column-by-column runs", {
  s <- sim_setup()
  Y <- cbind(s$y, withr::with_seed(2, stats::rnorm(s$n)), s$y^2)
  for (folds in list(rep(1:4, length.out = s$n), seq_len(s$n))) {
    all <- cov_cv(s$C, s$F_uk, Y, folds)
    for (j in seq_len(ncol(Y))) {
      one <- cov_cv(s$C, s$F_uk, Y[, j], folds)
      expect_oracle(all$pred[, j], drop(one$pred))
      expect_equal(all$var, one$var)
    }
    expect_engines_agree(s$C, s$F_uk, Y, folds)
    expect_engines_agree(s$C, s$F_uk, Y, folds, beta = c(2, 0.001, 0.5))
  }
})

test_that("LOO fast path equals the general fold loop", {
  s <- sim_setup()
  loo <- cov_cv(s$C, s$F_uk, s$y, seq_len(s$n))
  # Same singleton folds, but with one extra observation paired up so the
  # general loop runs; compare the untouched singletons.
  folds <- seq_len(s$n)
  folds[2] <- 1L
  gen <- cov_cv(s$C, s$F_uk, s$y, folds)
  keep <- -(1:2)
  expect_oracle(gen$pred[keep, ], loo$pred[keep, ])
  expect_oracle(gen$var[keep], loo$var[keep])
  # Permuted labels give the same LOO result.
  perm <- withr::with_seed(3, sample(s$n))
  expect_oracle(cov_cv(s$C, s$F_uk, s$y, perm)$pred, loo$pred)
})

test_that("kcv_cov() returns the fastkcv() columns, named responses", {
  s <- sim_setup(n = 20)
  Y <- matrix(c(s$y, -s$y), ncol = 2, dimnames = list(NULL, c("a", "b")))
  res <- kcv_cov(s$C, s$F_ok, Y, folds = rep(1:4, 5))
  expect_named(res, c("var1.pred", "var1.var", "observed", "residual",
    "zscore", "fold", "response"))
  expect_identical(levels(res$response), c("a", "b"))
  expect_identical(nrow(kcv_metrics(res)), 2L)
})

test_that("the Cholesky refit oracle matches kcv_reference and kcv_cov", {
  s <- sim_setup()
  for (folds in engine_folds(s$n)[c("k7", "uneven", "big")]) {
    for (args in list(
      list(F = s$F_ok), list(F = s$F_uk),
      list(F = s$F_uk, beta = c(2, 0.001, 0.5))
    )) {
      a <- kcv_refit_chol(s$C, args$F, s$y, folds, beta = args$beta)
      r <- kcv_reference(s$C, args$F, s$y, folds, beta = args$beta)
      e <- cov_cv(s$C, args$F, s$y, folds, beta = args$beta)
      expect_close(a$pred, r$pred)
      expect_close(a$var, r$var)
      expect_close(a$pred, e$pred)
      expect_close(a$var, e$var)
    }
  }
})
