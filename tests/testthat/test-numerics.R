# Ill-conditioned covariance matrices: fastkcv and krige.cv degrade together.

test_that("Gaussian model without nugget matches krige.cv", {
  skip_on_cran()
  meuse <- meuse_df()
  for (rg in c(150, 300)) {
    g <- gstat::vgm(0.6, "Gau", rg)
    for (f in oracle_formulas()) {
      # zscore at 1e-7: var1.var falls to 4e-6, and 1 / sqrt(var1.var)
      # scales gstat's residual error (7e-10 against kcv_engine_r(), fastkcv
      # 1e-12) up to 4e-8.
      expect_cv_equal(
        fastkcv(f, ~ x + y, meuse, model = g),
        krige_cv(f, ~ x + y, meuse, model = g),
        zscore_tol = 1e-7
      )
    }
  }
  # rcond(C) is about 7e-8 at range 300.
  C <- covariance_matrix(gstat::vgm(0.6, "Gau", 300), meuse_xy())
  expect_lt(rcond(C), 1e-6)
})

test_that("a close pair without nugget still matches krige.cv", {
  skip_on_cran()
  d <- meuse_df()[1:30, ]
  d$x[2] <- d$x[1] + 1
  d$y[2] <- d$y[1]
  g <- gstat::vgm(0.6, "Gau", 300)
  expect_cv_equal(
    fastkcv(log(zinc) ~ 1, ~ x + y, d, model = g),
    krige_cv(log(zinc) ~ 1, ~ x + y, d, model = g)
  )
})

# A quadratic trend in raw UTM-scale coordinates (F'C^-1 F has rcond 1e-35).
# OK/UK depend on F only through its column space, so the oracle is the fit
# with centered coordinates; krige.cv() and kcv_reference() on the raw F
# are themselves inaccurate.
test_that("UTM-scale coordinates with a quadratic trend match the centered fit", {
  set.seed(45)
  n <- 150
  u <- cbind(runif(n), runif(n))
  L <- t(chol(exp(-as.matrix(dist(u)) / 0.3) + diag(0.1, n)))
  d <- data.frame(x = 5e5 + 1e5 * u[, 1], y = 4.5e6 + 1e5 * u[, 2])
  d$z <- 2 + 1.5 * u[, 1] - 0.8 * u[, 2] + 0.5 * u[, 1]^2 +
    drop(L %*% rnorm(n))
  d$xs <- (d$x - mean(d$x)) / 1e5
  d$ys <- (d$y - mean(d$y)) / 1e5
  v <- gstat::vgm(1, "Exp", 30000, 0.1)
  f_raw <- z ~ x + y + I(x^2) + I(y^2) + I(x * y)
  f_cen <- z ~ xs + ys + I(xs^2) + I(ys^2) + I(xs * ys)
  F_raw <- model.matrix(f_raw, d)
  F_cen <- model.matrix(f_cen, d)
  C <- covariance_matrix(v, as.matrix(d[, c("x", "y")]))

  # Leave-one-out against gstat and the refit oracle on the centered trend
  # (measured: about 5e-12).
  loo <- fastkcv(f_raw, ~ x + y, d, model = v)
  g <- krige_cv(f_cen, ~ x + y, d, model = v)
  expect_close(loo$var1.pred, g$var1.pred, 1e-8, "LOO predictions")
  expect_close(loo$var1.var, g$var1.var, 1e-8, "LOO variances")
  ref <- kcv_reference(C, F_cen, d$z, seq_len(n))
  expect_close(loo$var1.pred, ref$pred, 1e-8, "LOO predictions (refit)")
  expect_close(loo$var1.var, ref$var, 1e-8, "LOO variances (refit)")

  # k-fold and buffered leave-one-out from the same prepared object.
  p <- kcv_prepare(f_raw, ~ x + y, d, model = v)
  folds <- rep(1:10, length.out = n)
  k10 <- kcv_run(p, folds = folds)
  ref10 <- kcv_reference(C, F_cen, d$z, folds)
  expect_close(k10$var1.pred, ref10$pred, 1e-8, "10-fold predictions")
  expect_close(k10$var1.var, ref10$var, 1e-8, "10-fold variances")
  buf <- kcv_run(p, buffer = 15000)
  sets <- buffer_sets_r(as.matrix(d[, c("x", "y")]), 15000)
  refb <- kcv_buffer_reference(C, F_cen, d$z, sets)
  expect_gt(mean(buf$n_heldout), 2)
  expect_close(buf$var1.pred, refb$pred, 1e-8, "buffered predictions")
  expect_close(buf$var1.var, refb$var, 1e-8, "buffered variances")

  # The matrix engine takes the same path.
  eng <- cov_cv(C, F_raw, d$z, seq_len(n))
  expect_close(eng$pred, ref$pred, 1e-8, "engine predictions")
  expect_close(eng$var, ref$var, 1e-8, "engine variances")

  # The C++ backstop: given the raw F directly, F'C^-1 F is numerically
  # singular (status 2) instead of a silent approximate solution; the
  # orthonormal basis is accepted.
  expect_identical(prepare_matrix_cpp(C, F_raw, FALSE)$status, 2L)
  expect_identical(prepare_matrix_cpp(C, qr.Q(qr(F_raw)), FALSE)$status, 0L)
  expect_error(raise_status(2, NA, n, 1), "numerically singular")

  # Simple kriging keeps the raw F (beta is in its parametrization).
  beta <- c(2, rep(0, 5))
  sk <- fastkcv(f_raw, ~ x + y, d, model = v, beta = beta)
  refsk <- kcv_reference(C, F_raw, d$z, seq_len(n), beta = beta)
  expect_close(sk$var1.pred, refsk$pred, 1e-8, "SK predictions")
  expect_close(sk$var1.var, refsk$var, 1e-8, "SK variances")
})

test_that("an ill-conditioned covariance matrix gives a warning", {
  # For a diagonal matrix, dpocon's estimate of the reciprocal condition
  # number is exact: min(d) / max(d).
  thr <- rcond_warn_default
  F <- matrix(1, 3, 1)
  above <- diag(c(1, 1, 10 * thr))
  below <- diag(c(1, 1, thr / 10))
  expect_no_warning(p <- kcv_cov_prepare(above, F))
  expect_equal(p$rcond, 10 * thr)
  expect_warning(p <- kcv_cov_prepare(below, F), "ill-conditioned")
  expect_equal(p$rcond, thr / 10)
  expect_output(print(p), "reciprocal condition number of C: 1e-1")
  # The threshold is an option.
  withr::with_options(list(fastkcv.rcond_warn = thr / 100), {
    expect_no_warning(kcv_cov_prepare(below, F))
  })
  # fastkcv() warns too, and its result is still returned.
  d <- meuse_df()[1:30, ]
  d$x[2] <- d$x[1] + 1e-4 # rcond about 1e-15
  d$y[2] <- d$y[1]
  g <- gstat::vgm(0.6, "Gau", 300)
  expect_warning(out <- fastkcv(log(zinc) ~ 1, ~ x + y, d, model = g),
    "ill-conditioned")
  expect_identical(nrow(out), 30L)
})

test_that("a hold-out set that leaves the trend barely identifiable warns", {
  m <- gstat::vgm(0.9, "Exp", 300, 0.1)
  f <- z ~ x + y
  # Without fold 1, the x slope rests on a spread of s around x = 500
  # (identifiability criterion about 6e-11 at s = 0.01, 6e-5 at s = 10).
  strip <- function(s) {
    withr::with_seed(1, data.frame(
      x = c(stats::runif(30, 0, 1000), 500 + s * stats::runif(10, -1, 1)),
      y = stats::runif(40, 0, 1000), z = stats::rnorm(40)
    ))
  }
  folds <- rep(1:3, c(30, 5, 5))
  msg <- "Fold 1: the trend is barely identifiable"
  expect_warning(fastkcv(f, ~ x + y, strip(0.01), model = m, folds = folds),
    msg)
  expect_no_warning(fastkcv(f, ~ x + y, strip(10), model = m, folds = folds))
  expect_warning(kcv_nugget(f, ~ x + y, strip(0.01), model = m,
    nugget = 0.1, folds = folds), msg)
  # kcv_tune() warns once, not per evaluation.
  n_warn <- 0
  withCallingHandlers(
    kcv_tune(f, ~ x + y, strip(0.01), model = m, folds = folds),
    fastkcv_weak_trend = function(w) {
      n_warn <<- n_warn + 1
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(n_warn, 1)
  # Buffered: the buffer of point 37 holds out the 4 points far from the
  # strip.
  far <- withr::with_seed(2, data.frame(
    x = c(500 + 0.003 * stats::runif(36, -1, 1), 1000 + stats::runif(4, 0, 5)),
    y = c(stats::runif(36, 0, 1000), 500 + stats::runif(4, 0, 5)),
    z = stats::rnorm(40)
  ))
  msg <- "Point 37 \\(the buffer of radius 20 holds out 4 of 40 .* barely"
  expect_warning(fastkcv(f, ~ x + y, far, model = m, buffer = 20), msg)
  expect_warning(kcv_nugget(f, ~ x + y, far, model = m, nugget = 0.1,
    buffer = 20), msg)
})
