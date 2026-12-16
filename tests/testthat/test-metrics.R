metrics_example <- function() {
  # z-scores 1, -1, 0.5, 1.5, -2, 0.
  data.frame(
    var1.pred = 0,
    var1.var = c(1, 4, 1, 4, 0.25, 1),
    observed = 0,
    residual = c(1, -2, 0.5, 3, -1, 0),
    zscore = 99, # ignored: z is recomputed from residual and var1.var
    fold = c(1, 1, 2, 2, 2, 3)
  )
}

test_that("kcv_metrics() matches hand-computed values", {
  m <- kcv_metrics(metrics_example())
  expect_s3_class(m, "data.frame")
  expect_identical(nrow(m), 1L)
  expect_named(m, c(
    "n", "rmse", "mae", "bias", "mean_z", "var_z",
    "coverage_50", "coverage_80", "coverage_90", "coverage_95",
    "interval_score_50", "interval_score_80", "interval_score_90",
    "interval_score_95", "msdr", "crps", "log_score", "cor2"
  ))
  expect_identical(m$n, 6L)
  expect_equal(m$rmse, sqrt(15.25 / 6), tolerance = tol)
  expect_equal(m$mae, 1.25, tolerance = tol)
  expect_equal(m$bias, 0.25, tolerance = tol)
  expect_equal(m$mean_z, 0, tolerance = tol)
  expect_equal(m$var_z, 8.5 / 5, tolerance = tol)
  # Half-widths 0.674, 1.282, 1.645 and 1.960 standard errors.
  expect_equal(m$coverage_50, 2 / 6, tolerance = tol)
  expect_equal(m$coverage_80, 4 / 6, tolerance = tol)
  expect_equal(m$coverage_90, 5 / 6, tolerance = tol)
  expect_equal(m$coverage_95, 5 / 6, tolerance = tol)
  # Squared z-scores 1, 1, 0.25, 2.25, 4, 0.
  expect_equal(m$msdr, 8.5 / 6, tolerance = tol)
  # Standard errors sum to 7.5; misses beyond q: 7 - 5.5 q50 and 1 - q90 / 2.
  q50 <- stats::qnorm(0.75)
  q90 <- stats::qnorm(0.95)
  expect_equal(m$interval_score_50, (15 * q50 + 4 * (7 - 5.5 * q50)) / 6,
    tolerance = tol)
  expect_equal(m$interval_score_90, (15 * q90 + 20 * (1 - q90 / 2)) / 6,
    tolerance = tol)
  expect_true(is.na(m$cor2)) # constant predictions
  # cor(1:3, c(1, 3, 2)) = 0.5.
  y <- data.frame(observed = 1:3, var1.pred = c(1, 3, 2),
    residual = c(0, -1, 1), var1.var = 1)
  expect_equal(kcv_metrics(y)$cor2, 0.25, tolerance = tol)
})

test_that("msdr is computed per fold and per response", {
  x <- metrics_example()
  # Two responses: the example and the example with residuals halved, so
  # its squared z-scores are a quarter.
  y <- x
  y$residual <- y$residual / 2
  xy <- rbind(x, y)
  xy$response <- factor(rep(c("a", "b"), each = nrow(x)), levels = c("a", "b"))
  mr <- kcv_metrics(xy)
  expect_identical(as.character(mr$response), c("a", "b"))
  expect_equal(mr$msdr, c(8.5 / 6, 8.5 / 24), tolerance = tol)
  mrf <- kcv_metrics(xy, by_fold = TRUE)
  expect_equal(mrf$msdr, c(1, 6.5 / 3, 0, 1 / 4, 6.5 / 12, 0),
    tolerance = tol)
  expect_equal(kcv_metrics(xy, by_response = FALSE)$msdr, 8.5 * 1.25 / 12,
    tolerance = tol)
})

test_that("crps and log_score match their definitions", {
  x <- metrics_example()
  sd <- sqrt(x$var1.var)
  # CRPS = integral of (F(t) - 1{t >= e})^2 for the predictive N(0, sd^2).
  crps <- mapply(function(e, s) {
    stats::integrate(function(t) stats::pnorm(t, 0, s)^2, -Inf, e)$value +
      stats::integrate(function(t) stats::pnorm(t, 0, s, FALSE)^2, e, Inf)$value
  }, x$residual, sd)
  ls <- -stats::dnorm(x$residual, 0, sd, log = TRUE)
  m <- kcv_metrics(x)
  expect_equal(m$crps, mean(crps), tolerance = 1e-6) # integrate() accuracy
  expect_equal(m$log_score, mean(ls), tolerance = tol)
  xy <- rbind(x, x)
  xy$response <- rep(c("a", "b"), each = nrow(x))
  mr <- kcv_metrics(xy)
  expect_equal(mr$crps, rep(m$crps, 2), tolerance = tol)
  expect_equal(mr$log_score, rep(m$log_score, 2), tolerance = tol)
})

test_that("interval bounds are inclusive and levels name the columns", {
  # Residuals lie exactly on the half-widths q = qnorm((1 + L) / 2) as this
  # platform computes them (q * sqrt(1) is exact). The pnorm()/qnorm() round
  # trip is not exact everywhere: macOS gives qnorm(pnorm(2)) = 2 - 2^-52.
  lv <- 2 * stats::pnorm(c(1, 2)) - 1
  q <- stats::qnorm((1 + lv) / 2)
  x <- data.frame(var1.var = 1, residual = c(q[1], -q[1], q[2], -q[2], 0, 3))
  x$observed <- x$residual
  m <- kcv_metrics(x, level = lv)
  expect_identical(
    names(m)[7:8],
    paste0("coverage_", format(100 * lv, trim = TRUE, drop0trailing = TRUE))
  )
  expect_equal(m[[7]], 3 / 6, tolerance = tol) # q1, -q1 on the bound, and 0
  expect_equal(m[[8]], 5 / 6, tolerance = tol) # all but 3; -q2 on the bound
  expect_named(
    kcv_metrics(metrics_example(), level = c(0.5, 0.99)),
    c("n", "rmse", "mae", "bias", "mean_z", "var_z", "coverage_50",
      "coverage_99", "interval_score_50", "interval_score_99", "msdr", "crps",
      "log_score", "cor2")
  )
})

test_that("by_fold gives one row per fold equal to the subset metrics", {
  x <- metrics_example()
  m <- kcv_metrics(x, by_fold = TRUE)
  expect_identical(m$fold, c(1, 2, 3))
  expect_identical(m$n, c(2L, 3L, 1L))
  for (f in 1:3) {
    expect_equal(
      m[f, -1],
      kcv_metrics(x[x$fold == f, ]),
      tolerance = tol,
      ignore_attr = TRUE
    )
  }
  # A single-observation fold has no z-score variance.
  expect_true(is.na(m$var_z[3]))
  expect_equal(m$bias[2], 2.5 / 3, tolerance = tol)
})

test_that("kcv_metrics() works on data.frame, sf and sp output", {
  v <- m_nugsph
  folds <- rep(1:5, length.out = 155)
  a <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse_df(), model = v, folds = folds)
  b <- fastkcv(log(zinc) ~ 1, meuse_sf(), model = v, folds = folds)
  s <- fastkcv(log(zinc) ~ 1, meuse_sp(), model = v, folds = folds)
  ma <- kcv_metrics(a)
  expect_equal(ma$rmse, sqrt(mean(a$residual^2)), tolerance = tol)
  expect_equal(ma$mean_z, mean(a$zscore), tolerance = tol)
  expect_equal(ma$var_z, stats::var(a$zscore), tolerance = tol)
  expect_equal(kcv_metrics(b), ma, tolerance = tol)
  expect_equal(kcv_metrics(s), ma, tolerance = tol)
  expect_equal(kcv_metrics(s, by_fold = TRUE), kcv_metrics(a, by_fold = TRUE),
    tolerance = tol
  )
  # Buffered output has one fold per point.
  bu <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse_df(), model = v, buffer = 200)
  expect_identical(nrow(kcv_metrics(bu, by_fold = TRUE)), 155L)
})

test_that("chi2 uses the fold covariance matrices of return_cov", {
  folds <- rep(1:5, length.out = 155)
  f <- cbind(log(zinc), log(copper)) ~ 1
  a <- fastkcv(f, ~ x + y, meuse_df(), model = m_nugsph, folds = folds,
    return_cov = TRUE)
  m <- kcv_metrics(a, by_fold = TRUE)
  V <- attr(a, "cv_cov")
  for (k in 1:5) {
    e <- a$residual[a$response == "log(copper)" & a$fold == k]
    chi2 <- drop(e %*% solve(V[[k]], e))
    expect_equal(m$chi2[5 + k], chi2, tolerance = 1e-10)
    expect_equal(m$chi2_p[5 + k], stats::pchisq(chi2, 31, lower.tail = FALSE),
      tolerance = 1e-10)
  }
  b <- fastkcv(f, meuse_sf(), model = m_nugsph, folds = folds, return_cov = TRUE)
  expect_equal(kcv_metrics(b, by_fold = TRUE), m, tolerance = tol)
  # Absent overall, for pooled responses and without cv_cov.
  expect_false("chi2" %in% names(kcv_metrics(a)))
  expect_false("chi2" %in% names(kcv_metrics(a, TRUE, by_response = FALSE)))
  # Rows swapped within a fold (1 and 6) or a dropped fold no longer match.
  expect_error(kcv_metrics(a[c(6, 2:5, 1, 7:310), ], by_fold = TRUE),
    "reordered or subset")
  expect_error(kcv_metrics(a[a$fold != 2, ], by_fold = TRUE),
    "reordered or subset")
  attr(a, "cv_cov") <- NULL
  expect_false("chi2" %in% names(kcv_metrics(a, by_fold = TRUE)))
})

test_that("kcv_metrics() rejects invalid input", {
  x <- metrics_example()
  expect_error(kcv_metrics(as.matrix(x)), "output of fastkcv")
  expect_error(kcv_metrics(x[, -4]), "lacks column\\(s\\) `residual`")
  expect_error(kcv_metrics(x[, -6], by_fold = TRUE), "`fold`")
  expect_no_error(kcv_metrics(x[, -6]))
  expect_error(kcv_metrics(x, level = 1), "`level`")
  expect_error(kcv_metrics(x, level = c(0.5, NA)), "`level`")
  expect_error(kcv_metrics(x, level = numeric(0)), "`level`")
  expect_error(kcv_metrics(x, level = c(0.9, 0.9)), "distinct")
  expect_error(kcv_metrics(x, by_fold = NA), "`by_fold`")
  bad <- x
  bad$residual <- as.character(bad$residual)
  expect_error(kcv_metrics(bad), "numeric")
  expect_error(kcv_metrics(sp::SpatialPoints(meuse_sp())), "attribute table")
})
