# Under the model every z-score is exactly standard normal, so the mean
# squared z-score is 1, 90% intervals cover 90% and a fold's chi-square
# statistic has mean m. This catches a
# convention that gstat shares, which the krige.cv() oracles cannot.

test_that("z-scores and coverage are calibrated under the model", {
  n <- 120
  n_fields <- 500
  model <- gstat::vgm(1, "Exp", 200, 0.1)
  xy <- withr::with_seed(11, matrix(stats::runif(2 * n, 0, 1000), ncol = 2))
  d <- data.frame(x = xy[, 1], y = xy[, 2])
  # The fields are simulated from gstat's covariance (variogramLine()), not
  # from fastkcv's C++ builder that kcv_prepare() uses.
  L <- t(chol(covariance_matrix_r(model, xy)))
  E <- withr::with_seed(12, L %*% matrix(stats::rnorm(n * n_fields), n))
  trends <- list(OK = rep(5, n), UK = 5 + d$x / 500 - d$y / 1000)
  formulas <- list(OK = z ~ 1, UK = z ~ x + y)
  blocks <- withr::with_seed(13, fold_blocks(xy, blocks = 4, k = 5))
  q90 <- stats::qnorm(0.95)
  for (tr in names(trends)) {
    Y <- trends[[tr]] + E
    d$z <- Y[, 1]
    p <- kcv_prepare(formulas[[tr]], ~ x + y, d, model = model)
    runs <- list(
      LOO = kcv_run(p, y = Y),
      blocks = kcv_run(p, folds = blocks, y = Y, return_cov = TRUE),
      buffer = kcv_run(p, buffer = 100, y = Y)
    )
    expect_gt(mean(runs$buffer$n_heldout), 2)
    for (s in names(runs)) {
      out <- runs[[s]]
      z <- matrix(out$zscore, n)
      msdr <- colMeans(z^2)
      cover <- colMeans(abs(z) <= q90)
      lab <- paste(tr, s)
      # Within 4 Monte Carlo standard errors over the independent fields.
      expect_lt(abs(mean(msdr) - 1), 4 * stats::sd(msdr) / sqrt(n_fields),
        label = paste(lab, "mean squared z-score"))
      expect_lt(abs(mean(cover) - 0.9), 4 * stats::sd(cover) / sqrt(n_fields),
        label = paste(lab, "90% coverage"))
    }
    m <- kcv_metrics(runs$blocks, by_fold = TRUE)
    ratio <- tapply(m$chi2 / m$n, m$response, mean)
    expect_lt(abs(mean(ratio) - 1), 4 * stats::sd(ratio) / sqrt(n_fields),
      label = paste(tr, "blocks chi2 / m"))
  }
})
