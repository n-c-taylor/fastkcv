test_that("the tuned value equals fastkcv() at the tuned model", {
  m <- meuse_df()
  folds <- rep_len(1:5, nrow(m))
  cases <- list(
    list(tune = "nugget"),
    list(tune = "range"),
    list(tune = c("range", "nugget"), folds = folds),
    list(tune = c("range", "kappa"), folds = folds)
  )
  for (cs in cases) {
    start <- if ("kappa" %in% cs$tune) {
      gstat::vgm(0.6, "Mat", 300, 0.05, kappa = 1)
    } else {
      m_nugsph
    }
    fit <- do.call(kcv_tune, c(list(log(zinc) ~ 1, ~ x + y, m, start), cs))
    lab <- paste(cs$tune, collapse = "+")
    cv <- fastkcv(log(zinc) ~ 1, ~ x + y, m, fit$model, folds = cs$folds)
    expect_close(fit$value, mean(cv$residual^2), 1e-10, label = lab)
    expect_close(kcv_metrics(cv)$msdr, 1, 1e-10, label = lab)
    expect_lte(fit$value, fit$trace$mse[1])
    start_cv <- fastkcv(log(zinc) ~ 1, ~ x + y, m, start, folds = cs$folds)
    expect_close(fit$trace$mse[1], mean(start_cv$residual^2), 1e-12,
      label = lab)
  }
})

test_that("a simulation recovers the range within a factor of 2", {
  skip_on_cran()
  truth <- gstat::vgm(1, "Mat", 150, 0.05, kappa = 1.5)
  sim <- simulate_field(300, truth, seed = 1)
  start <- truth
  start$range <- 3 * start$range
  fit <- kcv_tune(z ~ 1, ~ x + y, sim, start, tune = "range")
  ratio <- fit$model$range[2] / 150
  expect_gt(ratio, 0.5)
  expect_lt(ratio, 2)
})

test_that("a parameter value that cannot be cross-validated is skipped", {
  # Gau without a nugget: C is not positive definite at the longest ranges.
  fit <- kcv_tune(log(zinc) ~ 1, ~ x + y, meuse_df(),
    gstat::vgm(0.6, "Gau", 300), tune = "range", upper = c(range = 30))
  expect_true(anyNA(fit$trace$mse))
  expect_true(is.finite(fit$value))
})

test_that("kcv_tune() argument errors", {
  tune <- function(...) kcv_tune(log(zinc) ~ 1, ~ x + y, meuse_df(), ...)
  expect_error(tune(m_nugsph, tune = "sill"), "`tune` must name")
  expect_error(tune(m_nugsph, tune = c("range", "range")), "`tune` must name")
  expect_error(tune(m_nugsph, tune = "kappa"), "exactly one Mat or Ste")
  expect_error(tune(m_nugsph, lower = 0.5), "named by parameters")
  expect_error(tune(m_nugsph, tune = "range", upper = c(nugget = 1)),
    "named by parameters")
  expect_error(tune(m_nugsph, lower = c(range = 0)), "greater than 0")
  expect_error(tune(m_nugsph, lower = c(nugget = 2), upper = c(nugget = 1)),
    "below `upper`")
})
