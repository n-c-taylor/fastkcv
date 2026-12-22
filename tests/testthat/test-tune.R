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

test_that("an out-of-bounds start stays in the trace but cannot win", {
  fit <- kcv_tune(log(zinc) ~ 1, ~ x + y, meuse_df(), m_nugsph,
    tune = "range", lower = c(range = 8), upper = c(range = 10))
  expect_equal(fit$trace$range[1], 1)
  expect_lt(fit$trace$mse[1], fit$value)
  expect_equal(fit$value, min(fit$trace$mse[-1]))
  factor <- fit$model$range[2] / m_nugsph$range[2]
  expect_gte(factor, 8)
  expect_lte(factor, 10)
})

test_that("zero is a separate nugget candidate unless excluded", {
  d <- data.frame(x = 1:8, y = 0, z = 1:8)
  tune <- function(v, ...) kcv_tune(z ~ 1, ~ x + y, d, v, ...)
  v <- gstat::vgm(1, "Exp", 3, 0.1)
  ratio <- function(fit) {
    v <- fit$model
    v$psill[v$model == "Nug"] / v$psill[v$model != "Nug"]
  }
  fit <- tune(v, tune = "nugget")
  expect_equal(ratio(fit), 0)
  bounded <- tune(fit$model, tune = "nugget", lower = c(nugget = 0.2))
  expect_equal(ratio(bounded), 0.2)
  # The starting ratio and lower bound can have the same logarithm.
  near <- tune(gstat::vgm(0.7, "Exp", 3, 0.07), tune = "nugget",
    lower = c(nugget = 0.1))
  expect_equal(ratio(near), 0.1)
  fixed <- tune(fit$model, tune = "range")
  expect_equal(ratio(fixed), 0)
})

test_that("a positive nugget can rescue a singular start", {
  m <- meuse_df()
  fit <- kcv_tune(log(zinc) ~ 1, ~ x + y, m, gstat::vgm(0.6, "Gau", 900),
    tune = "nugget")
  expect_true(is.na(fit$trace$mse[1]))
  expect_gt(fit$model$psill[fit$model$model == "Nug"], 0)
  cv <- fastkcv(log(zinc) ~ 1, ~ x + y, m, fit$model)
  expect_close(fit$value, mean(cv$residual^2), 1e-10)
  expect_error(kcv_tune(log(zinc) ~ 1, ~ x + y, m, gstat::vgm(0.6, "Gau", 300),
    tune = "range", lower = c(range = 10), upper = c(range = 20)),
    "No model tried within the bounds")
})

test_that("kcv_tune() argument errors", {
  tune <- function(...) kcv_tune(log(zinc) ~ 1, ~ x + y, meuse_df(), ...)
  expect_error(tune(m_nugsph, nfold = 1), "contains every observation")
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
