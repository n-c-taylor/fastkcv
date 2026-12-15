test_that("kcv_repeat() equals a manual loop of kcv_run() under the same seed", {
  meuse <- meuse_df()
  p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph)
  f <- function() fold_random(~ x + y, meuse, k = 5)
  res <- withr::with_seed(3, kcv_repeat(p, f, R = 3))
  manual <- withr::with_seed(3, lapply(1:3, function(r) {
    cbind(draw = r, kcv_metrics(kcv_run(p, folds = f())))
  }))
  expect_identical(res$draws, do.call(rbind, manual))
  rmse <- res$summary[res$summary$metric == "rmse", ]
  expect_equal(c(rmse$mean, rmse$sd), c(mean(res$draws$rmse),
    sd(res$draws$rmse)))
  one <- kcv_repeat(p, f, R = 1)
  expect_identical(nrow(one$draws), 1L)
  expect_true(all(is.na(one$summary$sd)))
  z <- log(meuse$zinc)
  multi <- kcv_repeat(p, f, R = 2, y = cbind(b = z, a = rev(z)))
  expect_identical(levels(multi$summary$response), c("b", "a"))
  b <- multi$summary[multi$summary$response == "b" &
    multi$summary$metric == "rmse", ]
  expect_equal(b$mean, mean(multi$draws$rmse[multi$draws$response == "b"]))
})

test_that("kcv_repeat() argument errors", {
  p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse_df(), model = m_nugsph)
  expect_error(kcv_repeat(p, rep(1:5, length.out = 155)), "must be a function")
  expect_error(kcv_repeat(p, function() 1:3), "length n = 155")
  expect_error(kcv_repeat(p, function() 1:155, R = 0), "`R`")
  expect_error(kcv_repeat(p, function() 1:155, return_cov = TRUE),
    "not used by kcv_repeat")
})
