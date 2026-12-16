# The model of nugget ratio `eta`: the Nug row of `v` replaced or added.
path_model <- function(v, eta) {
  s <- v[v$model != "Nug", ]
  gstat::vgm(eta * sum(s$psill), "Nug", 0, add.to = s)
}

test_that("every nugget value equals kcv() with that nugget", {
  eta <- c(0, 0.05, 0.3, 1)
  sim <- simulate_field(200, gstat::vgm(1, "Exp", 200), seed = 3)
  cases <- list(
    list(meuse_df(), m_nugsph, log(zinc) ~ 1, NULL),
    list(meuse_df(), m_nugsph, log(zinc) ~ sqrt(dist), NULL),
    list(meuse_df(), m_nugsph, log(zinc) ~ sqrt(dist), c(6, -2)),
    list(sim, gstat::vgm(1, "Exp", 200), z ~ 1, NULL),
    list(sim, gstat::vgm(1, "Exp", 200), z ~ cov1, NULL),
    list(sim, gstat::vgm(1, "Exp", 200), z ~ 1, 2)
  )
  for (cs in cases) {
    path <- kcv_nugget_path(cs[[3]], ~ x + y, cs[[1]], cs[[2]], eta,
      beta = cs[[4]])
    ref <- do.call(rbind, lapply(eta, function(e) {
      kcv_metrics(kcv(cs[[3]], ~ x + y, cs[[1]], path_model(cs[[2]], e),
        beta = cs[[4]]))
    }))
    expect_close(as.matrix(path[names(ref)]), as.matrix(ref), 1e-10,
      label = deparse(cs[[3]]))
    expect_identical(path$sill_scale, path$msdr)
    expect_identical(attr(path, "best"), eta[which.min(ref$rmse)])
  }
  # rcond is exact: 1 / kappa(C) in the 2-norm.
  C <- covariance_matrix(path_model(m_nugsph, 0.3), meuse_xy())
  expect_close(kcv_nugget_path(log(zinc) ~ 1, ~ x + y,
    meuse_df(), m_nugsph, 0.3)$rcond, 1 / kappa(C, exact = TRUE), 1e-10)
})

test_that("a value with a non-positive definite C gives an NA row", {
  path <- kcv_nugget_path(log(zinc) ~ 1, ~ x + y, meuse_df(), m_nugsph,
    c(-10, 0.2))
  expect_true(all(is.na(path[1, c("rmse", "msdr", "cor2", "sill_scale")])))
  expect_identical(path$rcond[1], 0)
  expect_true(all(is.finite(unlist(path[2, -1]))))
  expect_identical(attr(path, "best"), 0.2)
})

test_that("kcv_nugget_path() argument errors", {
  m <- meuse_df()
  path <- function(...) kcv_nugget_path(log(zinc) ~ 1, ~ x + y, m, ...)
  expect_error(path(m_nugsph, c(0.1, NA)), "`nugget` must be")
  expect_error(path(m_nugsph, numeric(0)), "`nugget` must be")
  expect_error(path(gstat::vgm(0.1, "Nug", 0), 0.1), "non-nugget component")
  expect_error(path(gstat::vgm(0.1, "Nug", 0, add.to = m_nugsph), 0.1),
    "at most one Nug")
  expect_error(kcv_nugget_path(cbind(log(zinc), log(lead)) ~ 1, ~ x + y, m,
    m_nugsph, 0.1), "single response")
  # Point 1 alone identifies the coefficient of its own factor level.
  m$g <- factor(c("a", rep("b", nrow(m) - 1)))
  expect_error(kcv_nugget_path(log(zinc) ~ g, ~ x + y, m, m_nugsph, 0.1),
    "Fold 1: the trend is not identifiable")
})
