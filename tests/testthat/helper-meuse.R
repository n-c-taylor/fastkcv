tol <- 1e-8

# Most comparisons with gstat are skipped on CRAN: nearly all of their time
# is spent in gstat itself. One comparison per scheme runs everywhere.

m_nugsph <- gstat::vgm(0.5, "Sph", 900, 0.1)

meuse_df <- function() {
  e <- new.env()
  utils::data("meuse", package = "sp", envir = e)
  e$meuse
}

meuse_xy <- function() as.matrix(meuse_df()[, c("x", "y")])

meuse_sp <- function() {
  m <- meuse_df()
  sp::coordinates(m) <- ~ x + y
  sp::proj4string(m) <- sp::CRS("EPSG:28992")
  m
}

meuse_sf <- function() {
  sf::st_as_sf(meuse_df(), coords = c("x", "y"), crs = 28992, remove = FALSE)
}

oracle_models <- function() {
  list(
    Exp = gstat::vgm(0.7, "Exp", 400),
    Sph = gstat::vgm(0.59, "Sph", 897),
    Mat15 = gstat::vgm(0.6, "Mat", 300, kappa = 1.5),
    NugSph = gstat::vgm(0.5, "Sph", 900, 0.1)
  )
}

# The bounded models other than Nug/Exp/Sph/Gau/Mat/Ste, at meuse scale.
oracle_models_extra <- function() {
  list(
    Cir = gstat::vgm(0.5, "Cir", 900, 0.1),
    Pen = gstat::vgm(0.5, "Pen", 1000, 0.1),
    Bes = gstat::vgm(0.5, "Bes", 250, 0.1),
    Wav = gstat::vgm(0.5, "Wav", 600, 0.1),
    Hol = gstat::vgm(0.5, "Hol", 200, 0.1)
  )
}

oracle_formulas <- function() {
  list(OK = log(zinc) ~ 1, UK = log(zinc) ~ sqrt(dist))
}

cv_cols <- c("var1.pred", "var1.var", "observed", "residual", "zscore")

# Element-wise agreement: |a_i - b_i| <= tolerance * max(1, |b_i|) for
# every i. testthat's expect_equal() tests the mean relative difference
# over the elements that differ; against gstat almost every element
# differs by about 1e-15, so one prediction off by 1e-6 still passed at
# 1e-8. Scaling by the largest |b| instead would let a small element
# next to a large one be off by far more than `tolerance`.
expect_close <- function(a, b, tolerance = tol, label = "values") {
  a <- as.vector(unname(a))
  b <- as.vector(unname(b))
  expect_identical(length(a), length(b), label = paste(label, "length"))
  err <- max(abs(a - b) / pmax(1, abs(b)))
  expect(
    !is.na(err) && err <= tolerance,
    sprintf("%s: largest scaled difference %.3g exceeds %.3g.", label, err,
      tolerance)
  )
}

# Both checks against an oracle: expect_equal() and expect_close().
expect_oracle <- function(a, b, tolerance = tol, label = "values") {
  expect_equal(a, b, tolerance = tolerance, ignore_attr = TRUE, label = label)
  expect_close(a, b, tolerance = tolerance, label = label)
}

# Predictions and variances: `a` is a fastkcv() output (rows `rows`) or a list
# with `pred` and `var`; `b` is a list with `pred` and `var`.
expect_pred_var <- function(a, b, rows = TRUE, tolerance = tol) {
  if (is.data.frame(a)) {
    a <- list(pred = a$var1.pred[rows], var = a$var1.var[rows])
  }
  expect_oracle(a$pred, b$pred, tolerance, label = "pred")
  expect_oracle(a$var, b$var, tolerance, label = "var")
}

expect_cv_equal <- function(a, b, tolerance = tol, zscore_tol = tolerance) {
  a <- as.data.frame(a)
  b <- as.data.frame(b)
  for (col in cv_cols) {
    expect_oracle(a[[col]], b[[col]],
      if (col == "zscore") zscore_tol else tolerance,
      label = col
    )
  }
  expect_equal(as.vector(a$fold), as.vector(b$fold))
}

krige_cv <- function(...) gstat::krige.cv(..., verbose = FALSE)

# Buffered leave-one-out by brute force with gstat: drop the hold-out set of
# point i and krige point i from the remaining data.
krige_buffer <- function(formula, data, model, sets, targets, beta = NULL) {
  out <- lapply(targets, function(i) {
    k <- gstat::krige(formula, ~ x + y, data[-sets[[i]], ], data[i, ],
      model = model, beta = beta, debug.level = 0
    )
    c(k$var1.pred, k$var1.var)
  })
  out <- do.call(rbind, out)
  list(pred = out[, 1], var = out[, 2])
}

simulate_field <- function(n, model, seed) {
  withr::with_seed(seed, {
    xy <- matrix(stats::runif(2 * n, 0, 1000), ncol = 2)
    C <- covariance_matrix(model, xy)
    z <- drop(crossprod(chol(C), stats::rnorm(n)))
    data.frame(x = xy[, 1], y = xy[, 2], cov1 = stats::rnorm(n), z = z + 2)
  })
}
