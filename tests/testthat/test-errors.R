test_that("local-neighborhood and block arguments are rejected", {
  meuse <- meuse_df()
  for (arg in list(list(nmax = 20), list(nmin = 5), list(maxdist = 500),
                   list(block = c(40, 40)))) {
    expect_error(
      do.call(fastkcv, c(list(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph), arg)),
      "global kriging"
    )
  }
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, foo = 1),
    "Unknown argument")
  expect_error(check_dots(1), "unnamed")
})

test_that("unbounded and unsupported models are rejected", {
  meuse <- meuse_df()
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = gstat::vgm(1, "Lin", 0)),
    "Unbounded.*Lin")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = gstat::vgm(1, "Pow", 1)),
    "Unbounded.*Pow")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = gstat::vgm(1, "Per", 300)),
    "Per.*not supported")
  # Bounded Lin is not positive definite in 2D.
  expect_error(
    fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = gstat::vgm(1, "Lin", 500, 0.1)),
    "bounded linear model.*not.*valid covariance in two dimensions"
  )
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = list(1)),
    "variogramModel")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse), "`model`")
})

test_that("invalid model parameters are rejected", {
  m3d <- gstat::vgm(1, "Exp", 300, anis = c(30, 10, 0, 0.5, 0.5))
  expect_error(validate_model(m3d), "3D anisotropy")
  bad <- m_nugsph
  bad$psill[2] <- -1
  expect_error(validate_model(bad), "negative partial sill")
  bad <- m_nugsph
  bad$psill[] <- 0
  expect_error(validate_model(bad), "total sill of zero")
  bad <- m_nugsph
  bad$range[2] <- 0
  expect_error(validate_model(bad), "positive range")
  bad <- m_nugsph
  bad$anis1[2] <- 2
  expect_error(validate_model(bad), "ratios")
  expect_error(validate_model(m_nugsph[0, ]), "no components")
})

test_that("geographic coordinates are rejected", {
  ll <- sf::st_transform(meuse_sf(), 4326)
  expect_error(fastkcv(log(zinc) ~ 1, ll, model = m_nugsph), "longitude/latitude")
  ll_sp <- sp::spTransform(meuse_sp(), sp::CRS("EPSG:4326"))
  expect_error(fastkcv(log(zinc) ~ 1, ll_sp, model = m_nugsph), "longitude/latitude")
})

test_that("bad inputs are rejected", {
  meuse <- meuse_df()
  na <- meuse
  na$zinc[3] <- NA
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, na, model = m_nugsph), "missing value")
  na_cov <- meuse
  na_cov$dist[3] <- NA
  expect_error(fastkcv(log(zinc) ~ sqrt(dist), ~ x + y, na_cov, model = m_nugsph),
    "covariates")
  dup <- rbind(meuse, meuse[1, ])
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, dup, model = m_nugsph), "Duplicate locations")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, folds = 1:3),
    "`folds` must have length n")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, nfold = 0),
    "positive integer")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, model = m_nugsph), "`data` must be supplied")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, as.list(meuse), model = m_nugsph),
    "must be a data.frame")
  expect_error(fastkcv(log(zinc) ~ 1, as.matrix(meuse[, 1:2]), model = m_nugsph),
    "must be a formula")
  expect_error(fastkcv(~ zinc, ~ x + y, meuse, model = m_nugsph), "two-sided")
  expect_error(fastkcv(landuse ~ 1, ~ x + y, meuse, model = m_nugsph), "numeric vector")
  expect_error(fastkcv(log(zinc) ~ 1 + offset(dist), ~ x + y, meuse, model = m_nugsph),
    "Offsets in `formula`")
  expect_error(kcv_prepare(log(zinc) ~ offset(dist), ~ x + y, meuse, model = m_nugsph),
    "Offsets in `formula`")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y + dist, meuse, model = m_nugsph), "2D")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, beta = c(1, 2)),
    "`beta` has length")
  lines <- sf::st_sf(z = 1, geometry = sf::st_sfc(
    sf::st_linestring(rbind(c(0, 0), c(1, 1))), crs = 28992))
  expect_error(fastkcv(z ~ 1, lines, model = m_nugsph), "POINT")
  expect_error(fastkcv(log(zinc) ~ 1, sp::SpatialPoints(meuse_sp()), model = m_nugsph),
    "Spatial\\*DataFrame")
  polys <- as(sf::st_buffer(meuse_sf()[1:3, ], 10), "Spatial")
  expect_error(fastkcv(log(zinc) ~ 1, polys, model = m_nugsph), "must hold points")
  na_xy <- meuse
  na_xy$x[2] <- NA
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, na_xy, model = m_nugsph), "Coordinates")
})

test_that("folds that leave the trend unidentifiable are rejected", {
  meuse <- meuse_df()
  # Factor trend: removing every observation of one level leaves its
  # coefficient unidentifiable.
  folds <- ifelse(meuse$ffreq == "3", 1L, 2L)
  expect_error(
    fastkcv(log(zinc) ~ ffreq, ~ x + y, meuse, model = m_nugsph, folds = folds),
    "not identifiable"
  )
  expect_error(
    fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, nfold = 1),
    "every observation"
  )
  expect_error(
    fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, beta = 5, folds = rep(1, 155)),
    "every observation"
  )
})

test_that("engine errors are informative", {
  xy <- cbind(c(0, 1, 2), c(0, 0, 0))
  C <- covariance_matrix(gstat::vgm(1, "Exp", 1), xy)
  expect_error(kcv_cov(C[1:2, 1:2], matrix(1, 3, 1), 1:3, 1:3), "n x n")
  expect_error(kcv_cov(C, matrix(1, 2, 1), 1:3, 1:3), "rows")
  expect_error(kcv_cov(C, matrix(1, 3, 1), 1:3, folds = c(1, NA, 2)),
    "`folds`")
  singular <- matrix(1, 3, 3)
  expect_error(kcv_cov(singular, matrix(1, 3, 1), 1:3, 1:3), "not positive definite")
  expect_error(kcv_cov(C, cbind(rep(1, 3), rep(1, 3)), 1:3, 1:3), "rank deficient")
  # The R oracle's guard for a numerically singular Q[I, I].
  expect_error(fold_inverse(matrix(c(1, 1, 1, 1), 2), 4), "Fold 4.*singular")
  expect_equal(fold_inverse(matrix(4), 1), matrix(0.25))
})

test_that("a numerically singular Q[I, I] names the fold by its label", {
  # Zeroing column 10 of Wt (SK, Q = Wt'Wt) makes every block containing
  # row 10 singular; the message must give the label (b), not position 2.
  meuse <- meuse_df()
  p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, beta = 6)
  p$Wt[, 10] <- 0
  folds <- c("b", "a", "c")[rep_len(1:3, 155)]
  expect_identical(folds[10], "b")
  expect_error(kcv_run(p, folds = folds),
    "^Fold b: the matrix Q\\[I, I\\] is numerically singular")
  # Leave-one-out path: a non-positive diagonal of Q. Row 3 has label 153.
  q <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, beta = 6)
  q$qdiag[3] <- 0
  expect_error(kcv_run(q, folds = 155:1),
    "^Fold 153: the matrix Q\\[I, I\\] is numerically singular")
})

test_that("rank-deficient trends are rejected on every BLAS", {
  # The Cholesky of F'C^-1 F missed cbind(1, 1) under MKL and ATLAS; the
  # QR rank check does not depend on the BLAS.
  xy <- cbind(c(0, 1, 2, 4), c(0, 0, 1, 3))
  C <- covariance_matrix(gstat::vgm(1, "Exp", 1), xy)
  near <- cbind(1, 1 + 1e-12 * c(1, -1, 0.5, 2))
  expect_error(kcv_cov_prepare(C, near), "rank deficient")
  expect_error(kcv_cov(C, near, 1:4, 1:4), "rank deficient")
  meuse <- meuse_df()
  expect_error(
    fastkcv(log(zinc) ~ dist + I(2 * dist), ~ x + y, meuse, model = m_nugsph),
    "rank deficient"
  )
  expect_error(
    kcv_prepare(log(zinc) ~ dist + I(2 * dist), ~ x + y, meuse, model = m_nugsph),
    "rank deficient"
  )
  # Simple kriging uses F only through F beta, so its rank does not matter.
  expect_no_error(kcv_cov_prepare(C, near, beta = c(1, 0)))
})

test_that("the rank error names the columns and suggests centering coordinates", {
  meuse <- meuse_df()
  err <- tryCatch(
    fastkcv(log(zinc) ~ dist + I(2 * dist), ~ x + y, meuse, model = m_nugsph),
    error = conditionMessage
  )
  expect_match(err, "column `I\\(2 \\* dist\\)` is \\(nearly\\) a linear combination")
  expect_match(err, "Drop or combine")
  expect_no_match(err, "Center")
  # Unnamed columns (kcv_cov) are given by position.
  expect_error(kcv_cov_prepare(diag(3), cbind(1, rep(1, 3))), "column 2 is")
  # A full quadratic in raw coordinates offset by 1e3 fails the QR check;
  # centering leaves the predictions of a full polynomial unchanged.
  d <- withr::with_seed(45, data.frame(
    x = stats::runif(30) + 1e3, y = stats::runif(30) + 1e3,
    z = stats::rnorm(30)
  ))
  f <- z ~ x + y + I(x^2) + I(y^2) + I(x * y)
  m <- gstat::vgm(1, "Exp", 0.3, 0.1)
  err <- tryCatch(fastkcv(f, ~ x + y, d, model = m), error = conditionMessage)
  expect_match(err, "rank deficient or nearly so: columns .*`I\\(x\\^2\\)`")
  expect_match(err, "Center the coordinates first")
  expect_error(kcv_prepare(f, ~ x + y, d, model = m), "Center the coordinates")
  dc <- transform(d, x = x - mean(x), y = y - mean(y))
  d0 <- transform(d, x = x - 1e3, y = y - 1e3)
  expect_close(
    fastkcv(f, ~ x + y, dc, model = m)$var1.pred,
    fastkcv(f, ~ x + y, d0, model = m)$var1.pred,
    tolerance = 1e-12
  )
})

test_that("C++ engine raises the R engine's fold errors", {
  s_xy <- withr::with_seed(5, matrix(stats::runif(40, 0, 100), ncol = 2))
  C <- covariance_matrix(gstat::vgm(1, "Exp", 30, 0.1), s_xy)
  F <- cbind(1, rep(c(0, 1), c(15, 5)))
  y <- withr::with_seed(6, stats::rnorm(20))
  # Fold 2 holds every row with F[, 2] = 1.
  folds <- rep(c(1, 3, 2), c(8, 7, 5))
  for (eng in list(kcv_cov, kcv_engine_r)) {
    expect_error(eng(C, F, y, folds), "Fold 2: the trend is not identifiable")
    expect_error(eng(C, F, y, rep(7, 20)), "Fold 7 contains every observation")
    expect_error(eng(C, F, y, rep(7, 20), beta = c(0, 1)),
      "Fold 7 contains every observation")
  }
  # Same check through the complement branch (fold larger than n / 2).
  # Fold 2 (rows 4 to 20) leaves only rows with F[, 2] = 1.
  folds_big <- rep(c(1, 2), c(3, 17))
  F_big <- cbind(1, rep(c(1, 0), c(5, 15)))
  expect_error(kcv_cov(C, F_big, y, folds_big), "Fold 2: the trend")
  expect_error(kcv_engine_r(C, F_big, y, folds_big), "Fold 2: the trend")
  # LOO path: a column nonzero in a single row.
  F_loo <- cbind(1, c(1, rep(0, 19)))
  expect_error(kcv_cov(C, F_loo, y, 20:1), "Fold 20: the trend")
  expect_error(kcv_engine_r(C, F_loo, y, 20:1), "Fold 20: the trend")
  # Simple kriging needs no identifiable trend.
  expect_no_error(kcv_cov(C, F, y, folds, beta = c(0, 1)))
  # Single observation, LOO.
  expect_error(kcv_cov(matrix(1), matrix(1), 1, 1), "every observation")
})

test_that("C++ fold inverse detects numerically singular Q[I, I]", {
  expect_null(fold_inverse_cpp(matrix(c(1, 1, 1, 1), 2)))
  expect_null(fold_inverse_cpp(matrix(-1)))
  expect_equal(fold_inverse_cpp(matrix(4)), matrix(0.25))
  A <- matrix(c(2, 1, 1, 3), 2)
  expect_equal(fold_inverse_cpp(A), solve(A), tolerance = tol)
})

test_that("nearly singular Cholesky factors fail without console output", {
  # The factor of diag(1, 1e-34) has rcond < eps: Armadillo's default
  # solve() would print to the console and approximate; we return NULL.
  A <- diag(c(1, 1e-34))
  out <- utils::capture.output(
    {
      v <- fold_inverse_cpp(A)
      b <- buffer_solve_cpp(A, 0L)
    },
    type = "message"
  )
  expect_null(v)
  expect_null(b)
  expect_identical(out, character(0))
})

test_that("inputs above the memory budget are rejected before allocation", {
  # Budget for n = 155: fastkcv() needs one 155 x 155 matrix (192,200 bytes),
  # kcv_cov() two.
  withr::local_options(fastkcv.max_gb = 3e-4)
  meuse <- meuse_df()
  expect_no_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph))
  # Two folds of 78 and 77 points need 194,688 bytes beyond the factor.
  expect_error(
    fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph,
      nfold = rep_len(1:2, 155)),
    "forming the blocks Q\\[I, I\\].*Use more, smaller folds"
  )
  C <- covariance_matrix(m_nugsph, meuse_xy())
  expect_error(
    kcv_cov(C, matrix(1, 155, 1), log(meuse$zinc), seq_len(155)),
    "n = 155 .*2 dense n x n matrices .*fastkcv.max_gb = 0.00039\\)"
  )
  expect_error(kcv_cov_prepare(C, matrix(1, 155, 1)), "fastkcv.max_gb")
  # kcv_cov() counts C and the factor (384,400 bytes) before the two folds'
  # 194,688: LOO fits in 450,000 bytes, two folds do not.
  withr::with_options(list(fastkcv.max_gb = 4.5e-4), {
    two <- rep_len(1:2, 155)
    expect_no_error(kcv_cov(C, matrix(1, 155, 1), log(meuse$zinc)))
    expect_error(kcv_cov(C, matrix(1, 155, 1), log(meuse$zinc), folds = two),
      "forming the blocks")
    p <- kcv_cov_prepare(C, matrix(1, 155, 1))
    expect_error(kcv_run(p, folds = two, y = log(meuse$zinc)),
      "forming the blocks")
  })
  withr::local_options(fastkcv.max_gb = 1e-4)
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph),
    "n = 155 .*1 dense n x n matrix .*memory budget")
  expect_error(kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph),
    "fastkcv.max_gb")
  expect_error(err_memory(1e5, 2), "about 160 GB.*could not be allocated")
  expect_error(err_memory(28285, 1), "about 6.5 GB")
})

test_that("non-finite model parameters and non-positive kappa are rejected", {
  meuse <- meuse_df()
  for (k in c(0, -1)) {
    expect_error(
      fastkcv(log(zinc) ~ 1, ~ x + y, meuse,
        model = gstat::vgm(0.6, "Mat", 300, 0.05, kappa = k)
      ),
      "Mat or Ste component of `model` needs a positive kappa"
    )
  }
  ste <- gstat::vgm(0.6, "Ste", 300, kappa = 1)
  ste$kappa <- 0
  expect_error(validate_model(ste), "positive kappa")
  for (col in c("psill", "range", "anis1", "ang1")) {
    bad <- m_nugsph
    bad[[col]][2] <- if (col == "range") Inf else NA
    expect_error(validate_model(bad), "missing or non-finite parameters")
  }
})

test_that("a trend without terms is rejected", {
  meuse <- meuse_df()
  for (f in list(log(zinc) ~ 0, log(zinc) ~ -1)) {
    expect_error(fastkcv(f, ~ x + y, meuse, model = m_nugsph), "trend has no terms")
  }
  expect_error(kcv_cov_prepare(diag(3), matrix(0, 3, 0)),
    "trend has no terms")
})

test_that("the engine rejects missing values in y, F and beta", {
  set.seed(1)
  xy <- matrix(runif(40), ncol = 2)
  C <- exp(-as.matrix(dist(xy)) / 0.3)
  F <- cbind(1, rnorm(20))
  y <- rnorm(20)
  y_na <- replace(y, 3, NA)
  expect_error(kcv_cov(C, F, y_na, rep(1:4, 5)), "`y` has 1 missing")
  p <- kcv_cov_prepare(C, F)
  expect_error(kcv_run(p, folds = 1:20, y = replace(y, 2, Inf)), "infinite")
  F_na <- F
  F_na[2, 2] <- NA
  expect_error(kcv_cov_prepare(C, F_na), "`F` must be numeric")
  expect_error(kcv_cov_prepare(C, F, beta = c(1, NA)), "`beta` must be")
  expect_error(fastkcv(log(zinc) ~ 1, ~ x + y, meuse_df(), model = m_nugsph,
    beta = "a"), "`beta` must be numeric")
})

test_that("an asymmetric covariance matrix is rejected", {
  set.seed(2)
  xy <- matrix(runif(40), ncol = 2)
  C <- exp(-as.matrix(dist(xy)) / 0.3)
  Ca <- C
  Ca[2, 1] <- 5
  expect_error(kcv_cov(Ca, matrix(1, 20, 1), rnorm(20), 1:20),
    "`C` is not symmetric")
  expect_error(kcv_cov_prepare(Ca, matrix(1, 20, 1)), "not symmetric")
  Cn <- C
  Cn[20, 3] <- NaN
  expect_error(kcv_cov_prepare(Cn, matrix(1, 20, 1)),
    "`C` contains missing or non-finite values")
  # Rounding-level asymmetry (far below 1e-8 times the diagonal) is fine.
  Cr <- C
  Cr[2, 1] <- C[2, 1] + 1e-12
  expect_no_error(kcv_cov_prepare(Cr, matrix(1, 20, 1)))
})

test_that("n above the 32-bit matrix limit is rejected with a clear error", {
  withr::local_options(fastkcv.max_gb = 1e6)
  expect_error(check_memory(65536, 1), "largest supported n = 65535")
  expect_no_error(check_memory(65535, 1))
})

test_that("running out of memory after the factorization is reported", {
  expect_error(raise_status(6, NA, 100, 0),
    "Out of memory while forming the blocks.*smaller folds")
  expect_error(raise_buffer_status(6, 0, NULL, 50, 100),
    "Out of memory while forming the blocks.*`targets` or a smaller")
  # The prepare stage keeps the n x n message.
  expect_error(raise_status(6, NA, 100, 1), "n = 100 .*could not be allocated")
})

test_that("non-finite entries of C are rejected", {
  set.seed(3)
  xy <- matrix(runif(40), ncol = 2)
  C <- exp(-as.matrix(dist(xy)) / 0.3) + diag(0.1, 20)
  F <- matrix(1, 20, 1)
  msg <- "`C` contains missing or non-finite values"
  for (v in c(NaN, NA, Inf)) {
    Cd <- C
    Cd[3, 3] <- v
    expect_error(kcv_cov_prepare(Cd, F), msg)
    expect_error(kcv_cov(Cd, F, rnorm(20), 1:20), msg)
  }
  Ci <- C
  Ci[1, 2] <- Ci[2, 1] <- Inf
  expect_error(kcv_cov_prepare(Ci, F), msg)
  Ci[1, 2] <- Ci[2, 1] <- -Inf
  expect_error(kcv_cov_prepare(Ci, F), msg)
  # Non-finite wins over asymmetry, wherever it is.
  Cb <- C
  Cb[2, 1] <- 5
  Cb[20, 19] <- NaN
  expect_error(kcv_cov_prepare(Cb, F), msg)
  expect_error(raise_status(8, NA, 20, 2), msg)
})

test_that("infinite responses and trend covariates are rejected by fastkcv()", {
  meuse <- meuse_df()
  inf_y <- meuse
  inf_y$z <- log(meuse$zinc)
  inf_y$z[5] <- Inf
  expect_error(fastkcv(z ~ 1, ~ x + y, inf_y, model = m_nugsph),
    "The response has 1 infinite value\\(s\\)")
  expect_error(kcv_prepare(z ~ 1, ~ x + y, inf_y, model = m_nugsph),
    "infinite value")
  # The NA message is unchanged.
  inf_y$z[6] <- NA
  expect_error(fastkcv(z ~ 1, ~ x + y, inf_y, model = m_nugsph),
    "The response has 1 missing value\\(s\\)")
  # meuse has 7 rows with dist = 0, so log(dist) is -Inf there.
  expect_identical(sum(meuse$dist == 0), 7L)
  msg <- "Trend covariates in `formula` contain missing or non-finite values"
  expect_error(fastkcv(log(zinc) ~ log(dist), ~ x + y, meuse, model = m_nugsph), msg)
  expect_error(fastkcv(log(zinc) ~ log(dist), ~ x + y, meuse, model = m_nugsph,
    nfold = rep(1:5, 31)), msg)
  expect_error(fastkcv(log(zinc) ~ log(dist), meuse_sf(), model = m_nugsph), msg)
})

test_that("argument errors come before the factorization", {
  # With a budget too small for any factorization, the argument error wins.
  meuse <- meuse_df()
  withr::local_options(fastkcv.max_gb = 1e-9)
  run <- function(...) fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, ...)
  expect_error(run(), "memory budget")
  expect_error(run(folds = 1:3), "`folds` must have length n")
  expect_error(run(nfold = 0), "`nfold` must be a single positive integer")
  expect_error(run(buffer = -1), "`buffer` must be a single non-negative")
  expect_error(run(buffer = 100, targets = 0), "`targets` must be row numbers")
  expect_error(run(nfold = 5, folds = rep(1:5, 31)), "not both")
})

test_that("`nfold` and `folds` cannot both be given", {
  meuse <- meuse_df()
  f <- rep_len(1:5, nrow(meuse))
  expect_error(
    fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph, nfold = f, folds = f),
    "Give either `nfold` or `folds`, not both."
  )
  p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph)
  expect_error(kcv_run(p, nfold = 5, folds = f), "not both")
  expect_identical(kcv_run(p, folds = f), kcv_run(p, nfold = f))
})

test_that("C++ and R agree on fold identifiability at the 1e-6 boundary", {
  # x is constant outside fold 1 except for a deviation d, so the smallest
  # singular value of U[-I, ] is proportional to d; the threshold is 1e-6.
  set.seed(4)
  n <- 40
  xy <- matrix(runif(2 * n), ncol = 2)
  C <- exp(-as.matrix(dist(xy)) / 0.3) + diag(0.1, n)
  y <- rnorm(n)
  folds <- rep(1:2, c(10, 30))
  sv <- function(d) {
    x <- c(seq(-1, 1, length.out = 10), rep(0, 30))
    x[11] <- d
    x[12] <- -d
    U <- qr.Q(qr(cbind(1, x)))
    list(F = cbind(1, x), s = min(svd(U[folds == 2, ])$d))
  }
  # Choose d so that the singular value is 0.5e-6 and 2e-6.
  s1 <- sv(1)$s
  for (target in c(0.5e-6, 2e-6)) {
    d <- target / s1
    a <- sv(d)
    expect_equal(a$s, target, tolerance = 1e-3)
    cpp <- tryCatch(cov_cv(C, a$F, y, folds), error = identity,
      warning = identity)
    r <- tryCatch(kcv_engine_r(C, a$F, y, folds), error = identity)
    if (target < 1e-6) {
      expect_s3_class(cpp, "error")
      expect_match(conditionMessage(cpp), "Fold 1: the trend is not identifiable")
      expect_identical(conditionMessage(r), conditionMessage(cpp))
    } else {
      # Accepted, with a warning (criterion 4e-12 < 1e-9).
      expect_s3_class(cpp, "fastkcv_weak_trend")
      expect_false(inherits(r, "error"))
    }
  }
})
