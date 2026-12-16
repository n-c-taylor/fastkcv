test_that("permuting rows permutes the output", {
  meuse <- meuse_df()
  m <- oracle_models()$Mat15
  f <- oracle_formulas()$UK
  folds <- rep(1:5, length.out = nrow(meuse))
  base <- fastkcv(f, ~ x + y, meuse, model = m, folds = folds)
  p <- withr::with_seed(5, sample(nrow(meuse)))
  perm <- fastkcv(f, ~ x + y, meuse[p, ], model = m, folds = folds[p])
  for (col in c(cv_cols, "fold", "x", "y")) {
    expect_equal(perm[[col]], base[[col]][p], tolerance = tol, label = col)
  }
})

test_that("residual and zscore identities hold", {
  cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse_df(), model = oracle_models()$Sph)
  expect_equal(cv$residual, cv$observed - cv$var1.pred)
  expect_equal(cv$zscore, cv$residual / sqrt(cv$var1.var))
})

test_that("data.frame, sf and sp inputs agree and keep their class", {
  m <- oracle_models()$NugSph
  f <- oracle_formulas()$UK
  a <- fastkcv(f, ~ x + y, meuse_df(), model = m)
  b <- fastkcv(f, meuse_sf(), model = m)
  c <- fastkcv(f, meuse_sp(), model = m)
  d <- fastkcv(f, meuse_sp(), m) # model in third position, as krige.cv allows
  expect_s3_class(a, "data.frame")
  expect_false(inherits(a, "sf"))
  expect_identical(names(a), c(cv_cols, "fold", "x", "y"))
  expect_s3_class(b, "sf")
  expect_identical(sf::st_crs(b), sf::st_crs(meuse_sf()))
  expect_s4_class(c, "SpatialPointsDataFrame")
  expect_identical(sp::proj4string(c), sp::proj4string(meuse_sp()))
  expect_cv_equal(a, b)
  expect_cv_equal(a, c)
  expect_cv_equal(a, d)
})

test_that("sp output has the coordinate names of krige.cv()", {
  m <- oracle_models()$NugSph
  sp_in <- meuse_sp()
  g <- krige_cv(log(zinc) ~ 1, sp_in, model = m, nfold = 5)
  outs <- list(
    loo = fastkcv(log(zinc) ~ 1, sp_in, model = m),
    buffer = fastkcv(log(zinc) ~ 1, sp_in, model = m, buffer = 200,
      targets = c(4, 90)),
    multi = fastkcv(cbind(log(zinc), log(lead)) ~ 1, sp_in, model = m, nfold = 5)
  )
  for (nm in names(outs)) {
    expect_identical(sp::coordnames(outs[[nm]]), sp::coordnames(g), label = nm)
    expect_true(all(c("x", "y") %in% names(as.data.frame(outs[[nm]]))),
      label = nm)
  }
  expect_identical(names(as.data.frame(outs$loo)), names(as.data.frame(g)))
  expect_identical(as.data.frame(outs$buffer)$x, meuse_df()$x[c(4, 90)])
})

test_that("verbose and debug.level are accepted and ignored", {
  expect_no_error(
    fastkcv(log(zinc) ~ 1, ~ x + y, meuse_df(), model = oracle_models()$Exp,
      verbose = FALSE, debug.level = 0)
  )
})

test_that("CV weights are zero on the hold-out set, keep the trend, give var", {
  n <- 40
  m <- gstat::vgm(1, "Exp", 250, 0.2)
  d <- simulate_field(n, m, seed = 7)
  xy <- as.matrix(d[, c("x", "y")])
  C <- covariance_matrix(m, xy)
  # With y = diag(n) (and beta = 0 for SK) the prediction is the weight matrix.
  check <- function(W, var, F, held, sk) {
    expect_close(W[held], rep(0, sum(held)), label = "weights on the hold-out set")
    if (!sk) expect_close(W %*% F, F, label = "W F")
    A <- diag(n) - W
    expect_close(var, rowSums((A %*% C) * A), label = "var")
  }
  folds <- list(loo = seq_len(n), k5 = rep(1:5, length.out = n))
  for (f in list(z ~ 1, z ~ cov1)) {
    F <- stats::model.matrix(f, d)
    for (sk in c(FALSE, TRUE)) {
      beta <- if (sk) rep(0, ncol(F))
      for (fo in folds) {
        res <- cov_cv(C, F, diag(n), fo, beta = beta)
        check(res$pred, res$var, F, outer(fo, fo, "=="), sk)
      }
      p <- kcv_prepare(f, ~ x + y, d, model = m, beta = beta)
      cv <- kcv_run(p, buffer = 150, y = diag(n))
      held <- as.matrix(stats::dist(xy)) <= 150
      expect_identical(cv$n_heldout[seq_len(n)], as.integer(rowSums(held)))
      check(matrix(cv$var1.pred, n), cv$var1.var[seq_len(n)], F, held, sk)
    }
  }
})
