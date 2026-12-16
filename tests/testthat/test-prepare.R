test_that("kcv_run(kcv_prepare()) equals fastkcv() for OK, UK and SK", {
  meuse <- meuse_df()
  k7 <- withr::with_seed(11, sample(rep(1:7, length.out = nrow(meuse))))
  cases <- list(
    list(f = log(zinc) ~ 1, beta = NULL),
    list(f = log(zinc) ~ sqrt(dist), beta = NULL),
    list(f = log(zinc) ~ 1, beta = 5.9)
  )
  for (cs in cases) {
    p <- kcv_prepare(cs$f, ~ x + y, meuse, model = m_nugsph, beta = cs$beta)
    expect_s3_class(p, "kcv_prepared")
    expect_cv_equal(
      kcv_run(p),
      fastkcv(cs$f, ~ x + y, meuse, model = m_nugsph, beta = cs$beta)
    )
    expect_cv_equal(
      kcv_run(p, folds = k7),
      fastkcv(cs$f, ~ x + y, meuse, model = m_nugsph, beta = cs$beta, folds = k7)
    )
  }
})

test_that("one prepared object serves several fold schemes and input types", {
  for (loc in list(meuse_sf(), meuse_sp())) {
    p <- kcv_prepare(log(zinc) ~ sqrt(dist), loc, model = m_nugsph)
    schemes <- list(
      seq_len(155),
      rep(1:5, length.out = 155),
      withr::with_seed(4, sample(rep(1:25, length.out = 155)))
    )
    for (folds in schemes) {
      a <- kcv_run(p, nfold = folds)
      b <- fastkcv(log(zinc) ~ sqrt(dist), loc, model = m_nugsph, nfold = folds)
      expect_identical(class(a), class(b))
      expect_cv_equal(a, b)
    }
  }
})

test_that("random nfold draws the same folds as fastkcv()", {
  meuse <- meuse_df()
  p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph)
  a <- withr::with_seed(9, kcv_run(p, nfold = 5))
  b <- withr::with_seed(9, fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph,
    nfold = 5))
  expect_identical(a, b)
})

test_that("return_cov gives Q[I, I]^-1 per fold (OK, UK, SK; LOO, k-fold)", {
  meuse <- meuse_df()
  C <- covariance_matrix(m_nugsph, meuse_xy())
  k7 <- withr::with_seed(11, sample(rep(1:7, length.out = 155)))
  f_ok <- cbind(log(zinc), log(copper)) ~ 1
  cases <- list(
    list(f = f_ok, F = matrix(1, 155, 1), beta = NULL),
    list(f = cbind(log(zinc), log(copper)) ~ sqrt(dist),
      F = cbind(1, sqrt(meuse$dist)), beta = NULL),
    list(f = f_ok, F = matrix(1, 155, 1), beta = 5.9)
  )
  for (cs in cases) {
    Q <- q_parts_r(C, cs$F, matrix(0, 155, 1), cs$beta)$Q
    p <- kcv_prepare(cs$f, ~ x + y, meuse, model = m_nugsph, beta = cs$beta)
    for (folds in list(seq_len(155), k7)) {
      cv <- fastkcv(cs$f, ~ x + y, meuse, model = m_nugsph, folds = folds,
        beta = cs$beta, return_cov = TRUE)
      expect_identical(kcv_run(p, folds = folds, return_cov = TRUE), cv)
      V <- attr(cv, "cv_cov")
      expect_identical(names(V), as.character(sort(unique(folds))))
      for (f in names(V)) {
        I <- which(folds == as.numeric(f))
        expect_close(V[[f]], solve(Q[I, I, drop = FALSE]), tolerance = 1e-10)
      }
    }
  }
  expect_null(attr(kcv_run(p, folds = k7), "cv_cov"))
})

test_that("kcv_cov_prepare() and kcv_run() equal kcv_cov(), including T > 1", {
  d <- simulate_field(60, gstat::vgm(1, "Exp", 250, 0.2), seed = 21)
  C <- covariance_matrix(gstat::vgm(1, "Exp", 250, 0.2),
    as.matrix(d[, c("x", "y")]))
  F <- cbind(1, d$x, d$cov1)
  Y <- cbind(d$z, d$z^2, withr::with_seed(5, stats::rnorm(60)))
  # serialize(): `C0 <- C` shares storage and would hide an in-place write.
  C0 <- serialize(C, NULL)
  p <- kcv_cov_prepare(C, F)
  ps <- kcv_cov_prepare(C, F, beta = c(2, 0, 0.3))
  expect_identical(serialize(C, NULL), C0)
  for (folds in list(seq_len(60), rep(1:6, 10), rep(c(1, 2), c(40, 20)))) {
    expect_identical(kcv_run(p, folds = folds, y = Y),
      kcv_cov(C, F, Y, folds = folds))
    expect_identical(kcv_run(ps, folds = folds, y = Y),
      kcv_cov(C, F, Y, folds = folds, beta = c(2, 0, 0.3)))
  }
})

test_that("prepared objects survive saveRDS()", {
  p <- kcv_prepare(log(zinc) ~ sqrt(dist), ~ x + y, meuse_df(), model = m_nugsph)
  f <- withr::local_tempfile(fileext = ".rds")
  saveRDS(p, f)
  q <- readRDS(f)
  folds <- rep(1:4, length.out = 155)
  expect_identical(kcv_run(q, folds = folds), kcv_run(p, folds = folds))
})

test_that("print method summarizes the prepared object", {
  meuse <- meuse_df()
  expect_output(print(kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse,
    model = m_nugsph)), "ordinary kriging, n = 155, p = 1")
  expect_output(print(kcv_prepare(log(zinc) ~ dist, ~ x + y, meuse,
    model = m_nugsph)), "universal kriging, n = 155, p = 2")
  expect_output(print(kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse,
    model = m_nugsph, beta = 6)), "simple kriging")
  expect_output(print(kcv_cov_prepare(diag(3), matrix(1, 3, 1))),
    "from a covariance matrix")
})

test_that("prepare/run argument errors", {
  meuse <- meuse_df()
  pe <- kcv_cov_prepare(diag(3), matrix(1, 3, 1))
  expect_error(kcv_run(pe), "pass them as `y`")
  expect_error(kcv_run(pe, buffer = 1, y = 1:3), "need coordinates")
  expect_error(kcv_run(list()), "kcv_prepared")
  expect_error(kcv_run(pe, y = 1:4), "`y` must")
  expect_error(kcv_run(pe, folds = c(1, NA, 2), y = 1:3), "`folds` must")
  expect_error(kcv_cov_prepare(diag(3)[, 1:2], matrix(1, 3, 1)), "square")
  expect_error(kcv_cov_prepare(diag(3), matrix(1, 2, 1)), "rows")
  expect_error(kcv_cov_prepare(diag(3), matrix(1, 3, 1), beta = 1:2),
    "`beta` has length")
  expect_error(kcv_cov_prepare(matrix(1, 3, 3), matrix(1, 3, 1)),
    "not positive definite")
  p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = m_nugsph)
  expect_error(kcv_run(p, nfold = 1), "every observation")
  expect_error(kcv_run(p, return_cov = NA), "TRUE or FALSE")
  expect_error(kcv_run(p, buffer = 100, return_cov = TRUE), "with `buffer`")
  k2 <- rep(1:2, length.out = 155)
  withr::with_options(list(fastkcv.max_gb = 2e-4), expect_error(
    kcv_run(p, folds = k2, return_cov = TRUE), "fold covariance matrices"
  ))
  # 5e-4 GB fits the fold work with the fold matrices or with two
  # responses, not all three.
  Y2 <- cbind(log(meuse$zinc), log(meuse$copper))
  withr::with_options(list(fastkcv.max_gb = 5e-4), {
    expect_no_error(kcv_run(p, folds = k2, y = Y2))
    expect_error(kcv_run(p, folds = k2, y = Y2, return_cov = TRUE),
      "2 responses at n = 155")
  })
})
