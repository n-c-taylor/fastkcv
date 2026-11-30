# Multiplying every partial sill by s multiplies C by s: the residuals do not
# change, the variances are multiplied by s, the z-scores divided by
# sqrt(s). kcv_rescale() applies this to a prepared object without a new
# factorization; scale_vgm() gives the scaled gstat model. A nested model
# with a nugget checks that every component is scaled.

rescale_model <- function() {
  gstat::vgm(0.5, "Sph", 900, 0.1, add.to = gstat::vgm(0.1, "Exp", 200))
}

rescale_cases <- function() {
  list(
    OK = list(f = log(zinc) ~ 1, beta = NULL),
    UK = list(f = log(zinc) ~ sqrt(dist), beta = NULL),
    SK = list(f = log(zinc) ~ sqrt(dist), beta = c(6.9, -2.2))
  )
}

# Leave-one-out, spatial blocks (uneven folds) and buffered leave-one-out,
# as arguments of kcv() and kcv_run().
rescale_schemes <- function(meuse) {
  list(
    LOO = list(),
    blocks = list(folds = fold_blocks(~ x + y, meuse, blocks = 3)),
    buffer = list(buffer = 300)
  )
}

# The formula with two responses and the same trend.
multi_formula <- function(f) update(f, cbind(log(zinc), log(copper)) ~ .)

prepare_case <- function(cs, meuse, model, multi = FALSE) {
  f <- if (multi) multi_formula(cs$f) else cs$f
  kcv_prepare(f, ~ x + y, meuse, model = model, beta = cs$beta)
}

kcv_case <- function(cs, meuse, model, scheme, multi = FALSE) {
  f <- if (multi) multi_formula(cs$f) else cs$f
  do.call(kcv, c(
    list(f, ~ x + y, meuse, model = model, beta = cs$beta), scheme
  ))
}

run_scheme_on <- function(p, scheme) do.call(kcv_run, c(list(p), scheme))

# residual = observed - var1.pred carries the absolute rounding error of the
# prediction (log(zinc) is about 4.7 to 7.5), which can exceed 1e-14 of the
# residuals' own, smaller, magnitude. So residuals are compared on the
# scale of the predictions: max |a - b| <= tolerance * max(1, max |pred|).
expect_residual_close <- function(a, b, pred, tolerance, label) {
  err <- max(abs(a - b)) / max(1, abs(pred))
  expect(
    !is.na(err) && err <= tolerance,
    sprintf("%s: largest difference %.3g of the prediction scale exceeds %.3g.",
      label, err, tolerance)
  )
}

test_that("kcv_rescale() scales every stored matrix as derived", {
  meuse <- meuse_df()
  v <- rescale_model()
  s <- 2.7
  for (cs in rescale_cases()) {
    p <- prepare_case(cs, meuse, v)
    a <- kcv_rescale(p, s)
    expect_s3_class(a, "kcv_prepared")
    expect_identical(names(a), names(p))
    for (nm in c("Wt", "B", "S", "G")) {
      expect_identical(a[[nm]], p[[nm]] / sqrt(s), label = nm)
    }
    expect_identical(a$qdiag, p$qdiag / s)
    for (nm in c("U", "F", "beta", "inp", "rcond")) {
      expect_identical(a[[nm]], p[[nm]], label = nm)
    }
  }
})

test_that("a rescaled prepared object matches kcv() with the scaled model", {
  meuse <- meuse_df()
  v <- rescale_model()
  s <- 2.7
  vs <- scale_vgm(v, s)
  for (cn in names(rescale_cases())) {
    cs <- rescale_cases()[[cn]]
    for (multi in c(FALSE, TRUE)) {
      p <- prepare_case(cs, meuse, v, multi)
      ps <- kcv_rescale(p, s)
      for (sn in names(rescale_schemes(meuse))) {
        scheme <- rescale_schemes(meuse)[[sn]]
        lab <- paste(cn, sn, if (multi) "multi" else "single")
        a <- run_scheme_on(ps, scheme)
        b <- kcv_case(cs, meuse, vs, scheme, multi)
        expect_identical(names(a), names(b), label = lab)
        # Different rounding paths (sC factorized versus the factor of C
        # divided by sqrt(s)), so agreement to a few ulps, not bitwise.
        expect_close(a$var1.pred, b$var1.pred, 1e-14,
          label = paste(lab, "var1.pred"))
        expect_residual_close(a$residual, b$residual, b$var1.pred, 1e-14,
          label = paste(lab, "residual"))
        expect_close(a$var1.var / b$var1.var, rep(1, nrow(b)), 1e-14,
          label = paste(lab, "var1.var relative"))
        # zscore = residual / sqrt(var1.var), so its absolute error is the
        # residual's divided by the standard error (here 0.72 to 1.47): the
        # 1e-14 of the prediction scale above, divided by at most 0.7.
        expect_residual_close(a$zscore, b$zscore, b$var1.pred / 0.7, 1e-14,
          label = paste(lab, "zscore"))
        for (col in setdiff(names(b), c(cv_cols, "geometry"))) {
          expect_identical(a[[col]], b[[col]], label = paste(lab, col))
        }
        # Against the unscaled run: same residuals, variances times s.
        u <- run_scheme_on(p, scheme)
        expect_residual_close(a$residual, u$residual, u$var1.pred, 1e-14,
          label = paste(lab, "residual unscaled"))
        expect_close(a$var1.var / u$var1.var, rep(s, nrow(u)), 1e-14,
          label = paste(lab, "variance ratio"))
      }
    }
  }
})

test_that("rescaling by a power of two is exact", {
  # Multiplying by 4 is exact in binary floating point, and so is every
  # operation of the covariance builder and of the factorization (sums,
  # products, quotients, square roots and fused multiply-adds of scaled
  # operands are the scaled results). The factor of 4C is therefore
  # bitwise 2R, and the rescaled object and its results are identical to
  # those of the scaled model, rcond included.
  meuse <- meuse_df()
  v <- rescale_model()
  v4 <- scale_vgm(v, 4)
  for (cn in names(rescale_cases())) {
    cs <- rescale_cases()[[cn]]
    for (multi in c(FALSE, TRUE)) {
      lab <- paste(cn, if (multi) "multi" else "single")
      ps <- kcv_rescale(prepare_case(cs, meuse, v, multi), 4)
      expect_identical(ps, prepare_case(cs, meuse, v4, multi), label = lab)
      for (sn in names(rescale_schemes(meuse))) {
        scheme <- rescale_schemes(meuse)[[sn]]
        expect_identical(run_scheme_on(ps, scheme),
          kcv_case(cs, meuse, v4, scheme, multi),
          label = paste(lab, sn)
        )
      }
    }
  }
})

test_that("a rescaled run matches krige.cv with the scaled model", {
  meuse <- meuse_df()
  v <- rescale_model()
  s <- 2.7
  vs <- scale_vgm(v, s)
  fv <- withr::with_seed(7, sample(rep(1:5, length.out = nrow(meuse))))
  cases <- rescale_cases()
  # One comparison runs everywhere; the rest are skipped on CRAN (nearly all
  # of their time is spent in gstat).
  expect_cv_equal(
    kcv_run(kcv_rescale(prepare_case(cases$OK, meuse, v), s), folds = fv),
    krige_cv(log(zinc) ~ 1, ~ x + y, meuse, model = vs, nfold = fv)
  )
  skip_on_cran()
  for (cs in cases) {
    ps <- kcv_rescale(prepare_case(cs, meuse, v), s)
    for (folds in list(seq_len(nrow(meuse)), fv)) {
      expect_cv_equal(
        kcv_run(ps, folds = folds),
        krige_cv(cs$f, ~ x + y, meuse, model = vs, beta = cs$beta,
          nfold = folds)
      )
    }
  }
})

test_that("kcv_rescale() of an engine object matches the scaled matrix", {
  meuse <- meuse_df()
  C <- covariance_matrix(rescale_model(), as.matrix(meuse[, c("x", "y")]))
  F <- cbind(1, sqrt(meuse$dist))
  y <- cbind(log(meuse$zinc), log(meuse$copper))
  folds <- rep(1:7, length.out = nrow(meuse))
  for (beta in list(NULL, c(6.9, -2.2))) {
    p <- kcv_engine_prepare(C, F, beta)
    for (s in c(2.7, 4)) {
      a <- kcv_rescale(p, s)
      b <- kcv_engine_prepare(s * C, F, beta)
      lab <- paste(if (is.null(beta)) "OK/UK" else "SK", "s =", s)
      if (s == 4) {
        # Exact, as for the model-based objects above.
        expect_identical(a, b, label = lab)
      } else {
        # B, S and G are empty for simple kriging.
        for (nm in c("Wt", "B", "S", "G", "qdiag")) {
          if (length(b[[nm]]) == 0) {
            expect_identical(a[[nm]], b[[nm]], label = paste(lab, nm))
          } else {
            expect_close(a[[nm]], b[[nm]], 1e-14, label = paste(lab, nm))
          }
        }
        # dpocon's estimate is scale invariant up to rounding.
        expect_equal(a$rcond, b$rcond, tolerance = 1e-12)
        for (nm in c("U", "F", "beta", "inp")) {
          expect_identical(a[[nm]], b[[nm]], label = paste(lab, nm))
        }
      }
      for (fv in list(seq_len(nrow(meuse)), folds)) {
        ra <- kcv_engine_run(a, y, fv)
        rb <- kcv_engine_run(b, y, fv)
        expect_close(ra$pred, rb$pred, 1e-14, label = paste(lab, "pred"))
        expect_close(ra$var / rb$var, rep(1, length(rb$var)), 1e-14,
          label = paste(lab, "var relative")
        )
      }
    }
  }
})

test_that("rescaling by msdr makes the MSDR 1", {
  meuse <- meuse_df()
  v <- rescale_model()
  for (cn in names(rescale_cases())) {
    cs <- rescale_cases()[[cn]]
    p <- prepare_case(cs, meuse, v)
    pm <- prepare_case(cs, meuse, v, multi = TRUE)
    for (sn in names(rescale_schemes(meuse))) {
      scheme <- rescale_schemes(meuse)[[sn]]
      lab <- paste(cn, sn)
      out <- run_scheme_on(p, scheme)
      s <- kcv_metrics(out)$msdr
      out_s <- run_scheme_on(kcv_rescale(p, s), scheme)
      expect_lt(abs(kcv_metrics(out_s)$msdr - 1), 1e-12, label = lab)
      # Per fold, every MSDR is divided by s.
      expect_close(kcv_metrics(out_s, by_fold = TRUE)$msdr,
        kcv_metrics(out, by_fold = TRUE)$msdr / s, 1e-12,
        label = paste(lab, "by fold")
      )
      # Several responses: one factor per response.
      m <- kcv_metrics(run_scheme_on(pm, scheme))
      expect_identical(nrow(m), 2L)
      for (j in 1:2) {
        mj <- kcv_metrics(run_scheme_on(kcv_rescale(pm, m$msdr[j]), scheme))
        expect_lt(abs(mj$msdr[j] - 1), 1e-12,
          label = paste(lab, "response", j)
        )
      }
    }
  }
})

test_that("objects saved without rcond can be rescaled", {
  meuse <- meuse_df()
  p <- prepare_case(rescale_cases()$UK, meuse, rescale_model())
  old <- p
  old$rcond <- NULL
  a <- kcv_rescale(old, 2.7)
  expect_false("rcond" %in% names(a))
  expect_identical(kcv_run(a), kcv_run(kcv_rescale(p, 2.7)))
  expect_output(print(a), "kcv_prepared")
})

test_that("scale_vgm() multiplies every partial sill", {
  v <- rescale_model()
  vs <- scale_vgm(v, 2.5)
  expect_s3_class(vs, "variogramModel")
  expect_identical(class(vs), class(v))
  expect_identical(vs$psill, v$psill * 2.5)
  expect_identical(as.character(vs$model), as.character(v$model))
  for (nm in setdiff(names(v), "psill")) {
    expect_identical(vs[[nm]], v[[nm]], label = nm)
  }
})

test_that("kcv_rescale() and scale_vgm() reject invalid input", {
  meuse <- meuse_df()
  v <- rescale_model()
  p <- prepare_case(rescale_cases()$OK, meuse, v)
  bad <- list(0, -1, NA, NA_real_, NaN, Inf, -Inf, c(1, 2), "2",
    numeric(0), TRUE)
  for (s in bad) {
    expect_error(kcv_rescale(p, s), "`s` must be a single finite number")
    expect_error(scale_vgm(v, s), "`s` must be a single finite number")
  }
  expect_error(kcv_rescale(list(Wt = diag(2)), 2), "kcv_prepared object")
  expect_error(scale_vgm(data.frame(psill = 1), 2), "variogramModel")
  # The rescaled factor is a second n x n matrix.
  withr::with_options(list(fastkcv.max_gb = 1.5 * 8 * nrow(meuse)^2 / 1e9), {
    expect_error(kcv_rescale(p, 2), "2 dense n x n matrices")
  })
})
