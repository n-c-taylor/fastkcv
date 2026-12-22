# Changelog

## fastkcv (development version)

- [`kcv_tune()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_tune.md)
  respects parameter bounds even when the starting model is outside
  them, tries a zero nugget unless a positive lower bound excludes it,
  and can recover from a numerically singular starting model.
- A fold or buffer of more than one observation whose removal leaves the
  trend barely identifiable now gives a warning (in
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md),
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md),
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md),
  [`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md)
  and
  [`kcv_tune()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_tune.md)):
  its predictions can be inaccurate even when the covariance matrix is
  well conditioned.
- Clearer names: `kcv()` is now
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
  (spmodel also exports a `kcv()`), `kcv_engine()` is now
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  and `kcv_engine_prepare()` is now
  [`kcv_cov_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md).
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  returns the data.frame of
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
  (without coordinates), and `kcv_run(prepared, y = )` runs objects from
  [`kcv_cov_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md),
  replacing `kcv_engine_run()`. The old names are removed.
- The memory check of
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  (and of
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  with a
  [`kcv_cov_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  object) now counts the user’s covariance matrix when forming the
  folds, so very large folds stop with an error up front instead of
  exceeding the `fastkcv.max_gb` budget.
- New
  [`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md)
  cross-validates a variogram model by leave-one-out, k-fold or buffered
  leave-one-out for many nugget values from one eigendecomposition and
  returns the
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  of each value.
- New
  [`kcv_tune()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_tune.md)
  chooses the range, nugget and `kappa` of a variogram model by
  minimizing the mean squared cross-validation error, and calibrates its
  sill.
- Preparing the factorization is faster at large n: the covariance
  matrix is built with less work per pair and fewer passes over memory.
  `"Mat"` and `"Ste"` models with `kappa` 0.5, 1.5 or 2.5 use closed
  forms instead of the Bessel function. Results agree with earlier
  versions up to rounding.

## fastkcv 0.8.1

- `kcv_metrics(by_fold = TRUE)` now errors when the rows of an output
  with `cv_cov` were reordered or subset, instead of giving a wrong
  `chi2`.
- The `fastkcv.max_gb` memory check now counts the work memory of each
  fold and of each buffered hold-out set, so a run with large folds or a
  large `buffer` errors up front instead of exhausting memory.

## fastkcv 0.8.0

- [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  gains columns `crps` and `log_score`: the mean continuous ranked
  probability score and the mean negative log density of the Gaussian
  predictive distributions.
- [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  gains columns `interval_score_*`, the mean interval score of the
  prediction interval at each level, and `cor2`, the squared correlation
  of observed and predicted values. It now requires the `observed`
  column, which `kcv()`,
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  and
  [`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
  always return.
- `kcv()` and
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  gain `return_cov`: with `TRUE`, the output carries the covariance
  matrix of the cross-validation residuals within each fold as attribute
  `cv_cov`.
- `kcv_metrics(by_fold = TRUE)` gains columns `chi2` and `chi2_p` when
  the output carries `cv_cov`: each fold’s chi-square statistic of the
  residuals, which accounts for their correlation, and its p-value.
- An [`offset()`](https://rdrr.io/r/stats/offset.html) term in `formula`
  is now an error. It was silently ignored, as
  [`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
  ignores it.
- New
  [`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md)
  cross-validates `R` random fold draws from one factorization and
  returns the
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  of each draw with their mean and standard deviation.
- Vignette: a section on the scoring columns, the per-fold chi-square
  statistic and
  [`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md).

## fastkcv 0.7.1

- `sp` input must hold points (`SpatialPoints*`, `SpatialPixels*` or
  `SpatialGrid*`). Polygons and `SpatialMultiPoints` were accepted:
  polygons were replaced by their label points, and the value of each
  `SpatialMultiPoints` feature was copied to every one of its points.
- `kcv_metrics(by_fold = TRUE)` is much faster with many folds, such as
  the output of leave-one-out or buffered leave-one-out.

## fastkcv 0.7.0

- Sill calibration:
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  gains a column `msdr`, the mean squared z-score. Multiplying every
  partial sill by `s` leaves the residuals unchanged and divides the
  MSDR by `s`, so `msdr` is the exact factor that makes it 1. The new
  `kcv_rescale(prepared, s)` returns the prepared object of the scaled
  model without a new factorization, and `scale_vgm(model, s)` the
  scaled gstat model.
- Prepared objects saved by fastkcv before 0.6.0 (without a condition
  number) can no longer be printed; run
  [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  again.

## fastkcv 0.6.1

- For `sp` input, the output’s coordinates keep the names of the input
  (`x`, `y`), as in
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html).
  They were named `coords.x1` and `coords.x2`, so `as.data.frame(cv)$x`
  was `NULL`.
- When several responses exceed the memory budget, the error from
  `kcv_engine_run()` suggests batches with `kcv_engine_run()`. It named
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md),
  which does not accept objects from `kcv_engine_prepare()`.
- The error for a numerically singular `F'C^-1 F` no longer suggests a
  simpler trend. It means the covariance matrix is too ill-conditioned,
  and it suggests a nugget.
- Documentation: benchmark figures in the vignette and `README.md`
  checked against the benchmark results and corrected where they
  differed; claims about spatialsample, hetGP and RobustGaSP stated as
  their manuals support; “prepared object” and “hold-out set” defined
  where they first appear; the comparison with a per-fold refit shown as
  a table.

## fastkcv 0.6.0

- The factorization estimates the reciprocal condition number of the
  covariance matrix. Prepared objects store and print it, and a warning
  is given below `getOption("fastkcv.rcond_warn", 1e-13)`. Below that
  value, the error in the predictions reached 1e-3 of the leave-one-out
  RMSE in the benchmark, for
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
  too.
- Giving both `nfold` and `folds` is an error.
- `kcv()` given a fitted spmodel model stops with a pointer to
  [`spmodel::kcv()`](https://usepa.github.io/spmodel/reference/kcv.html),
  which has the same name.
- The per-fold trend identifiability criterion (smallest singular value
  of the remaining rows of an orthonormal trend basis at least 1e-6) is
  documented in `?kcv_engine`.
- `kcv_run(y = )` reports missing and infinite values with separate
  messages, as `kcv()` does.
- Vignette: corrected comparisons with DiceKriging (which handles a
  nugget, and has `cv()` for k-fold), a new comparison with spmodel, and
  benchmark results rerun on the current code.

## fastkcv 0.5.0

- New variogram models `Cir`, `Pen`, `Bes`, `Wav` and `Hol`.
- The bounded linear model (`Lin` with a positive range) is rejected
  with its own message: its covariance is not positive definite in two
  dimensions.
- The error for a rank-deficient trend names the columns concerned and
  gives the condition number of the trend matrix. When the trend uses
  the coordinates, it suggests centering them.
- Triangular solves no longer fall back to an approximate solution when
  the matrix is numerically singular; such cases are errors.
- Documentation website at <https://n-c-taylor.github.io/fastkcv/>.

## fastkcv 0.4.1

- Ordinary and universal kriging estimate the trend in an orthonormal
  basis of the trend matrix, so trends in large raw coordinates (such as
  a quadratic trend in UTM meters) stay accurate. Such a trend was off
  by 0.2 before.
- The rank of the trend matrix is checked with a pivoted QR before the
  factorization, so a rank-deficient trend is rejected with every BLAS.
  MKL and ATLAS accepted `cbind(1, 1)`.
- An infinite response or a non-finite trend covariate (for example
  `log(0)`) is an error. They gave NaN predictions or a raw Armadillo
  error.
- `kcv_engine_prepare()` rejects a covariance matrix with missing or
  infinite entries.
- Missing column names of a matrix response are treated like empty ones.
- Several responses with `sf` or `sp` input: the output takes only the
  geometry or the CRS from the input, which is faster and uses less
  memory.
- `kcv_engine_run()` counts one output column per response in its memory
  check, so it accepts more responses within the same budget.
- Tests and vignette use one BLAS thread when run on CRAN.
- `README.md`: installation with `pak` and with the vignette built.

## fastkcv 0.4.0

- Several responses from one factorization: a matrix left-hand side
  (`cbind(z1, z2) ~ 1`, or a matrix column) in `kcv()` and
  [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md),
  and new responses for a prepared object with
  `kcv_run(prepared, y = )`, for every fold scheme and buffered
  leave-one-out. The output stacks one block per response with a
  `response` column;
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  summarizes each response.
- Simple kriging takes one `beta` for all responses or a p x T matrix,
  also in `kcv_run(beta = )` and `kcv_engine_run(beta = )`.
- With several responses, the run stage is checked against the memory
  budget before the factorization, and the error suggests a batch size.

## fastkcv 0.3.1

- Vignette and `README.md`.
- Buffered leave-one-out is faster for large hold-out sets.
- `kcv_engine_prepare()` copies the covariance matrix once instead of
  twice, and leave-one-out builds its fold indices in linear time.
- A Mat or Ste component with `kappa <= 0`, or a non-finite model
  parameter, is an error. `kappa = 0` gave a pure nugget model silently.
- A trend without terms (`z ~ 0`) is an error, as in gstat.
- Buffered leave-one-out no longer drops a neighbor at distance about
  the radius through rounding.
- [`fold_blocks()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  with very small cells no longer gives missing fold ids.
- `kcv_engine()` and `kcv_engine_prepare()` reject missing or non-finite
  `y`, `F` and `beta`, and an asymmetric covariance matrix.
- Clear errors for more than 65,535 observations and for running out of
  memory after the factorization.
- [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  rejects duplicate levels.

## fastkcv 0.3.0

- Fold builders
  [`fold_random()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  (the same draw as `krige.cv(nfold = k)`),
  [`fold_blocks()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  and
  [`fold_kmeans()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md).
- Buffered leave-one-out (`buffer`), optionally for a subset of
  `targets`, with the number of held-out observations in `n_heldout`.
  Errors name the point, the radius and the size of its hold-out set.
- [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md):
  RMSE, MAE, bias, z-score mean and variance, and prediction-interval
  coverage, overall or per fold.
- [`fold_kmeans()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  does not show
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html)’s
  Quick-TRANSfer warning unless `algorithm` is given.
- Prepared objects store the factor in a new layout that makes k-fold
  runs faster; objects saved with 0.2.0 must be recreated.

## fastkcv 0.2.0

- The covariance matrix and the cross-validation are computed in C++.
  `Mat` and `Ste` models stay finite for large `kappa`.
- [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  and
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md):
  factorize once, cross-validate any number of fold schemes.
  `kcv_engine_prepare()` and `kcv_engine_run()` do the same from a
  precomputed covariance matrix. Prepared objects can be saved with
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html).
- `kcv()` builds the covariance matrix in place and needs one n x n
  matrix.
- Memory requirements are checked up front against
  `getOption("fastkcv.max_gb", 6.4)`.

## fastkcv 0.1.0

First version.

- `kcv()`: exact leave-one-out and k-fold cross-validation for global
  simple, ordinary and universal kriging from one factorization of the
  covariance matrix. Same inputs (`formula`, `locations`, `data`,
  `model`, `nfold`, `beta`) and output as
  [`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html),
  for data.frame, `sf` and `sp` data; a scalar `nfold` draws the same
  folds as
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
  under the same seed.
- Variogram models `Nug`, `Exp`, `Sph`, `Gau`, `Mat` and `Ste`, nested
  sums and 2D geometric anisotropy.
- `kcv_engine()`: the same computation from a precomputed covariance
  matrix, also for a matrix-valued response.
- Errors for local neighborhoods, block kriging, unbounded variogram
  models, geographic coordinates, missing responses and duplicate
  locations.
