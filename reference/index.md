# Package index

## Cross-validation

Start here.
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
replaces a call to
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html).
To compare several fold designs, buffer radii or responses on the same
data and model, factorize once with
[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
and run each with
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md);
[`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md)
averages the metrics over repeated random fold draws, since one draw is
noisy.

- [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
  : Fast exact cross-validation for global kriging
- [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  : Factorize once, cross-validate many times
- [`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md)
  : Average metrics over repeated random folds

## Fold designs

Build the folds to pass as `folds`: random folds as in
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html),
or spatial blocks and k-means clusters when nearby observations should
be held out together, so that the scores reflect prediction away from
the data.

- [`fold_random()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  [`fold_blocks()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  [`fold_kmeans()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
  : Fold builders for cross-validation

## Scores and summaries

Turn a cross-validation into numbers to compare models or fold designs:
prediction error, calibration of the kriging variances and proper
scores, overall or per fold.

- [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  : Summary statistics of a cross-validation

## Sill calibration

When the z-scores show that the kriging variances are too large or too
small, rescale the sill of the model, for example by the `msdr` of
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md),
without a new factorization.

- [`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)
  [`scale_vgm()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)
  : Rescale the sill of a prepared model

## Variogram tuning

Choose variogram parameters by cross-validation instead of by fitting
the empirical variogram: score a model for many nugget values in one
call, or tune its range, nugget and smoothness.

- [`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md)
  : Compare nugget values by cross-validation
- [`kcv_tune()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_tune.md)
  : Tune a variogram model by cross-validation

## Precomputed covariance matrix

For a covariance matrix that does not come from a gstat variogram model
(another package’s kernel, or one built by hand): the same
cross-validation from the matrix itself.

- [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  [`kcv_cov_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  : Cross-validation from your own covariance matrix
