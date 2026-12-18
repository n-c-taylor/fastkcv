# fastkcv

Fast, exact cross-validation for global kriging, as a companion to
[gstat](https://CRAN.R-project.org/package=gstat).
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
refits the kriging system for every fold, which is slow when there are
many folds.
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
takes the same inputs and returns the same output, in agreement with
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
to numerical precision, but factorizes the covariance matrix of the
observations only once. It is much faster, most of all for leave-one-out
and many folds.

## Installation

Using `remotes`:

``` r

# install.packages("remotes")
remotes::install_github("n-c-taylor/fastkcv", build_vignettes = TRUE)
```

Using `pak` (faster):

``` r

# install.packages("pak")
pak::pkg_install("n-c-taylor/fastkcv")
```

The package contains C++ code, so installing from GitHub needs a
compiler toolchain: Rtools on Windows, the Xcode command line tools on
macOS.

## Example

``` r

library(fastkcv)
library(gstat)
data(meuse, package = "sp")
v <- vgm(0.59, "Sph", 897, 0.05)

# Leave-one-out: the same output as krige.cv(), much faster
cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
all.equal(cv, krige.cv(log(zinc) ~ 1, ~ x + y, meuse, model = v)) # TRUE
kcv_metrics(cv)

# Factorize once, then try several fold designs
p <- kcv_prepare(log(zinc) ~ sqrt(dist), ~ x + y, meuse, model = v)
kcv_metrics(kcv_run(p, folds = fold_blocks(~ x + y, meuse, blocks = 3)))
# Buffered leave-one-out: also hold out the neighbors within 300 m
kcv_metrics(kcv_run(p, buffer = 300))
```

## Functions

**Cross-validation**

- [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md):
  cross-validation with the inputs and output of
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html).
- [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md),
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md):
  factorize once, then cross-validate any number of fold designs or
  responses from it.
- [`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md):
  average the metrics over repeated random fold draws.

**Fold designs**

- [`fold_random()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md),
  [`fold_blocks()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md),
  [`fold_kmeans()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md):
  random folds (as in
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)),
  spatial blocks, or k-means clusters of the locations.

**Scores and summaries**

- [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md):
  RMSE, bias, z-scores, interval coverage and proper scores of a
  cross-validation, overall or per fold.

**Sill calibration**

- [`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md),
  [`scale_vgm()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md):
  rescale the sill of a prepared model or of a gstat model, for example
  so that the mean squared z-score is 1.

**Variogram tuning**

- [`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md):
  cross-validate a model for many nugget values at once.
- [`kcv_tune()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_tune.md):
  choose the range, nugget and smoothness of a model by
  cross-validation.

**Precomputed covariance matrix**

- [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md),
  [`kcv_cov_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md):
  the same computation from any covariance matrix, not only a gstat
  variogram model.

## Performance

Leave-one-out at n = 1,000 takes 0.07 s against 68 s for
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
(OpenBLAS); the gain is smallest for a few large folds. Timings, BLAS
settings and memory use are in
[`vignette("fastkcv")`](https://n-c-taylor.github.io/fastkcv/articles/fastkcv.md),
which also covers the fold designs and buffered leave-one-out.

## Scope

The common gstat variogram models (the list is in
[`?fastkcv`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)),
nested sums of them and 2D geometric anisotropy, with simple, ordinary
and universal kriging. Global kriging only: each prediction uses all
observations that are not held out, not a local neighborhood. Local
neighborhoods (`nmax`, `nmin`, `maxdist`), block kriging and unbounded
variograms are not supported and give an error. Coordinates must be
projected (planar, in the units of the variogram range): `sf` and `sp`
objects with a geographic CRS give an error, while data.frame
coordinates and objects without a CRS are used as given. The variogram
is not refitted in each fold, which makes the error optimistic for a
fitted model (see
[`?fastkcv`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)).
Memory is one n x n matrix (8 n^2 bytes, 3.2 GB at n = 20,000), checked
before anything is allocated.

## Related packages

fastkcv is a companion to gstat, not a fork: fitting variograms and
kriging new locations stay with gstat. The vignette compares it with
DiceKriging, spmodel, blockCV and spatialsample.

## Use of AI tools

This package was developed with the help of AI coding assistants, used
for writing and reviewing code, tests and documentation. The author
directed the work and is responsible for the package; its results are
checked against
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
and independent R implementations by the test suite.
