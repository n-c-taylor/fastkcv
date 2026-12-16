# fastkcv

Fast, exact cross-validation for global kriging, as a companion to
[gstat](https://CRAN.R-project.org/package=gstat).
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
takes the same inputs as
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
and returns the same output. It factorizes the covariance matrix of the
observations once, instead of refitting the kriging system for every
fold, and the results agree with
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
to numerical precision. A covariance matrix too ill-conditioned for that
(typically a Gaussian model without a nugget) gives a warning.

- Leave-one-out, k-fold and buffered (spatial) leave-one-out
  cross-validation for simple, ordinary and universal kriging.
- gstat variogram models `Nug`, `Exp`, `Sph`, `Gau`, `Mat`, `Ste`,
  `Cir`, `Pen`, `Bes`, `Wav` and `Hol`, nested sums of them and 2D
  geometric anisotropy. data.frame, `sf` and `sp` data.
- Random, spatial block and k-means fold builders, and
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  to compare fold designs (RMSE, bias, z-scores, interval coverage,
  MSDR);
  [`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)
  calibrates the sill from the MSDR.
- Proper scores of the predictive distribution (CRPS, log score,
  interval scores), a per-fold chi-square test from the within-fold
  residual covariances, and
  [`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md)
  for repeated random fold draws; the vignette section “Scoring and
  repeated fold draws” shows them.
- [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  factorizes once and returns a prepared object;
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  runs any number of fold schemes on it.
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
  does the same from a precomputed covariance matrix.
- Several responses at the same locations, cross-validated from one
  factorization: a matrix left-hand side (`cbind(z1, z2) ~ 1`), or new
  responses for a prepared object (`kcv_run(prepared, y = )`).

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

# Leave-one-out, as krige.cv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
kcv_metrics(cv)

# One factorization, several fold designs
p <- kcv_prepare(log(zinc) ~ sqrt(dist), ~ x + y, meuse, model = v)
set.seed(1)
kcv_metrics(kcv_run(p, folds = fold_random(~ x + y, meuse, k = 10)))
kcv_metrics(kcv_run(p, folds = fold_blocks(~ x + y, meuse, blocks = 3)))
kcv_metrics(kcv_run(p, buffer = 300))
```

## Performance

Leave-one-out at n = 1,000 takes 0.07 s against 68 s for
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
(OpenBLAS); the gain is smallest for a few large folds. Timings, BLAS
settings and memory use are in
[`vignette("fastkcv")`](https://n-c-taylor.github.io/fastkcv/articles/fastkcv.md),
which also covers the fold designs and buffered leave-one-out.

## Scope

Global kriging only: every observation is in the kriging neighborhood.
Local neighborhoods (`nmax`, `nmin`, `maxdist`), block kriging and
unbounded variograms are not supported and give an error. Coordinates
must be projected (planar, in the units of the variogram range): `sf`
and `sp` objects with a geographic CRS give an error, while data.frame
coordinates and objects without a CRS are used as given. The variogram
is not refitted in each fold. Memory is one n x n matrix (8 n^2 bytes,
3.2 GB at n = 20,000), checked before anything is allocated.

## Related packages

fastkcv is a companion to gstat, not a fork: fitting variograms and
kriging new locations stay with gstat. The vignette compares it with
DiceKriging, spmodel, blockCV and spatialsample.

## Use of AI tools

This package was developed with the help of an AI coding assistant
(Anthropic’s Claude Opus 5.5), used for writing and reviewing code,
tests and documentation. The author directed the work and is responsible
for the package; its results are checked against
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
and independent R implementations by the test suite.
