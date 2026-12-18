# Fast exact cross-validation for global kriging

A drop-in companion to
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
for global kriging (every observation in the kriging neighborhood).
Instead of refitting the kriging system once per fold, `fastkcv()`
factorizes the covariance matrix once and obtains every fold's
predictions and variances from it. Results match
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
to numerical precision; when the covariance matrix is so ill-conditioned
that this precision is lost (in both packages), a warning says so (see
"Ill-conditioned covariance matrices").

## Usage

``` r
fastkcv(
  formula,
  locations,
  data,
  model,
  nfold,
  folds = NULL,
  beta = NULL,
  buffer = NULL,
  targets = NULL,
  return_cov = FALSE,
  ...
)
```

## Arguments

- formula:

  Formula defining the response and the trend, e.g. `log(zinc) ~ 1` or
  `log(zinc) ~ sqrt(dist)`. A matrix response, such as
  `cbind(log(zinc), log(copper)) ~ 1` or a matrix column of `data`,
  cross-validates each column with the same model, trend and folds; see
  "Several responses" below. Offsets
  ([`offset()`](https://rdrr.io/r/stats/offset.html) terms) are not
  supported: subtract the offset from the response instead.

- locations:

  A formula giving the coordinates (e.g. `~x + y`) when `data` is a
  data.frame, or an `sf` object or `sp` `Spatial*DataFrame` holding both
  the locations and the variables (then `data` is not used). Coordinates
  must be projected (planar, in the units of the variogram range): `sf`
  and `sp` objects with a geographic CRS are refused, while data.frame
  coordinates and objects without a CRS are used as given.

- data:

  A data.frame, when `locations` is a formula.

- model:

  A `gstat` variogram model
  ([`gstat::vgm()`](https://r-spatial.github.io/gstat/reference/vgm.html))
  with fixed parameters. Supported: `Nug`, `Exp`, `Sph`, `Gau`, `Mat`,
  `Ste`, `Cir`, `Pen`, `Bes`, `Wav`, `Hol` and nested sums of them, with
  optional 2D geometric anisotropy.

- nfold:

  As in
  [`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html):
  missing or `nrow(data)` for leave-one-out; a single integer `k < n`
  for random k-fold assignment (drawn exactly as
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
  does, so the same seed gives the same folds); or a vector of length
  `n` of fold identifiers.

- folds:

  Optional vector of length `n` of fold identifiers, as an alternative
  to a vector `nfold`. Giving both `nfold` and `folds` is an error.

- beta:

  Optional trend coefficients; if given, simple kriging with this known
  trend is used. A vector of length p (the number of trend coefficients)
  is shared by all responses; with several responses, a p x T matrix
  gives one column of coefficients per response.

- buffer:

  Optional radius for buffered leave-one-out, in coordinate units (\\\ge
  0\\). Each observation is predicted from the observations farther than
  `buffer` from it; see "Buffered leave-one-out" below. Cannot be
  combined with `nfold` or `folds`.

- targets:

  Optional, with `buffer`: the observations to predict, as row numbers
  or a logical vector of length `n`. The hold-out sets are still formed
  from all observations. Useful to estimate buffered leave-one-out
  statistics from a sample of points when the radius is large. By
  default every observation is predicted.

- return_cov:

  If `TRUE`, also return the covariance matrix of the cross-validation
  residuals within each fold, \\Q\_{II}^{-1}\\ (see
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)),
  as attribute `cv_cov`: a list with one \\m \times m\\ matrix per fold,
  in the order of the sorted fold identifiers and named by them, with
  rows and columns in increasing row order of the fold's observations.
  Its diagonal is `var1.var`. The matrices do not depend on the
  response, so several responses share them. They take \\8 m^2\\ bytes
  per fold, checked against the `fastkcv.max_gb` budget left after the
  factorization. Not available with `buffer`.

- ...:

  Accepted for compatibility with
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html):
  `verbose` and `debug.level` are ignored. Local-neighborhood or block
  arguments (`nmax`, `nmin`, `maxdist`, `block`) are not supported and
  raise an error.

## Value

An object of the same kind as the input (a data.frame with the
coordinate columns appended, an `sf` object, or an `sp`
`SpatialPointsDataFrame`) with columns `var1.pred`, `var1.var`,
`observed`, `residual` (observed minus predicted), `zscore` (residual
divided by the kriging standard error) and `fold`, as in
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html).
With `buffer`, `fold` is the row number (each observation is its own
hold-out set) and a column `n_heldout` gives the number of observations
held out for it, itself included; with `targets`, only the target rows
are returned, in increasing row order. With a matrix response, the
results of the responses are stacked (all rows of the first response,
then the second, ...) and a factor column `response`, after `fold` (and
`n_heldout`), names the response of each row.

## Details

Ordinary kriging (`formula = z ~ 1`) and universal kriging (`z ~ x + y`,
external drift, ...) re-estimate the trend by generalized least squares
in each fold, as gstat does. Simple kriging is used when `beta` is
supplied.

## Several responses

The kriging weights depend only on the locations, the variogram model,
the trend and the folds, not on the observed values. A matrix response
with T columns is therefore cross-validated from one factorization: each
additional response costs a few matrix products (no further
factorization), and in buffered leave-one-out the hold-out sets and
their factorizations are shared too. Typical uses are many simulated
fields, several variables or time slices observed at the same locations,
or bootstrap replicates.
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
with `y` cross-validates new responses from an existing prepared object.

A response with one column (such as `scale(z) ~ 1`, or a one-column
matrix column) is a single response, as in
[`stats::model.response()`](https://rdrr.io/r/stats/model.extract.html),
unless the left-hand side is an explicit
[`cbind()`](https://rdrr.io/r/base/cbind.html).

Every response is predicted at every location, so a missing or
non-finite value in any column is an error. Response names come from the
column names, else from the arguments of
[`cbind()`](https://rdrr.io/r/base/cbind.html), else they are `"1"`,
`"2"`, .... Each response's rows are the output of the single-response
call, up to rounding in the last bits (with several columns the BLAS
uses matrix-matrix products).
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
summarizes each response separately. The output holds about \\10 n\\
numbers per response; several responses are checked against the
`fastkcv.max_gb` budget (see
[`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md))
left after the factorization, and the error message gives a batch size
that fits.

## Buffered leave-one-out

With `buffer = r`, observation \\i\\ is held out together with every
observation within Euclidean distance \\r\\ of it (distance \\\le r\\,
computed on the coordinates as given, without any variogram anisotropy),
and only \\i\\ is predicted and reported. The scores then describe
prediction at least \\r\\ away from the data rather than at the spacing
of the sample, which is what ordinary leave-one-out measures.
`buffer = 0` gives ordinary leave-one-out exactly.

Each point is a separate kriging problem with a hold-out set of size
\\m\\, solved from the same factorization: its block of the matrix \\Q\\
(see
[`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md))
is formed either per point (about \\m^2 n\\ operations and \\8 m n\\
bytes) or from a cache of the entries for all pairs of points within
\\2r\\ (12 bytes per pair, used only if it fits in the `fastkcv.max_gb`
budget), whichever needs fewer operations, and then Cholesky factorized
(\\m^3 / 3\\ operations). The hold-out sets take 4 bytes per member. If
the budget left after the factorization cannot hold the hold-out sets
with either way of forming the blocks, the run stops with an error.
Since \\m\\ grows with the area of the buffer, large radii are expensive
at large \\n\\; `targets` restricts the predictions to a sample of
points, at a proportional saving. These many small matrix operations do
not gain from a multithreaded BLAS; with OpenBLAS, one thread
(`OPENBLAS_NUM_THREADS=1`, set before starting R) can be faster.

An error names the first point that cannot be predicted: a buffer that
holds out every observation, or (universal kriging) one that removes all
observations that identify the trend, for example every observation of
one level of a factor.

## Performance

Almost all of the time goes into one dense Cholesky factorization and
triangular inverse, done by R's BLAS and LAPACK libraries, so an
optimized BLAS (OpenBLAS, Intel MKL, Apple's Accelerate) makes
`fastkcv()` many times faster than the reference BLAS. Timings, how to
switch the BLAS, thread settings, the cost of few large folds, and
comparisons with other packages are in
[`vignette("fastkcv")`](https://n-c-taylor.github.io/fastkcv/articles/fastkcv.md);
memory requirements are in
[`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md).
To cross-validate several fold schemes or radii from one factorization,
use
[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
and
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md).

## Ill-conditioned covariance matrices

The factorization also estimates the reciprocal condition number of the
covariance matrix (LAPACK routine `dpocon`, in the 1-norm), shown by
printing a
[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
object. Predictions and variances have a relative error of up to about
\\\epsilon / \mathrm{rcond}\\, with \\\epsilon \approx 2.2 \times
10^{-16}\\ the machine precision, and
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
degrades in the same way. Below `getOption("fastkcv.rcond_warn", 1e-13)`
a warning is given: against a quadruple-precision computation, the
largest error in `var1.pred` was at most \\1.2 \times 10^{-5}\\ of the
leave-one-out RMSE above that threshold and reached \\10^{-3}\\ just
below it. Such matrices typically come from a Gaussian (or another very
smooth) model without a nugget, or from nearly coincident locations; a
small nugget usually restores the accuracy. A fold or buffer of more
than one observation whose removal leaves the trend barely identifiable
loses accuracy even when the covariance matrix is well conditioned, so
it gets its own warning when the identifiability criterion of
[`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
("Trend checks") is below \\10^{-9}\\: the error in `var1.pred` stayed
below \\10^{-4}\\ of the leave-one-out RMSE above that value and reached
twice the RMSE near the cutoff \\10^{-12}\\.

## Cross-validation error of a fitted model

Every fold uses `model` as given: the variogram is treated as known and
is not refitted without the held-out observations. When it was fitted to
the same data (by
[`gstat::fit.variogram()`](https://r-spatial.github.io/gstat/reference/fit.variogram.html)
or
[`kcv_tune()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_tune.md)),
the held-out observations helped choose it, so the cross-validation
error is optimistic as an estimate of the error of fitting and kriging
at new locations.

## Examples

``` r
library(sp)
data(meuse, package = "sp")
v <- gstat::vgm(0.59, "Sph", 897, 0.05)
cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
head(cv)
#>   var1.pred  var1.var observed    residual      zscore fold      x      y
#> 1  6.769182 0.1800190 6.929517  0.16033461  0.37789233    1 181072 333611
#> 2  6.767296 0.1747339 7.039660  0.27236448  0.65157117    2 181025 333558
#> 3  6.296517 0.1818894 6.461468  0.16495146  0.38676967    3 181165 333537
#> 4  6.039217 0.2281430 5.549076 -0.49014098 -1.02616546    4 181298 333484
#> 5  5.581987 0.1743017 5.594711  0.01272471  0.03047874    5 181307 333330
#> 6  5.425952 0.2311933 5.638355  0.21240263  0.44174562    6 181390 333260
sqrt(mean(cv$residual^2))
#> [1] 0.3917495

# Buffered leave-one-out: neighbors within 300 m are held out too.
cv_buf <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v, buffer = 300)
summary(cv_buf$n_heldout)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   1.000   7.000  10.000   9.981  13.000  19.000 
kcv_metrics(cv_buf)
#>     n      rmse       mae       bias     mean_z     var_z coverage_50
#> 1 155 0.5313131 0.4242791 0.04478428 0.06573575 0.7752399    0.516129
#>   coverage_80 coverage_90 coverage_95 interval_score_50 interval_score_80
#> 1   0.8903226   0.9290323   0.9612903          1.347693          1.877707
#>   interval_score_90 interval_score_95      msdr      crps log_score      cor2
#> 1          2.273704          2.541271 0.7745595 0.3002109 0.7937432 0.4635022

# The same statistics from a sample of 50 points.
set.seed(1)
kcv_metrics(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v, buffer = 300,
  targets = sample(nrow(meuse), 50)))
#>    n     rmse       mae         bias      mean_z     var_z coverage_50
#> 1 50 0.482048 0.3723308 -0.005066683 -0.01554473 0.6595127        0.58
#>   coverage_80 coverage_90 coverage_95 interval_score_50 interval_score_80
#> 1        0.92        0.96        0.98          1.263913          1.729271
#>   interval_score_90 interval_score_95      msdr      crps log_score     cor2
#> 1          2.122026           2.45059 0.6465641 0.2751647 0.7260642 0.517197

# Several responses with the same model, trend and folds.
cv3 <- fastkcv(cbind(log(zinc), log(copper), log(lead)) ~ 1, ~ x + y, meuse,
  model = v, nfold = 5)
kcv_metrics(cv3)
#>      response   n      rmse       mae        bias      mean_z     var_z
#> 1   log(zinc) 155 0.4116874 0.3111180 0.004152948 0.008842182 0.8627269
#> 2 log(copper) 155 0.3143176 0.2505060 0.002310917 0.004644471 0.5196108
#> 3   log(lead) 155 0.4108739 0.3031579 0.005709850 0.011264441 0.8696293
#>   coverage_50 coverage_80 coverage_90 coverage_95 interval_score_50
#> 1   0.5741935   0.8193548   0.9290323   0.9677419          1.038109
#> 2   0.6258065   0.9354839   0.9677419   1.0000000          0.828290
#> 3   0.6258065   0.8451613   0.9032258   0.9612903          1.015960
#>   interval_score_80 interval_score_90 interval_score_95      msdr      crps
#> 1          1.480111          1.760363          2.047478 0.8572391 0.2276986
#> 2          1.224507          1.494154          1.731206 0.5162800 0.1838051
#> 3          1.511088          1.840008          2.145761 0.8641457 0.2245204
#>   log_score      cor2
#> 1 0.5223188 0.6745078
#> 2 0.3518392 0.6183347
#> 3 0.5257720 0.6175582
```
