# Compare nugget values by cross-validation

Cross-validates a variogram model for each of several values of its
nugget (the part of the variance that is uncorrelated between locations:
measurement error and variation at scales below the sampling distance)
and returns the
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
of each value, so that the nugget can be chosen by how well the model
predicts rather than by fitting the empirical variogram. Leave-one-out,
k-fold and buffered leave-one-out are available, as in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md).
All values come from one eigendecomposition instead of one factorization
each, which pays off from about ten values on; for a few values, a loop
over
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
is about as fast.

## Usage

``` r
kcv_nugget(
  formula,
  locations,
  data,
  model,
  nugget,
  nfold,
  folds = NULL,
  beta = NULL,
  buffer = NULL,
  targets = NULL
)
```

## Arguments

- formula:

  As in
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md),
  with a single response.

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
  with at least one non-nugget component of positive partial sill and at
  most one `Nug` component, whose partial sill is replaced by the path.

- nugget:

  The nugget values, as ratios to the structured sill: a numeric vector
  of finite values.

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

## Value

A data.frame with one row per value of `nugget`: column `nugget`, the
columns of
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md),
`sill_scale` and `rcond`. `sill_scale` is the `msdr`: multiplying every
partial sill by it
([`scale_vgm()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md))
makes the `msdr` 1 without changing the residuals. With `targets`, the
metrics are over the targets. Attribute `"best"` is the value of
`nugget` with the lowest `rmse`.

## Details

The nugget values are ratios \\\eta\\ to the structured sill
\\\sigma^2\\, the sum of the partial sills of the non-nugget components
of `model`. Value \\\eta\\ stands for `model` with a `Nug` component of
partial sill \\\eta \sigma^2\\, replacing the nugget of `model` or added
to it; the other components (ranges, anisotropy, nesting) are kept. Its
row equals
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
of
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
with that model and the same `nfold`, `folds`, `buffer` and `targets`.

With \\S\\ the covariance matrix of the non-nugget components, the
covariance matrix of value \\\eta\\ is \\C = S + \eta \sigma^2 I\\. One
eigendecomposition \\S = V \Lambda V'\\ (LAPACK `dsyevd`) gives \\C^{-1}
= V (\Lambda + \eta \sigma^2 I)^{-1} V'\\ for every value, and with it
the leave-one-out residuals and variances in \\O(n^2 p)\\ operations per
value (\\p\\ trend coefficients). A fold or buffered hold-out set of
\\m\\ observations adds \\O(m^2 n)\\ operations per value, so for k-fold
and buffered leave-one-out the path saves the factorization of each
value but not the work on the hold-out sets. The eigendecomposition
costs several times the factorization of
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md).
It needs three \\n \times n\\ matrices (\\24 n^2\\ bytes), checked
against the `fastkcv.max_gb` budget (see
[`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md));
the budget left after one of them must also hold the hold-out set with
the most observations, about \\8 \max(n m + m^2, 4 m^2)\\ bytes, and
with `buffer` the hold-out sets (4 bytes per member).

Column `rcond` is the exact reciprocal condition number of \\C\\ in the
2-norm, \\(\lambda\_{min} + \eta \sigma^2) / (\lambda\_{max} + \eta
\sigma^2)\\; below `getOption("fastkcv.rcond_warn", 1e-13)` a warning is
given, as in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md).
A value for which \\C\\ is not positive definite (a negative value, or a
very smooth model without a nugget) gets `rcond` 0 and `NA` metrics, as
does a value whose kriging system is numerically singular, so that one
bad value does not stop the path.

## See also

[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
for the columns;
[`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)
for the sill.

## Examples

``` r
data(meuse, package = "sp")
v <- gstat::vgm(0.59, "Sph", 897)
path <- kcv_nugget(log(zinc) ~ 1, ~ x + y, meuse, model = v,
  nugget = c(0, 0.05, 0.1, 0.2, 0.5, 1))
path[c("nugget", "rmse", "msdr", "rcond")]
#>   nugget      rmse      msdr       rcond
#> 1   0.00 0.3893572 1.3325466 0.003225647
#> 2   0.05 0.3901655 0.9620262 0.006369817
#> 3   0.10 0.3925434 0.7760098 0.009494214
#> 4   0.20 0.3982073 0.5785251 0.015684429
#> 5   0.50 0.4142469 0.3536889 0.033799387
#> 6   1.00 0.4356697 0.2318307 0.062553387
attr(path, "best")
#> [1] 0

# Buffered leave-one-out: neighbors within 300 m are held out too.
kcv_nugget(log(zinc) ~ 1, ~ x + y, meuse, model = v,
  nugget = c(0.05, 0.2, 0.5), buffer = 300)[c("nugget", "rmse")]
#>   nugget      rmse
#> 1   0.05 0.5305353
#> 2   0.20 0.5357961
#> 3   0.50 0.5504437
```
