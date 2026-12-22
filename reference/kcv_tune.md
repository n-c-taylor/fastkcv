# Tune a variogram model by cross-validation

Chooses the range, the nugget and the smoothness (`kappa`) of a
variogram model by how well the model predicts held-out observations,
instead of by how closely it follows the empirical variogram (as
[`gstat::fit.variogram()`](https://r-spatial.github.io/gstat/reference/fit.variogram.html)
does). The criterion is the mean squared cross-validation error of
leave-one-out, k-fold or buffered leave-one-out, as in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md).
The sill is then calibrated so that the kriging variances match the
cross-validation errors on average.

## Usage

``` r
kcv_tune(
  formula,
  locations,
  data,
  model,
  tune = c("range", "nugget"),
  nfold,
  folds = NULL,
  buffer = NULL,
  lower = NULL,
  upper = NULL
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

  The start model, a `gstat` variogram model
  ([`gstat::vgm()`](https://r-spatial.github.io/gstat/reference/vgm.html)).
  With `"nugget"` in `tune`, it needs a non-nugget component with a
  positive partial sill and at most one `Nug` component; with `"kappa"`,
  exactly one `Mat` or `Ste` component.

- tune:

  The parameters to tune: one or more of `"range"`, `"nugget"` and
  `"kappa"`.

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

- buffer:

  Optional radius for buffered leave-one-out, in coordinate units (\\\ge
  0\\). Each observation is predicted from the observations farther than
  `buffer` from it; see "Buffered leave-one-out" below. Cannot be
  combined with `nfold` or `folds`.

- lower, upper:

  Named vectors of bounds for some of the parameters in `tune`, finite
  and greater than 0, with `lower < upper`. Defaults: `range` 0.1 to 10
  (the factor), `nugget` 1e-4 to 10 (the ratio), `kappa` 0.1 to 5. When
  tuning the nugget, the search also tries zero separately unless you
  supply a lower bound for `nugget`. A fixed nugget stays at its
  original ratio.

## Value

A list with

- `model`: the tuned model, with its sill calibrated, ready for
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
  or
  [`gstat::krige()`](https://r-spatial.github.io/gstat/reference/krige.html);

- `value`: its mean squared cross-validation error;

- `trace`: a data.frame with one row per evaluation, the start model
  first: the parameters in `tune` (the range factor, the nugget ratio,
  `kappa`), `mse`, `sill_scale` (the `msdr`) and `rcond` (as in
  [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  without `"nugget"`, as in
  [`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md)
  with it).

## Details

Positive parameters in `tune` are searched on the log scale within
`lower` and `upper`: `"range"` is one factor that multiplies every
non-nugget range of `model` (ratios of nested ranges and the anisotropy
are kept), `"kappa"` is the `kappa` of the single `Mat` or `Ste`
component, and `"nugget"` is the nugget as a ratio to the structured
sill, as in
[`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md).
With `"nugget"`, each value of the other parameters takes one
eigendecomposition, along which the nugget is optimized; without it,
each value takes one factorization as in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md).
One parameter (the nugget along the path, or the only other one) is
searched at five points spread over its bounds and at its start value,
then by [`stats::optimize()`](https://rdrr.io/r/stats/optimize.html)
around the best of them; two other parameters are searched by
[`stats::optim()`](https://rdrr.io/r/stats/optim.html) (`"L-BFGS-B"`)
from their start values clipped to the bounds. If this fails, the search
tries the lower bounds for both parameters.

The first trace row records the start model, even outside the bounds. If
it can be scored and meets the bounds, the returned error is at most its
error. A numerically singular model gets an `NA` score, so the search
can continue even if the start model fails. If no model tried within the
bounds can be scored, the search stops with an error.

The mean squared error does not depend on the sill, so every partial
sill of the best model is finally multiplied by its `msdr` (see
[`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)),
which makes the mean squared z-score of the returned model 1. The search
may find a local minimum only; the trace shows every evaluation. Range
and nugget often trade off: the error can be nearly flat along a ridge
of longer ranges with smaller nuggets, so models with quite different
ranges may predict about equally well, and the range is better
determined when the nugget is fixed.

A search takes 15 to 30 evaluations for one parameter and more for two.
Without `"nugget"`, an evaluation costs one
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md);
with it, one eigendecomposition, about ten times as much. At n = 2,000
with an optimized BLAS, tuning the range takes seconds and the range
with the nugget under a minute, for leave-one-out and 5-fold alike; the
reference BLAS is five to ten times slower. With `"nugget"`, memory is
that of
[`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md).

The cross-validation error of the tuned model is optimistic as an
estimate of its prediction error, more so than that of a fixed model
(see "Cross-validation error of a fitted model" in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)):
the parameters were chosen to make it small on the same folds. An
unbiased estimate needs nested cross-validation, with the tuning
repeated within each outer fold.

## See also

[`kcv_nugget()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_nugget.md)
to score a model for many nugget values.

## Examples

``` r
data(meuse, package = "sp")
v <- gstat::vgm(0.59, "Sph", 897, 0.05)
fit <- kcv_tune(log(zinc) ~ 1, ~ x + y, meuse, model = v)
fit$model
#>   model      psill range
#> 1   Sph 5.28230710  8970
#> 2   Nug 0.03071224     0
fit$value
#> [1] 0.1469496

# Range and smoothness of a Matern model by 5-fold cross-validation.
set.seed(1)
fit5 <- kcv_tune(log(zinc) ~ 1, ~ x + y, meuse,
  model = gstat::vgm(0.6, "Mat", 300, 0.05, kappa = 1),
  tune = c("range", "kappa"), nfold = 5)
fit5$model
#>   model     psill  range kappa
#> 1   Nug 0.1100764   0.00     0
#> 2   Mat 1.3209164 159.72     5
```
