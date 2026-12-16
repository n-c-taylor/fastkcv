# Average metrics over repeated random folds

Random folds give metrics that change from one draw to the next, so a
difference between two models or designs on one draw may be chance.
`kcv_repeat()` draws the folds `R` times, cross-validates each draw with
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
from the same prepared factorization, and summarizes each draw with
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md).
The mean of a metric over the draws is a more stable estimate than a
single draw, and its standard deviation shows how much one draw can
vary.

## Usage

``` r
kcv_repeat(prepared, folds, R = 20, ...)
```

## Arguments

- prepared:

  A `kcv_prepared` object from
  [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md).

- folds:

  A function with no arguments that returns a fold vector of length n,
  such as `function() fold_random(~ x + y, data, k = 10)` or another
  fold builder
  ([`fold_random()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md),
  [`fold_kmeans()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)).

- R:

  The number of draws, a single positive integer.

- ...:

  Further arguments to
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md),
  such as `y` or `beta`, but not `return_cov = TRUE`.

## Value

A list with

- `draws`: a data.frame with column `draw` (1 to `R`) followed by the
  columns of
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md),
  one row per draw (per draw and response for several responses);

- `summary`: a data.frame with columns `metric`, `mean` and `sd` (the
  standard deviation over the draws, `NA` for `R = 1`), one row per
  column of
  [`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
  except `n`, preceded by `response` for several responses.

## Details

Draw `r` calls
[`folds()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md) and
then `kcv_run(prepared, folds = , ...)`, so under the same seed the
result equals that loop written by hand.

## See also

[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
for the metrics.

## Examples

``` r
data(meuse, package = "sp")
v <- gstat::vgm(0.59, "Sph", 897, 0.05)
p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = v)
set.seed(1)
rep10 <- kcv_repeat(p, function() fold_random(~ x + y, meuse, k = 10))
rep10$summary
#>               metric        mean          sd
#> 1               rmse 0.403757915 0.009340955
#> 2                mae 0.301638202 0.005855387
#> 3               bias 0.003479665 0.009468752
#> 4             mean_z 0.005383349 0.016843345
#> 5              var_z 0.841595846 0.028264417
#> 6        coverage_50 0.597741935 0.014693316
#> 7        coverage_80 0.836129032 0.011349590
#> 8        coverage_90 0.921935484 0.010856320
#> 9        coverage_95 0.962580645 0.009266901
#> 10 interval_score_50 1.013495888 0.020411145
#> 11 interval_score_80 1.459700869 0.027080811
#> 12 interval_score_90 1.756259371 0.036083244
#> 13 interval_score_95 2.051450547 0.033932333
#> 14              msdr 0.836464689 0.028232613
#> 15              crps 0.221860535 0.004025226
#> 16         log_score 0.498921382 0.014943674
#> 17              cor2 0.686165444 0.014671953
```
