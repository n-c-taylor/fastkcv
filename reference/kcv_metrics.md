# Summary statistics of a cross-validation

Summarizes the output of
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md),
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
or
[`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md)
(or of
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html),
which has the same columns), overall or per fold, to compare variogram
models or fold designs on the same data. The columns say how close the
predictions are (`rmse`, `mae`, `bias`, `cor2`), whether the kriging
variances match the errors (z-scores, `msdr`, interval coverage), and
how good the predictive distribution is as a whole (`crps`, `log_score`,
interval scores: proper scores, whose expected value is best for the
true distribution; lower is better).

## Usage

``` r
kcv_metrics(
  x,
  by_fold = FALSE,
  level = c(0.5, 0.8, 0.9, 0.95),
  by_response = TRUE
)
```

## Arguments

- x:

  Output of
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md),
  [`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
  or
  [`kcv_cov()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_cov.md):
  a data.frame, an `sf` object or an `sp` `SpatialPointsDataFrame`, with
  columns `observed`, `residual` and `var1.var` (and `fold` when
  `by_fold = TRUE`).

- by_fold:

  If `TRUE`, one row per fold (in `sort(unique(fold))` order) instead of
  one overall row.

- level:

  Nominal coverage levels of the prediction intervals, in (0, 1).

- by_response:

  If `TRUE` (the default) and `x` has a `response` column (the output of
  a cross-validation of several responses), one row per response (in the
  order of its levels), or per response and fold with `by_fold = TRUE`.
  `FALSE` pools the responses. Ignored without a `response` column.

## Value

A data.frame with columns `n`, `rmse`, `mae`, `bias`, `mean_z`, `var_z`,
one `coverage_*` and then one `interval_score_*` column per level,
`msdr`, `crps`, `log_score` and `cor2`, preceded by `fold` when
`by_fold = TRUE`, and by `response` for several responses. With
`by_fold = TRUE` and the attribute `cv_cov`, followed by `chi2` and
`chi2_p`.

## Details

With residuals \\e_i\\ (observed minus predicted), kriging variances
\\\sigma_i^2\\ and z-scores \\z_i = e_i / \sigma_i\\:

- `rmse`: \\\sqrt{\mathrm{mean}(e_i^2)}\\;

- `mae`: \\\mathrm{mean}(\|e_i\|)\\;

- `bias`: \\\mathrm{mean}(e_i)\\ (positive when the predictions are too
  low on average);

- `mean_z`, `var_z`: mean and variance of the z-scores, ideally close to
  0 and 1. `var_z` uses the \\n - 1\\ denominator of
  [`stats::var()`](https://rdrr.io/r/stats/cor.html), so it is `NA` for
  a fold with a single observation;

- `coverage_<100 L>` for each `level` \\L\\: the proportion of
  observations inside the Gaussian prediction interval \\\hat y_i \pm q
  \sigma_i\\, \\q\\ = `qnorm((1 + L) / 2)`, i.e. with \\\|z_i\| \le q\\.
  Well-calibrated variances give coverage close to \\L\\. The default
  levels 50, 80, 90 and 95% probe both the center and the tails of the
  predictive distribution;

- `interval_score_<100 L>` for each `level` \\L\\: the mean interval
  score of the same intervals (Gneiting and Raftery 2007), their width
  plus \\2 / (1 - L)\\ times the distance from the observation to the
  interval when it falls outside, \\\mathrm{mean}(2 q \sigma_i +
  \frac{2}{1 - L} \max(\|e_i\| - q \sigma_i, 0))\\. It is in the units
  of the response; lower is better. Unlike coverage, it rewards narrow
  intervals;

- `msdr`: the mean squared deviation ratio \\\mathrm{mean}(z_i^2)\\,
  ideally close to 1. Unlike `var_z`, it does not center the z-scores
  and divides by \\n\\. Rescaling the sill by `msdr`
  ([`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md),
  [`scale_vgm()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md))
  makes it exactly 1;

- `crps`: the mean continuous ranked probability score of the Gaussian
  predictive distributions, \\\mathrm{mean}(\sigma_i \[z_i (2
  \Phi(z_i) - 1) + 2 \phi(z_i) - 1 / \sqrt{\pi}\])\\, with \\\Phi\\ and
  \\\phi\\ the standard normal distribution and density. It is in the
  units of the response; lower is better;

- `log_score`: the mean negative log density of the residuals,
  \\\mathrm{mean}(\log(2 \pi \sigma_i^2) / 2 + z_i^2 / 2)\\; lower is
  better. It penalizes variances that are too small more than `crps`
  does;

- `cor2`: the squared correlation of the observed and predicted values,
  `NA` when either is constant or for a fold with a single observation.

The z-scores are recomputed from the `residual` and `var1.var` columns,
the predicted values as `observed - residual`.

With `by_fold = TRUE` and the attribute `cv_cov` of `return_cov = TRUE`
([`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md),
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)),
two more columns test each fold as a whole:

- `chi2`: \\e_I' V_I^{-1} e_I\\, with \\e_I\\ the residuals of fold
  \\I\\ and \\V_I\\ their covariance matrix from `cv_cov`. Under the
  model it follows a chi-square distribution with \\m = \|I\|\\ degrees
  of freedom, so `chi2 / n` is ideally close to 1. Unlike `msdr`, it
  accounts for the correlation of the residuals within the fold;

- `chi2_p`: the upper-tail p-value
  `pchisq(chi2, n, lower.tail = FALSE)`.

The matrices are matched to the rows by position, so rows reordered or
subset after the cross-validation give an error.

The folds are not independent of each other (each fold's residuals
depend on the observations of the other folds), so the p-values of
different folds are not independent tests: a combined test over the
folds (such as summing `chi2`) does not follow a chi-square
distribution. With several responses the columns are given per response,
and not when `by_response = FALSE` pools them.

## References

Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules,
prediction, and estimation. *Journal of the American Statistical
Association*, 102(477), 359–378.
[doi:10.1198/016214506000001437](https://doi.org/10.1198/016214506000001437)

## See also

[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md),
[`fold_blocks()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
and the other fold builders;
[`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)
to calibrate the sill with `msdr`.

## Examples

``` r
data(meuse, package = "sp")
v <- gstat::vgm(0.59, "Sph", 897, 0.05)
cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
kcv_metrics(cv)
#>     n      rmse       mae          bias       mean_z     var_z coverage_50
#> 1 155 0.3917495 0.2921011 -1.256051e-05 0.0001815253 0.8281059   0.6064516
#>   coverage_80 coverage_90 coverage_95 interval_score_50 interval_score_80
#> 1   0.8258065   0.9225806   0.9677419         0.9893401          1.427486
#>   interval_score_90 interval_score_95      msdr      crps log_score      cor2
#> 1           1.71744          2.022796 0.8227633 0.2157751 0.4764394 0.7045684

cv5 <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v,
  folds = fold_blocks(~ x + y, meuse, blocks = 2))
kcv_metrics(cv5, by_fold = TRUE)
#>   fold  n      rmse       mae          bias     mean_z     var_z coverage_50
#> 1    1 66 0.6304688 0.5340387 -0.1237597885 -0.1662439 0.6162833   0.5606061
#> 2    2 12 0.6730908 0.5421966 -0.0009212365 -0.0179022 1.0958447   0.4166667
#> 3    3 12 0.6107563 0.5330891  0.1781119209  0.2709644 0.9429501   0.2500000
#> 4    4 65 0.6439722 0.5533069 -0.2784011327 -0.3697079 0.5745268   0.4769231
#>   coverage_80 coverage_90 coverage_95 interval_score_50 interval_score_80
#> 1   0.9090909   0.9848485   1.0000000          1.620355          2.126492
#> 2   0.8333333   0.9166667   0.9166667          1.656770          2.217972
#> 3   0.8333333   1.0000000   1.0000000          1.603428          1.781467
#> 4   0.8923077   0.9692308   1.0000000          1.669593          2.184496
#>   interval_score_90 interval_score_95      msdr      crps log_score      cor2
#> 1          2.610589          3.079092 0.6345827 0.3643126 0.9876559 0.1415197
#> 2          2.755813          3.051952 1.0048448 0.3699907 0.9474972 0.3741645
#> 3          2.068142          2.464343 0.9377927 0.3560219 0.9178613 0.6589044
#> 4          2.569209          3.050988 0.7023719 0.3746655 1.0110842 0.3008827
```
