# Cross-validation from your own covariance matrix

Cross-validates kriging from a covariance matrix that you supply instead
of a gstat variogram model: a kernel from another package, a covariance
estimated some other way, or one built by hand. Give the covariance
matrix `C` of the observations, the trend matrix `F` (the covariates of
the mean, a column of ones for ordinary kriging) and the response; the
result is the table of
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
without coordinates. `kcv_cov_prepare()` factorizes `C` once, for
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
to cross-validate several fold designs or responses from it.

## Usage

``` r
kcv_cov(C, F, y, nfold, folds = NULL, beta = NULL, return_cov = FALSE)

kcv_cov_prepare(C, F, beta = NULL)
```

## Arguments

- C:

  n x n covariance matrix of the observations (symmetric positive
  definite; an asymmetric matrix or a non-finite entry is an error).

- F:

  n x p trend matrix (a column of ones for ordinary kriging).

- y:

  Response: a numeric vector of length n or an n x T matrix (T
  responses, output with a `response` column as in
  [`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)).
  Each column is cross-validated with the same kriging weights.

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

  Optional trend coefficients for simple kriging: a length-p vector
  shared by every column of `y`, or a p x T matrix with one column per
  column of `y`.

- return_cov:

  If `TRUE`, also return the covariance matrix of the cross-validation
  residuals within each fold, \\Q\_{II}^{-1}\\ (see `kcv_cov()`), as
  attribute `cv_cov`: a list with one \\m \times m\\ matrix per fold, in
  the order of the sorted fold identifiers and named by them, with rows
  and columns in increasing row order of the fold's observations. Its
  diagonal is `var1.var`. The matrices do not depend on the response, so
  several responses share them. They take \\8 m^2\\ bytes per fold,
  checked against the `fastkcv.max_gb` budget left after the
  factorization. Not available with `buffer`.

## Value

`kcv_cov()`: the output of
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
without coordinate columns, a data.frame with `var1.pred`, `var1.var`,
`observed`, `residual`, `zscore` and `fold` (and `response` for several
responses), ready for
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md).
`kcv_cov_prepare()`: a `kcv_prepared` object holding the factorization,
to be passed to
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
with `y` any number of times with different responses or folds (buffered
leave-one-out needs coordinates and is not available).

## Details

This is also the engine behind
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
and
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md),
implemented in C++; the rest of this page describes how it works and the
memory it needs. It computes the predictions and variances of every fold
from a single factorization of `C`:

- ordinary/universal kriging (`beta = NULL`, trend re-estimated by GLS
  in each fold): \\Q = C^{-1} - C^{-1}F(F'C^{-1}F)^{-1}F'C^{-1}\\;

- simple kriging (known `beta`): \\Q = C^{-1}\\, applied to \\y -
  F\beta\\.

For a fold \\I\\, the residual is \\e_I = Q\_{II}^{-1}(Qy)\_I\\, the
prediction \\y_I - e_I\\, and the prediction-error variance
\\\mathrm{diag}(Q\_{II}^{-1})\\.

Only the diagonal blocks \\Q\_{II}\\ are formed, never the full \\n
\times n\\ matrix \\Q\\. Leave-one-out (every fold of size one) uses
\\e_i = (Qy)\_i / Q\_{ii}\\ and \\1 / Q\_{ii}\\ directly.

## Memory

Factorizing `C` needs one \\n \times n\\ workspace in addition to `C`,
so the peak memory of `kcv_cov()` is about \\16 n^2\\ bytes. (The
model-based
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)
builds the covariance directly in the workspace and needs half of that.)
Because operating systems often over-commit memory, an allocation that
is too large may not fail cleanly, so the estimate is checked up front
against a budget of `getOption("fastkcv.max_gb", 6.4)` GB, which allows
\\n\\ up to about 20,000 here and 28,000 in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md).
Raise it with `options(fastkcv.max_gb = )` on machines with enough
memory. A prepared object keeps its \\n \times n\\ factor (\\8 n^2\\
bytes) for as long as it exists.

Leave-one-out needs little beyond the factor. Other fold schemes form
the block \\Q\_{II}\\ of one fold at a time: a fold of \\m\\
observations whose smallest row number is \\c\\ needs about \\8
\max((n - c) m + m^2, 4 m^2)\\ bytes. For the most demanding fold this
must fit in the budget left after the factor and `C` (only the factor in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md)),
checked before the first block is formed. The same holds for
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
with an object from `kcv_cov_prepare()`, since `C` is usually still in
memory. Two random folds need about \\8 n^2\\ bytes, as much as the
factor, so 2-fold cross-validation reaches \\n\\ of about 16,000 here
and 20,000 in
[`fastkcv()`](https://n-c-taylor.github.io/fastkcv/reference/fastkcv.md);
with more, smaller folds the matrices dominate.

## Trend checks

Ordinary and universal kriging need a trend matrix `F` of full column
rank, checked once before the factorization with a pivoted QR
decomposition at R's default tolerance (`qr(F)$rank`, tolerance 1e-7).
Each fold must also leave the trend identifiable: with \\U\\ an
orthonormal basis of the columns of `F`, a fold \\I\\ is accepted when
the smallest eigenvalue of \\U\_{-I}' U\_{-I}\\ (the rows outside the
fold) is at least \\10^{-12}\\, that is, its smallest singular value is
at least \\10^{-6}\\. This per-fold criterion is the same for every fold
scheme and for buffered leave-one-out.

## See also

[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
and
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
for the model-based equivalent.

## Examples

``` r
set.seed(1)
xy <- matrix(runif(100), ncol = 2)
C <- exp(-as.matrix(dist(xy)) / 0.3)
y <- rnorm(50)
res <- kcv_cov(C, matrix(1, 50, 1), y)
head(res)
#>     var1.pred   var1.var   observed    residual     zscore fold
#> 1 -1.25265287 0.01404597  0.3981059  1.65075875 13.9286073    1
#> 2  0.29321589 0.18316784 -0.6120264 -0.90524229 -2.1151454    2
#> 3  0.43726382 0.27340529  0.3411197 -0.09614412 -0.1838736    3
#> 4  0.01225811 0.26821915 -1.1293631 -1.14162120 -2.2043326    4
#> 5 -0.04605711 0.42042613  1.4330237  1.47908081  2.2811143    5
#> 6 -0.27491546 0.55932957  1.9803999  2.25531536  3.0155976    6
kcv_metrics(res)
#>    n     rmse      mae       bias     mean_z    var_z coverage_50 coverage_80
#> 1 50 1.242716 1.016555 0.02691889 0.02699395 14.72692        0.18        0.36
#>   coverage_90 coverage_95 interval_score_50 interval_score_80 interval_score_90
#> 1         0.4         0.5          3.576259          6.527818           10.1375
#>   interval_score_95     msdr      crps log_score       cor2
#> 1          15.88688 14.43311 0.8230107  7.366217 0.04220118

# Factorize once, then cross-validate several fold schemes.
p <- kcv_cov_prepare(C, matrix(1, 50, 1))
loo <- kcv_run(p, y = y)
k5 <- kcv_run(p, folds = rep(1:5, 10), y = y)
```
