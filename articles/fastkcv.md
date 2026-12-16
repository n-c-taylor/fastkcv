# Fast exact cross-validation for global kriging

fastkcv computes leave-one-out and k-fold cross-validation for global
kriging (every observation in the kriging neighborhood) exactly, without
refitting the kriging system once per fold. It factorizes the covariance
matrix of the observations once. Every fold’s predictions and variances
then follow from small blocks of one matrix. For leave-one-out at n =
1,000 this is about 1,000 times faster than
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
(timings below).

The interface follows
[`gstat::krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html):
the same `formula`, `locations`, `data`, `model`, `nfold` and `beta`
arguments, and the same output columns. Ordinary, universal and simple
kriging are supported, with the nugget, nested models and 2D geometric
anisotropy of gstat variogram models.

``` r

library(fastkcv)
library(gstat)
data(meuse, package = "sp")
v <- vgm(0.59, "Sph", 897, 0.05)
```

## A drop-in companion to `krige.cv()`

``` r

cv_gstat <- krige.cv(log(zinc) ~ 1, ~ x + y, meuse, model = v,
  verbose = FALSE)
cv_fast <- kcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
head(cv_fast)
#>   var1.pred  var1.var observed    residual      zscore fold      x      y
#> 1  6.769182 0.1800190 6.929517  0.16033461  0.37789233    1 181072 333611
#> 2  6.767296 0.1747339 7.039660  0.27236448  0.65157117    2 181025 333558
#> 3  6.296517 0.1818894 6.461468  0.16495146  0.38676967    3 181165 333537
#> 4  6.039217 0.2281430 5.549076 -0.49014098 -1.02616546    4 181298 333484
#> 5  5.581987 0.1743017 5.594711  0.01272471  0.03047874    5 181307 333330
#> 6  5.425952 0.2311933 5.638355  0.21240263  0.44174562    6 181390 333260
all.equal(cv_gstat, cv_fast, tolerance = 1e-10)
#> [1] TRUE
max(abs(cv_fast$var1.pred - cv_gstat$var1.pred))
#> [1] 6.217249e-15
```

The output has the same kind as the input: a data.frame here, an `sf`
object for `sf` input and a `SpatialPointsDataFrame` for `sp` input.
`var1.var` is the variance of the error in predicting the held-out
observation, nugget included, as in gstat. Universal kriging
re-estimates the trend in every fold (generalized least squares), and
`beta` gives simple kriging with a known trend:

``` r

f10 <- fold_random(~ x + y, meuse, k = 10)
uk_gstat <- krige.cv(log(zinc) ~ sqrt(dist), ~ x + y, meuse, model = v,
  nfold = f10, verbose = FALSE)
uk_fast <- kcv(log(zinc) ~ sqrt(dist), ~ x + y, meuse, model = v,
  folds = f10)
max(abs(uk_fast$var1.var - uk_gstat$var1.var))
#> [1] 6.106227e-16
sk_fast <- kcv(log(zinc) ~ 1, ~ x + y, meuse, model = v, beta = 5.9)
```

A scalar `nfold = k` draws folds with the same call that
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
uses, so the same seed gives the same folds in both packages.
[`fold_random()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md)
returns that fold vector.

Local neighborhoods (`nmax`, `nmin`, `maxdist`), block kriging and
unbounded variogram models (such as `Lin` or `Pow`) are not supported
and raise an error. So do geographic coordinates and duplicate
locations.

The agreement with
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
holds while the covariance matrix is reasonably conditioned. A very
smooth model without a nugget (a Gaussian model with a long range, say)
can make it nearly singular, and then both packages lose accuracy. The
factorization estimates the reciprocal condition number of the matrix
(shown when a
[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
object is printed, below) and
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) warns
when it is below 1e-13 (`options(fastkcv.rcond_warn = )`);
[`?kcv`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) gives
the accuracy measured on either side of that threshold. A small nugget
restores the accuracy.

## Factorize once, cross-validate many times

The expensive part does not depend on the folds.
[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
does it once and returns a prepared object (an n x n matrix, 8 n^2
bytes, that can be saved with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html));
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
then cross-validates any fold scheme from it. `kcv(...)` is the same as
`kcv_run(kcv_prepare(...), ...)`.

``` r

p <- kcv_prepare(log(zinc) ~ sqrt(dist), ~ x + y, meuse, model = v)
p
#> <kcv_prepared> universal kriging, n = 155, p = 2, 187.7 Kb
#> Estimated reciprocal condition number of C: 0.0051
```

## Fold designs

With spatially correlated data, random folds put close neighbors of
every held-out point in the training data, so the scores mostly measure
interpolation over short distances. Spatial folds hold out whole
regions. fastkcv has three fold builders, all returning a plain integer
vector that also works as `nfold` in
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html):

- [`fold_random()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md):
  random folds, drawn as in
  [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html);
- [`fold_blocks()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md):
  a regular grid of blocks over the bounding box, given by the number of
  cells (`blocks`) or their size (`size`), optionally grouped at random
  into `k` folds;
- [`fold_kmeans()`](https://n-c-taylor.github.io/fastkcv/reference/folds.md):
  k-means clusters of the coordinates.

``` r

set.seed(1)
designs <- list(
  random = fold_random(~ x + y, meuse, k = 10),
  blocks = fold_blocks(~ x + y, meuse, blocks = c(3, 4)),
  kmeans = fold_kmeans(~ x + y, meuse, k = 10)
)
sapply(designs, function(f) length(unique(f)))
#> random blocks kmeans 
#>     10      9     10
do.call(rbind, lapply(designs, function(f) kcv_metrics(kcv_run(p, folds = f))))
#>          n      rmse       mae        bias      mean_z     var_z coverage_50
#> random 155 0.3876193 0.2778234  0.00308530  0.01101003 0.7747657   0.6387097
#> blocks 155 0.4379364 0.3358214  0.07177517  0.10877872 0.5089311   0.7225806
#> kmeans 155 0.4079954 0.3015766 -0.01852773 -0.02206494 0.4328302   0.7741935
#>        coverage_80 coverage_90 coverage_95 interval_score_50 interval_score_80
#> random   0.8516129   0.9354839   0.9612903         0.9679009          1.431791
#> blocks   0.8967742   0.9806452   0.9870968         1.2020758          1.839537
#> kmeans   0.9354839   0.9806452   0.9870968         1.1170866          1.803793
#>        interval_score_90 interval_score_95      msdr      crps log_score
#> random          1.755410           2.06645 0.7698884 0.2111618 0.4684135
#> blocks          2.256799           2.68003 0.5174804 0.2592772 0.7229114
#> kmeans          2.253386           2.70751 0.4305246 0.2407084 0.6744803
#>             cor2
#> random 0.7115729
#> blocks 0.6397539
#> kmeans 0.6841538
```

[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
reports the RMSE, the mean absolute error, the bias, the mean and
variance of the z-scores (ideally 0 and 1) and the coverage of the
Gaussian prediction intervals at several levels with their interval
scores, the squared correlation of observed and predicted values, the
mean CRPS and log score of the Gaussian predictive distributions
(`crps`, `log_score`, see
[`?kcv_metrics`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)),
and the mean squared z-score `msdr`;
[`kcv_rescale()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_rescale.md)
multiplies the sill of a prepared object by it, without a new
factorization, so that it becomes 1. With `by_fold = TRUE` it gives one
row per fold.

``` r

op <- par(mar = c(2, 2, 1, 1))
plot(meuse$x, meuse$y, col = designs$blocks, pch = 19, asp = 1,
  xlab = "", ylab = "")
```

![Block folds (3 x 4 grid over the bounding
box).](fastkcv_files/figure-html/plot-blocks-1.png)

Block folds (3 x 4 grid over the bounding box).

``` r

par(op)
```

## Scoring and repeated fold draws

Scaling the sill leaves the kriging predictions unchanged, so the RMSE
cannot tell a well-calibrated variance from one that is too large or too
small. The CRPS and the log score evaluate the whole Gaussian predictive
distribution, prediction and variance together, and favor a calibrated
variance. For the block folds, the mean squared z-score is about 0.5:
the variances are too large, and halving the sill brings the scores down
while the RMSE stays the same:

``` r

t(sapply(c(0.5, 1, 2), function(s) {
  m <- kcv_metrics(kcv_run(kcv_rescale(p, s), folds = designs$blocks))
  c(sill_factor = s, unlist(m[c("rmse", "msdr", "crps", "log_score")]))
}))
#>      sill_factor      rmse      msdr      crps log_score
#> [1,]         0.5 0.4379364 1.0349609 0.2461266 0.6350780
#> [2,]         1.0 0.4379364 0.5174804 0.2592772 0.7229114
#> [3,]         2.0 0.4379364 0.2587402 0.2947930 0.9401149
```

The residuals of points in the same fold are correlated, because they
are predicted from the same remaining data. `return_cov = TRUE` keeps
their covariance matrix in each fold, and `kcv_metrics(by_fold = TRUE)`
then adds a chi-square statistic per fold that accounts for that
correlation, with its p-value (`chi2`, `chi2_p`; see
[`?kcv_metrics`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
for why the folds are not independent tests). Under the model `chi2 / n`
is about 1:

``` r

out <- kcv_run(p, folds = designs$blocks, return_cov = TRUE)
kcv_metrics(out, by_fold = TRUE)[c("fold", "n", "msdr", "chi2", "chi2_p")]
#>   fold  n       msdr      chi2    chi2_p
#> 1    1 28 0.53809784 15.702896 0.9700177
#> 2    2  6 1.03525576  6.686177 0.3508466
#> 3    3  1 1.69013327  1.690133 0.1935834
#> 4    4 22 0.71515592 25.655445 0.2667690
#> 5    5 21 0.60865131 20.888812 0.4657523
#> 6    6  2 0.17393596  0.270696 0.8734119
#> 7    7 27 0.77691124 27.752105 0.4238382
#> 8    8 14 0.32207751  4.797013 0.9884418
#> 9    9 34 0.08507035  5.146653 1.0000000
```

Random folds and k-means folds change from one draw to the next, and so
do their metrics.
[`kcv_repeat()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_repeat.md)
draws the folds `R` times (20 by default) and cross-validates every draw
from the same prepared object, without a new factorization. It returns
the metrics of each draw and their mean and standard deviation:

``` r

set.seed(4)
reps <- list(
  random = kcv_repeat(p, function() fold_random(~ x + y, meuse, k = 10)),
  kmeans = kcv_repeat(p, function() fold_kmeans(~ x + y, meuse, k = 10))
)
do.call(rbind, lapply(names(reps), function(d) {
  s <- reps[[d]]$summary
  data.frame(design = d, s[s$metric %in% c("rmse", "msdr", "crps"), ],
    row.names = NULL)
}))
#>   design metric      mean          sd
#> 1 random   rmse 0.3825053 0.006339957
#> 2 random   msdr 0.7606483 0.023685579
#> 3 random   crps 0.2087905 0.003342753
#> 4 kmeans   rmse 0.4182888 0.008945288
#> 5 kmeans   msdr 0.4561667 0.028129189
#> 6 kmeans   crps 0.2454440 0.003965927
```

## Buffered leave-one-out

Buffered leave-one-out holds each observation out together with every
observation within a distance `buffer` of it, and predicts it from the
rest. As the radius grows past the range of spatial correlation, the
scores approach those of prediction at unsampled locations far from the
data. `buffer = 0` is ordinary leave-one-out. The column `n_heldout`
gives the size of each hold-out set (the observation and the neighbors
held out with it).

``` r

radii <- c(0, 100, 200, 400, 800)
t(sapply(radii, function(r) {
  out <- kcv_run(p, buffer = r)
  c(radius = r, mean_heldout = mean(out$n_heldout),
    unlist(kcv_metrics(out)[c("rmse", "mean_z", "var_z", "coverage_90")]))
}))
#>      radius mean_heldout      rmse       mean_z     var_z coverage_90
#> [1,]      0     1.000000 0.3771621 -0.003986240 0.7689624   0.9354839
#> [2,]    100     1.670968 0.3714215 -0.009283808 0.6786097   0.9483871
#> [3,]    200     5.064516 0.4349331  0.045777968 0.6756886   0.9419355
#> [4,]    400    15.529032 0.4640929  0.015686245 0.4840638   0.9548387
#> [5,]    800    42.212903 0.4397011  0.010197669 0.2782665   0.9935484
```

Each point is a separate kriging problem with its own hold-out set, so
the cost grows with the size of the hold-out sets. `targets` restricts
the predictions to a subset of the points. The hold-out sets are still
formed from all observations, so the statistics are those of a sample of
points:

``` r

set.seed(2)
tg <- sample(nrow(meuse), 40)
out <- kcv_run(p, buffer = 400, targets = tg)
nrow(out)
#> [1] 40
kcv_metrics(out)[c("n", "rmse", "var_z")]
#>    n      rmse     var_z
#> 1 40 0.4877383 0.5195106
```

## Several responses

The kriging weights depend on the locations, the model, the trend and
the folds, but not on the observed values. A matrix response is
therefore cross-validated from one factorization, and each additional
column costs only a few matrix products. The output stacks one block per
response and adds a `response` column.
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
then gives one row per response:

``` r

cv_metals <- kcv(cbind(log(zinc), log(copper), log(lead)) ~ 1, ~ x + y,
  meuse, model = v, folds = f10)
table(cv_metals$response)
#> 
#>   log(zinc) log(copper)   log(lead) 
#>         155         155         155
kcv_metrics(cv_metals)[c("response", "rmse", "var_z", "coverage_90")]
#>      response      rmse     var_z coverage_90
#> 1   log(zinc) 0.3998185 0.8371646   0.9225806
#> 2 log(copper) 0.3162379 0.5387856   0.9677419
#> 3   log(lead) 0.4050876 0.8744789   0.9096774
```

`kcv_run(p, y = )` cross-validates new responses at the locations of a
prepared object, with its trend and model. A simulation study is one
use: here, 200 fields are simulated from the variogram model at the
observation locations, and the cross-validated z-scores and interval
coverage are compared with their nominal values. They hold on average
when the model is correct:

``` r

C_v <- variogramLine(v, covariance = TRUE,
  dist_vector = as.matrix(dist(meuse[, c("x", "y")])))
set.seed(3)
sims <- crossprod(chol(C_v), matrix(rnorm(nrow(meuse) * 200),
  nrow(meuse)))
m_sim <- kcv_metrics(kcv_run(p, nfold = f10, y = sims))
nrow(m_sim)
#> [1] 200
colMeans(m_sim[c("mean_z", "var_z", "coverage_80", "coverage_95")])
#>       mean_z        var_z  coverage_80  coverage_95 
#> 3.085963e-05 1.028206e+00 7.938065e-01 9.484194e-01
```

Every response must be observed at every location. A missing value in
any column is an error, because a response cannot drop its own rows.

## A precomputed covariance matrix

[`kcv_engine()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md)
takes the covariance matrix of the observations, the trend matrix and
the folds directly. Any positive definite covariance can be used, for
example one gstat cannot express. Here, with the covariance from
[`gstat::variogramLine()`](https://r-spatial.github.io/gstat/reference/variogramLine.html),
it reproduces
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md):

``` r

D <- as.matrix(dist(meuse[, c("x", "y")]))
C <- variogramLine(v, covariance = TRUE, dist_vector = D)
y <- log(meuse$zinc)
F <- matrix(1, nrow(meuse), 1)
e <- kcv_engine(C, F, y, folds = seq_len(nrow(meuse)))
max(abs(e$pred - cv_fast$var1.pred))
#> [1] 6.217249e-15
```

The response can be a matrix: each column is cross-validated with the
same weights, which costs little more than a single column. As an
example of a covariance outside gstat’s models, observations with known,
site-specific measurement-error variances add them to the diagonal:

``` r

tau2 <- ifelse(meuse$soil == 1, 0.01, 0.1)
e2 <- kcv_engine(C + diag(tau2), F, cbind(y, log(meuse$copper)),
  folds = designs$blocks)
str(e2)
#> List of 3
#>  $ pred : num [1:155, 1:2] 6.01 6.01 6.01 6.01 6.01 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : NULL
#>   .. ..$ : chr [1:2] "y" ""
#>  $ var  : num [1:155] 0.698 0.698 0.698 0.788 0.786 ...
#>  $ folds: int [1:155] 9 9 9 9 9 9 9 9 9 9 ...
```

[`kcv_engine_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md)
and
[`kcv_engine_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md)
split it into the two stages, as
[`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
and
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
do.

## Performance, BLAS and memory

Almost all of the time goes into one dense Cholesky factorization and
one triangular inverse of the n x n covariance matrix. R hands these to
its BLAS and LAPACK libraries. The table below gives median times in
seconds on a 4-core laptop (Intel i7-6700HQ, OpenBLAS) for ordinary
kriging on simulated data (exponential model with a nugget, random
folds), from the benchmark scripts in the package sources
(`inst/bench/`). Each cell gives fastkcv’s time, then
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)’s
time and the speed-up.

|      n | LOO                     | 10-fold         | 5-fold          |
|-------:|:------------------------|:----------------|:----------------|
|  1,000 | 0.07; 68 (1,000x)       | 0.07; 1.4 (19x) | 0.08; 0.8 (11x) |
|  2,000 | 0.28; 391 (1,400x)      | 0.32; 8.5 (27x) | 0.34; 6.7 (19x) |
|  5,000 | 2.5; ~4,000 (~1,600x)\* | 2.8; 127 (45x)  | 3.3; 98 (29x)   |
| 10,000 | 15; –                   | 17; –           | 20; –           |

\* Not run: predicted from the smaller n. “–”:
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
not run (predicted above 10 minutes).

The speed-up is largest for leave-one-out and shrinks as the folds
become fewer and larger. A refit of k folds costs about k factorizations
of size n (k - 1) / k, while fastkcv’s single factorization dominates
its own time for all but a few large folds (each fold of size m adds
about m^2 n operations). A competent refit does one Cholesky
factorization of the remaining data per fold and one solve for all
right-hand sides, rather than running gstat’s general-purpose code.
Against it, fastkcv stops winning at 2 folds. The table gives the
refit’s time divided by fastkcv’s, over random and block folds; below 1,
the refit is faster.

| Folds | OpenBLAS (n = 250 to 10,000) | Reference BLAS (n = 250 to 5,000) |
|------:|:-----------------------------|:----------------------------------|
|     2 | 0.46 to 0.94                 | 0.38 to 0.52 (n to 10,000)        |
|     3 | 1.1 to 1.5                   | 0.95 to 1.2                       |
|     5 | 1.5 to 2.5                   | 2.0 to 2.9                        |
|    10 | 2.7 to 5.8                   | 4.3 to 6.5                        |

For 2-fold cross-validation a plain refit is therefore the better tool.

fastkcv computes exact global kriging.
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
with a local neighborhood (`nmax`) solves a different, approximate
kriging system of fixed size per prediction, so its time grows about
linearly in n. For 10-fold cross-validation with `nmax = 50` on the same
simulated data (ordinary kriging; script `inst/bench/bench-local.R`) it
takes 0.34 s at n = 2,000 and 0.47 s at n = 4,000, against 0.24 s and
1.1 s for fastkcv with OpenBLAS on 4 threads: local kriging catches up
between n = 2,000 and 3,000 (between 1,000 and 2,000 with the default 8
OpenBLAS threads, and below n = 1,000 with the reference BLAS). Its time
also grows with the number of folds: local leave-one-out took 58 s at n
= 4,000, against 0.9 s for fastkcv (OpenBLAS, 4 threads) and 24 s with
the reference BLAS. DiceKriging, which uses the same closed-form
leave-one-out formulas, is compared in the section “Related packages”.

With the reference BLAS every method is slower. fastkcv’s gain over
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
is still about 580x for leave-one-out at n = 1,000 and 2.3x to 6x for 5
to 10 folds at n = 1,000 to 5,000, but for 2 folds
[`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html)
is faster from n = 500. At n = 20,000,
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) takes
about 105 seconds (OpenBLAS).

Several responses share the factorization. At n = 5,000 (OpenBLAS), 100
responses take 2.7 s (leave-one-out) to 3.6 s (buffered, radius 50) in
one [`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md)
call, 3.7 to 5.2 ms per additional response. One
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) call
per response takes 233 to 317 s.

The reference BLAS that ships with many R builds is single-threaded and
much slower on these operations than an optimized BLAS such as OpenBLAS,
Intel MKL or Apple’s Accelerate. Check which one R uses with
`extSoftVersion()["BLAS"]` or
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html). To switch:

- Linux (Debian/Ubuntu): install an optimized BLAS such as OpenBLAS
  (`sudo apt install libopenblas0-pthread`); the system’s alternatives
  mechanism switches R to it without reinstalling anything.
- macOS: the CRAN build of R can use Apple’s Accelerate framework; see
  the R for macOS FAQ.
- Windows: see “R Installation and Administration” for replacing R’s
  BLAS.

Multithreaded BLAS libraries use all cores by default; when running
several R processes in parallel, limit the threads (for OpenBLAS, the
environment variable `OPENBLAS_NUM_THREADS`). OpenBLAS starts one thread
per logical CPU; on CPUs with simultaneous multithreading, one thread
per physical core can be much faster (`OPENBLAS_NUM_THREADS=4` on the
4-core, 8-thread laptop above: 1.4 to 1.8 times faster for 10-fold
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) at n =
1,000 to 4,000, script `inst/bench/bench-local.R`). The table above used
the default 8 threads.

[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) builds
the covariance matrix in place and needs one n x n matrix (8 n^2 bytes:
0.8 GB at n = 10,000, 3.2 GB at n = 20,000); its measured peak memory
use above R’s own baseline is within 2% of that at n = 20,000.
[`kcv_engine()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md)
copies the user’s matrix and needs two. The requirement is checked
before anything is allocated, against `getOption("fastkcv.max_gb", 6.4)`
GB; raise the option on machines with more memory.

## Related packages

fastkcv is a companion to gstat, not a fork or a replacement: fitting
the variogram and kriging new locations stay with gstat. It is a
separate package because the single factorization works only for global
kriging; gstat sets up a kriging system per prediction location, which
is what makes its local neighborhoods possible.

DiceKriging computes leave-one-out (`leaveOneOut.km()`) and, since
version 1.6.0, multiple-fold cross-validation (`cv()`) with the same
closed-form formulas (Dubrule 1983; Ginsbourger and Schärer 2024), for
tensor-product kernels on a design matrix with a homogeneous nugget;
`cv()` also accepts overlapping folds and returns the covariance
matrices of the cross-validation errors. From the same covariance matrix
the two give the same variances to about 1e-15 and predictions to within
6e-12, except for the `matern5_2` kernel without a nugget (badly
conditioned: 7e-9 to 2e-7). End to end (model setup plus
cross-validation, leave-one-out and 5- and 10-fold, n = 250 to 5,000),
fastkcv is 1.3 to 3.5 times faster with OpenBLAS and 0.9 to 2.0 times
with the reference BLAS; the cross-validation step alone is faster in
DiceKriging, which reuses the factorization that `km()` has already
done.

spmodel fits spatial linear models with its own covariance families and
computes exact leave-one-out (`loocv()`) and k-fold cross-validation
([`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md)) from
one inverse of the covariance matrix, with the trend re-estimated by
generalized least squares (local approximations above n = 5,000 by
default). With fixed covariance parameters it agrees with fastkcv to
3e-11, and with standard errors takes 17 to 54 times as long for 5- and
10-fold and 310 to 380 times as long for leave-one-out (OpenBLAS, n =
250 to 5,000; 12 to 90 times with predictions only). spmodel also
exports a function
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md): with
both packages attached, call
[`fastkcv::kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md)
explicitly.

For computer experiments, hetGP (`LOO_preds()`, for homoscedastic and
heteroscedastic Gaussian process models) and RobustGaSP
(`leave_one_out_rgasp()`) also give leave-one-out predictions for their
models.

blockCV and spatialsample build spatial folds (blocks, clusters,
buffers, nearest-neighbor distance matching) for any model, but do not
fit or predict with one. A partition from them, such as `folds_ids` from
blockCV’s `cv_spatial()`, `cv_cluster()` or `cv_group()`
(leave-group-out), can be passed to `kcv_run(folds = )`. blockCV’s
`cv_buffer()` and `cv_nndm()` return overlapping hold-out sets
(`folds_list`) rather than a partition; fastkcv’s own `buffer` argument
covers buffered leave-one-out.

|  | LOO | k-fold | Buffered LOO | Block / cluster folds | Models | Input | One factorization, exact | CV error covariance |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| fastkcv | yes | yes | yes | builders, any fold vector | gstat models, nugget, anisotropy | data.frame, `sf`, `sp` | yes | yes |
| gstat [`krige.cv()`](https://r-spatial.github.io/gstat/reference/krige.cv.html) | yes | yes | no | any fold vector | gstat models, nugget, anisotropy | data.frame, `sf`, `sp` | no (refits each fold) | no |
| DiceKriging `leaveOneOut.km()`, `cv()` | yes | yes | overlapping folds, no builder | any index list | tensor-product kernels, homogeneous nugget | design matrix | yes | yes |
| spmodel `loocv()`, [`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md) | yes | yes | no | any fold vector | own families, nugget, anisotropy | data.frame, `sf` | yes (local above n = 5,000) | no |
| blockCV | NNDM, kNNDM | yes | yes | yes, and leave-group-out | (folds only) | `sf`, `sp` points | (folds only) | (folds only) |
| spatialsample | yes (`v = Inf`) | yes | yes | yes | (folds only) | `sf` | (folds only) | (folds only) |

“(folds only)”: the package returns fold assignments and fits no model.
NNDM is nearest-neighbor distance matching (`cv_nndm()`), a variant of
leave-one-out; blockCV’s buffered leave-one-out is `cv_buffer()`.
spatialsample’s buffered leave-one-out is `spatial_buffer_vfold_cv()`
with `v = Inf` and a `buffer`.
