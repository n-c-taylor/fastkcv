# Rescale the sill of a prepared model

Multiplying every partial sill of the variogram model by \\s \> 0\\
(every nested component and the nugget) multiplies the covariance matrix
by \\s\\. The cross-validation residuals do not change: the kriging
weights, including the generalized least squares trend of ordinary and
universal kriging, are invariant to the scale of the covariance. The
kriging variances are multiplied by \\s\\ and the z-scores divided by
\\\sqrt{s}\\, for every fold design and for buffered leave-one-out. The
mean squared z-score (`msdr` in
[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md))
is therefore divided by \\s\\, and rescaling by \\s\\ = `msdr` makes it
exactly 1.

## Usage

``` r
kcv_rescale(prepared, s)

scale_vgm(model, s)
```

## Arguments

- prepared:

  A `kcv_prepared` object from
  [`kcv_engine_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md)
  or
  [`kcv_prepare()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md).

- s:

  The factor that multiplies every partial sill: a single finite number
  greater than 0.

- model:

  A `gstat` variogram model
  ([`gstat::vgm()`](https://r-spatial.github.io/gstat/reference/vgm.html)).

## Value

`kcv_rescale()`: a `kcv_prepared` object for the scaled model, for
[`kcv_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_prepare.md)
or
[`kcv_engine_run()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md).
`scale_vgm()`: `model` with every `psill` multiplied by `s`.

## Details

`kcv_rescale()` returns the prepared object of the scaled model without
a new factorization: with \\C = R'R\\, the Cholesky factor of \\sC\\ is
\\\sqrt{s} R\\, so every stored factor is divided by \\\sqrt{s}\\ and
the diagonal of \\Q\\ by \\s\\, in \\O(n^2)\\ operations. The estimated
reciprocal condition number does not change. `scale_vgm()` returns the
scaled gstat model, to krige with or to pass to
[`kcv()`](https://n-c-taylor.github.io/fastkcv/reference/kcv.md); the
two give the same results up to rounding.

The result of `kcv_rescale()` is a new object with its own \\n \times
n\\ factor, so holding it next to `prepared` takes \\16 n^2\\ bytes;
this is checked against the `fastkcv.max_gb` budget (see
[`kcv_engine()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_engine.md)).

## See also

[`kcv_metrics()`](https://n-c-taylor.github.io/fastkcv/reference/kcv_metrics.md)
for `msdr`.

## Examples

``` r
data(meuse, package = "sp")
v <- gstat::vgm(0.59, "Sph", 897, 0.05)
p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = v)
m <- kcv_metrics(kcv_run(p))
m$msdr
#> [1] 0.8227633

# Calibrate the sill so that the leave-one-out MSDR is 1.
p2 <- kcv_rescale(p, m$msdr)
kcv_metrics(kcv_run(p2))$msdr
#> [1] 1
scale_vgm(v, m$msdr)
#>   model      psill range
#> 1   Nug 0.04113817     0
#> 2   Sph 0.48543036   897

# The same calibration for buffered leave-one-out.
s <- kcv_metrics(kcv_run(p, buffer = 300))$msdr
kcv_metrics(kcv_run(kcv_rescale(p, s), buffer = 300))$msdr
#> [1] 1

# Several responses: one factor per response.
p3 <- kcv_prepare(cbind(log(zinc), log(copper)) ~ 1, ~ x + y, meuse,
  model = v)
kcv_metrics(kcv_run(p3))[c("response", "msdr")]
#>      response      msdr
#> 1   log(zinc) 0.8227633
#> 2 log(copper) 0.5233674
```
