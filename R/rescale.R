#' Rescale the sill of a prepared model
#'
#' `kcv_rescale()` multiplies the sill of a prepared model (the variance of
#' the process, the sum of all partial sills including the nugget) by a
#' factor, without a new factorization; `scale_vgm()` does the same to a
#' gstat model. Use them when cross-validation shows that the kriging variances
#' are too large or too small overall: a mean squared z-score (`msdr` in
#' [kcv_metrics()]) above 1 means they are too small. Rescaling by `msdr`
#' makes it exactly 1 and leaves the predictions unchanged.
#'
#' Multiplying every partial sill of the variogram model by \eqn{s > 0}
#' (every nested component and the nugget) multiplies the covariance matrix
#' by \eqn{s}. The cross-validation residuals do not change: the kriging
#' weights, including the generalized least squares trend of ordinary and
#' universal kriging, are invariant to the scale of the covariance. The
#' kriging variances are multiplied by \eqn{s} and the z-scores divided by
#' \eqn{\sqrt{s}}, for every fold design and for buffered leave-one-out.
#' The mean squared z-score (`msdr` in [kcv_metrics()]) is therefore divided
#' by \eqn{s}.
#'
#' `kcv_rescale()` returns the prepared object of the scaled model without a
#' new factorization: with \eqn{C = R'R}, the Cholesky factor of \eqn{sC} is
#' \eqn{\sqrt{s} R}, so every stored factor is divided by \eqn{\sqrt{s}} and
#' the diagonal of \eqn{Q} by \eqn{s}, in \eqn{O(n^2)} operations. The
#' estimated reciprocal condition number does not change. `scale_vgm()`
#' returns the scaled gstat model, to krige with or to pass to [fastkcv()]; the
#' two give the same results up to rounding.
#'
#' The result of `kcv_rescale()` is a new object with its own
#' \eqn{n \times n} factor, so holding it next to `prepared` takes
#' \eqn{16 n^2} bytes; this is checked against the `fastkcv.max_gb` budget
#' (see [kcv_cov()]).
#'
#' @param prepared A `kcv_prepared` object from [kcv_prepare()] or
#'   [kcv_cov_prepare()].
#' @param s The factor that multiplies every partial sill: a single finite
#'   number greater than 0.
#' @param model A `gstat` variogram model ([gstat::vgm()]).
#' @return `kcv_rescale()`: a `kcv_prepared` object for the scaled model,
#'   for [kcv_run()]. `scale_vgm()`: `model` with every `psill` multiplied
#'   by `s`.
#' @seealso [kcv_metrics()] for `msdr`.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897, 0.05)
#' p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = v)
#' m <- kcv_metrics(kcv_run(p))
#' m$msdr
#'
#' # Calibrate the sill so that the leave-one-out MSDR is 1.
#' p2 <- kcv_rescale(p, m$msdr)
#' kcv_metrics(kcv_run(p2))$msdr
#' scale_vgm(v, m$msdr)
#'
#' # The same calibration for buffered leave-one-out.
#' s <- kcv_metrics(kcv_run(p, buffer = 300))$msdr
#' kcv_metrics(kcv_run(kcv_rescale(p, s), buffer = 300))$msdr
#'
#' # Several responses: one factor per response.
#' p3 <- kcv_prepare(cbind(log(zinc), log(copper)) ~ 1, ~ x + y, meuse,
#'   model = v)
#' kcv_metrics(kcv_run(p3))[c("response", "msdr")]
kcv_rescale <- function(prepared, s) {
  check_prepared(prepared)
  check_scale(s)
  # The scaled factor is a new n x n matrix next to `prepared`.
  check_memory(length(prepared$qdiag), matrices = 2)
  r <- sqrt(s)
  # Wt = R^-T, so the factor of sC is Wt / sqrt(s); B = Wt U, its Cholesky
  # factor S (B'B = S'S) and G = S^-T (Wt'B)' scale the same way, and
  # diag(Q) by 1 / s. Empty for simple kriging. U, F, beta, inp and rcond
  # do not depend on the scale.
  for (nm in c("Wt", "B", "S", "G")) {
    prepared[[nm]] <- prepared[[nm]] / r
  }
  prepared$qdiag <- prepared$qdiag / s
  prepared
}

#' @rdname kcv_rescale
#' @export
scale_vgm <- function(model, s) {
  check_vgm(model)
  check_scale(s)
  model$psill <- model$psill * s
  model
}

check_scale <- function(s) {
  if (!is.numeric(s) || length(s) != 1 || !is.finite(s) || s <= 0) {
    stop("`s` must be a single finite number greater than 0 (the factor ",
      "that multiplies every partial sill).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
