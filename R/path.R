#' Leave-one-out cross-validation along a path of nugget values
#'
#' Cross-validates a variogram model by leave-one-out for each of several
#' nugget values, from one eigendecomposition instead of one factorization
#' per value.
#'
#' The nugget values are ratios \eqn{\eta} to the structured sill
#' \eqn{\sigma^2}, the sum of the partial sills of the non-nugget components
#' of `model`. Value \eqn{\eta} stands for `model` with a `Nug` component of
#' partial sill \eqn{\eta \sigma^2}, replacing the nugget of `model` or added
#' to it; the other components (ranges, anisotropy, nesting) are kept. Its
#' row equals [kcv_metrics()] of the leave-one-out [kcv()] with that model.
#'
#' With \eqn{S} the covariance matrix of the non-nugget components, the
#' covariance matrix of value \eqn{\eta} is \eqn{C = S + \eta \sigma^2 I}.
#' One eigendecomposition \eqn{S = V \Lambda V'} (LAPACK `dsyevd`) gives
#' \eqn{C^{-1} = V (\Lambda + \eta \sigma^2 I)^{-1} V'} for every value, and
#' with it the leave-one-out residuals and variances in \eqn{O(n^2 p)}
#' operations per value (\eqn{p} trend coefficients). The eigendecomposition
#' costs several times the factorization of [kcv()]. It needs three \eqn{n \times n} matrices
#' (\eqn{24 n^2} bytes), checked against the `fastkcv.max_gb` budget (see
#' [kcv_engine()]).
#'
#' Column `rcond` is the exact reciprocal condition number of \eqn{C} in
#' the 2-norm, \eqn{(\lambda_{min} + \eta \sigma^2) / (\lambda_{max} + \eta
#' \sigma^2)}; below `getOption("fastkcv.rcond_warn", 1e-13)` a warning is
#' given, as in [kcv()]. A value for which \eqn{C} is not positive definite
#' (a negative value, or a very smooth model without a nugget) gets `rcond`
#' 0 and `NA` metrics, as does a value whose kriging system is numerically
#' singular, so that one bad value does not stop the path.
#'
#' @inheritParams kcv
#' @param formula As in [kcv()], with a single response.
#' @param model A `gstat` variogram model ([gstat::vgm()]) with at least one
#'   non-nugget component of positive partial sill and at most one `Nug`
#'   component, whose partial sill is replaced by the path.
#' @param nugget The nugget values, as ratios to the structured sill: a
#'   numeric vector of finite values.
#' @return A data.frame with one row per value of `nugget`: column `nugget`,
#'   the columns of [kcv_metrics()], `sill_scale` and `rcond`. `sill_scale`
#'   is the `msdr`: multiplying every partial sill by it ([scale_vgm()])
#'   makes the `msdr` 1 without changing the residuals. Attribute `"best"`
#'   is the value of `nugget` with the lowest `rmse`.
#' @seealso [kcv_metrics()] for the columns; [kcv_rescale()] for the sill.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897)
#' path <- kcv_nugget_path(log(zinc) ~ 1, ~ x + y, meuse, model = v,
#'   nugget = c(0, 0.05, 0.1, 0.2, 0.5, 1))
#' path[c("nugget", "rmse", "msdr", "rcond")]
#' attr(path, "best")
kcv_nugget_path <- function(formula, locations, data, model, nugget,
                            beta = NULL) {
  inp <- kcv_inputs(formula, locations, data, model, beta)
  model <- inp$model
  inp <- inp$inp
  if (!is.numeric(nugget) || length(nugget) == 0 || any(!is.finite(nugget))) {
    stop("`nugget` must be a numeric vector of finite values (ratios to ",
      "the structured sill).",
      call. = FALSE
    )
  }
  if (ncol(inp$y) > 1) {
    stop("kcv_nugget_path() takes a single response.", call. = FALSE)
  }
  is_nug <- model$model == "Nug"
  sill <- sum(model$psill[!is_nug])
  if (sum(is_nug) > 1 || !(sill > 0)) {
    stop("`model` needs a non-nugget component with a positive partial ",
      "sill and at most one Nug component: the `nugget` values are ratios ",
      "to the sum of the non-nugget partial sills.",
      call. = FALSE
    )
  }
  y <- drop(inp$y)
  n <- length(y)
  check_memory(n, matrices = 3)
  simple <- !is.null(beta)
  r <- if (simple) y - drop(inp$F %*% as.matrix(beta)) else y
  e <- do.call(prepare_eigen_cpp, c(
    list(inp$coords), model_cpp_args(model[!is_nug, ]),
    list(U = trend_basis(inp$F, beta), y = r, simple = simple)
  ))
  if (e$status != 0) raise_status(e$status, e$fold, n, matrices = 3)
  l <- e$values # ascending
  out <- do.call(rbind, lapply(nugget, function(eta) {
    g <- eta * sill
    res <- list(residual = NA_real_, var = NA_real_)
    rcond <- 0
    if (l[1] + g > 0) {
      rcond <- (l[1] + g) / (l[n] + g)
      fit <- nugget_loo_cpp(e$V, l, e$P, e$z, g, simple)
      if (fit$status == 0) res <- fit
    }
    m <- kcv_metrics(data.frame(observed = y, residual = res$residual,
      var1.var = res$var))
    cbind(nugget = eta, m, sill_scale = m$msdr, rcond = rcond)
  }))
  rownames(out) <- NULL
  if (any(out$rcond > 0)) check_rcond(min(out$rcond[out$rcond > 0]))
  attr(out, "best") <- out$nugget[which.min(out$rmse)[1]]
  out
}
