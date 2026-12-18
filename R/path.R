#' Compare nugget values by cross-validation
#'
#' Cross-validates a variogram model for each of several values of its
#' nugget (the part of the variance that is uncorrelated between
#' locations: measurement error and variation at scales below the sampling
#' distance) and returns the [kcv_metrics()]
#' of each value, so that the nugget can be chosen by how well the model
#' predicts rather than by fitting the empirical variogram. Leave-one-out,
#' k-fold and buffered leave-one-out are available, as in [fastkcv()]. All
#' values come from one eigendecomposition instead of one factorization
#' each, which pays off from about ten values on; for a few values, a loop
#' over [fastkcv()] is about as fast.
#'
#' The nugget values are ratios \eqn{\eta} to the structured sill
#' \eqn{\sigma^2}, the sum of the partial sills of the non-nugget components
#' of `model`. Value \eqn{\eta} stands for `model` with a `Nug` component of
#' partial sill \eqn{\eta \sigma^2}, replacing the nugget of `model` or added
#' to it; the other components (ranges, anisotropy, nesting) are kept. Its
#' row equals [kcv_metrics()] of [fastkcv()] with that model and the same
#' `nfold`, `folds`, `buffer` and `targets`.
#'
#' With \eqn{S} the covariance matrix of the non-nugget components, the
#' covariance matrix of value \eqn{\eta} is \eqn{C = S + \eta \sigma^2 I}.
#' One eigendecomposition \eqn{S = V \Lambda V'} (LAPACK `dsyevd`) gives
#' \eqn{C^{-1} = V (\Lambda + \eta \sigma^2 I)^{-1} V'} for every value, and
#' with it the leave-one-out residuals and variances in \eqn{O(n^2 p)}
#' operations per value (\eqn{p} trend coefficients). A fold or buffered
#' hold-out set of \eqn{m} observations adds \eqn{O(m^2 n)} operations per
#' value, so for k-fold and buffered leave-one-out the path saves the
#' factorization of each value but not the work on the hold-out sets. The
#' eigendecomposition costs several times the factorization of [fastkcv()]. It
#' needs three \eqn{n \times n} matrices (\eqn{24 n^2} bytes), checked
#' against the `fastkcv.max_gb` budget (see [kcv_cov()]); the budget left
#' after one of them must also hold the hold-out set with the most
#' observations, about \eqn{8 \max(n m + m^2, 4 m^2)} bytes, and with
#' `buffer` the hold-out sets (4 bytes per member).
#'
#' Column `rcond` is the exact reciprocal condition number of \eqn{C} in
#' the 2-norm, \eqn{(\lambda_{min} + \eta \sigma^2) / (\lambda_{max} + \eta
#' \sigma^2)}; below `getOption("fastkcv.rcond_warn", 1e-13)` a warning is
#' given, as in [fastkcv()]. A value for which \eqn{C} is not positive definite
#' (a negative value, or a very smooth model without a nugget) gets `rcond`
#' 0 and `NA` metrics, as does a value whose kriging system is numerically
#' singular, so that one bad value does not stop the path.
#'
#' @inheritParams fastkcv
#' @param formula As in [fastkcv()], with a single response.
#' @param model A `gstat` variogram model ([gstat::vgm()]) with at least one
#'   non-nugget component of positive partial sill and at most one `Nug`
#'   component, whose partial sill is replaced by the path.
#' @param nugget The nugget values, as ratios to the structured sill: a
#'   numeric vector of finite values.
#' @return A data.frame with one row per value of `nugget`: column `nugget`,
#'   the columns of [kcv_metrics()], `sill_scale` and `rcond`. `sill_scale`
#'   is the `msdr`: multiplying every partial sill by it ([scale_vgm()])
#'   makes the `msdr` 1 without changing the residuals. With `targets`, the
#'   metrics are over the targets. Attribute `"best"` is the value of
#'   `nugget` with the lowest `rmse`.
#' @seealso [kcv_metrics()] for the columns; [kcv_rescale()] for the sill.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897)
#' path <- kcv_nugget(log(zinc) ~ 1, ~ x + y, meuse, model = v,
#'   nugget = c(0, 0.05, 0.1, 0.2, 0.5, 1))
#' path[c("nugget", "rmse", "msdr", "rcond")]
#' attr(path, "best")
#'
#' # Buffered leave-one-out: neighbors within 300 m are held out too.
#' kcv_nugget(log(zinc) ~ 1, ~ x + y, meuse, model = v,
#'   nugget = c(0.05, 0.2, 0.5), buffer = 300)[c("nugget", "rmse")]
kcv_nugget <- function(formula, locations, data, model, nugget, nfold,
                       folds = NULL, beta = NULL, buffer = NULL,
                       targets = NULL) {
  inp <- kcv_inputs(formula, locations, data, model, beta)
  model <- inp$model
  inp <- inp$inp
  if (!is.numeric(nugget) || length(nugget) == 0 || any(!is.finite(nugget))) {
    stop("`nugget` must be a numeric vector of finite values (ratios to ",
      "the structured sill).",
      call. = FALSE
    )
  }
  check_single(inp, "kcv_nugget()")
  check_path_model(model)
  scheme <- path_scheme(nfold, folds, buffer, targets, nrow(inp$y))
  path <- nugget_path(inp, model, beta, scheme)
  out <- do.call(rbind, lapply(nugget, path))
  rownames(out) <- NULL
  if (any(out$rcond > 0)) check_rcond(min(out$rcond[out$rcond > 0]))
  attr(out, "best") <- out$nugget[which.min(out$rmse)[1]]
  out
}

check_single <- function(inp, fun) {
  if (ncol(inp$y) > 1) {
    stop(fun, " takes a single response.", call. = FALSE)
  }
}

check_path_model <- function(model) {
  is_nug <- model$model == "Nug"
  if (sum(is_nug) > 1 || !(sum(model$psill[!is_nug]) > 0)) {
    stop("`model` needs a non-nugget component with a positive partial ",
      "sill and at most one Nug component: the `nugget` values are ratios ",
      "to the sum of the non-nugget partial sills.",
      call. = FALSE
    )
  }
}

# The hold-out scheme of kcv_nugget() and kcv_tune(), resolved once (random
# folds are drawn here). `nfold` may be missing, as in fastkcv().
path_scheme <- function(nfold, folds, buffer, targets, n) {
  if (!is.null(buffer) || !is.null(targets)) {
    rows <- check_buffer_args(buffer, missing(nfold), folds, targets, n)
    list(buffer = buffer, labels = if (is.null(rows)) seq_len(n) else rows)
  } else {
    fold <- resolve_folds(nfold, folds, n)
    list(fold = fold, labels = sort(unique(fold)))
  }
}

# Eigendecomposes the structured part of `model` once and returns a
# function of the nugget ratio eta giving its one-row data.frame: `nugget`,
# the kcv_metrics() columns, `sill_scale` and `rcond`. No rcond warning.
nugget_path <- function(inp, model, beta, scheme) {
  y <- drop(inp$y)
  n <- length(y)
  buffered <- !is.null(scheme$buffer)
  labels <- scheme$labels
  advice <- if (buffered) {
    "`targets` or a smaller `buffer`"
  } else {
    "more, smaller folds"
  }
  check_memory(n, matrices = 3)
  sets <- if (buffered) {
    buffer_sets_cpp(inp$coords, as.double(scheme$buffer), labels - 1L)
  } else {
    unname(split(seq_len(n) - 1L, match(scheme$fold, labels)))
  }
  # Beside V: the sets, and for the largest set (m points) its rows of V,
  # Q[I, I], and the factor, inverse factor and inverse of Q[I, I].
  size <- lengths(sets)
  mx <- as.double(max(size))
  if (4 * sum(size) + (mx > 1) * 8 * max(n * mx + mx^2, 4 * mx^2) >
    budget_after_factor(n)) {
    err_run_memory(advice)
  }
  is_nug <- model$model == "Nug"
  sill <- sum(model$psill[!is_nug])
  simple <- !is.null(beta)
  r <- if (simple) y - drop(inp$F %*% as.matrix(beta)) else y
  e <- do.call(prepare_eigen_cpp, c(
    list(inp$coords), model_cpp_args(model[!is_nug, ]),
    list(U = trend_basis(inp$F, beta), y = r, simple = simple, sets = sets)
  ))
  if (buffered && e$status %in% 3:4) {
    raise_buffer_status(e$status, labels[e$fold], size[e$fold],
      scheme$buffer, n)
  }
  if (e$status != 0) raise_status(e$status, labels[e$fold], n, matrices = 3)
  if (e$weak > 0) {
    warn_weak_trend(e$weak_ev, if (buffered) {
      buffer_label(labels[e$weak], size[e$weak], scheme$buffer, n)
    } else {
      paste("Fold", labels[e$weak])
    }, buffered)
  }
  l <- e$values # ascending
  obs <- if (buffered) y[labels] else y
  scored <- if (buffered) labels - 1L else integer(0)
  function(eta) {
    g <- eta * sill
    res <- list(residual = NA_real_, var = NA_real_)
    rcond <- 0
    if (l[1] + g > 0) {
      rcond <- (l[1] + g) / (l[n] + g)
      fit <- nugget_cv_cpp(e$V, l, e$P, e$z, g, simple, sets, scored)
      if (fit$status == 0) res <- fit
    }
    m <- kcv_metrics(data.frame(observed = obs, residual = res$residual,
      var1.var = res$var))
    cbind(nugget = eta, m, sill_scale = m$msdr, rcond = rcond)
  }
}
