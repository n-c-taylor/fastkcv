#' Tune a variogram model by cross-validation
#'
#' Chooses the range, the nugget and the smoothness (`kappa`) of a
#' variogram model by how well the model predicts held-out observations,
#' instead of by how closely it follows the empirical variogram (as
#' [gstat::fit.variogram()] does). The criterion is the mean squared
#' cross-validation error of leave-one-out, k-fold or buffered
#' leave-one-out, as in [fastkcv()]. The sill is then calibrated so that
#' the kriging variances match the cross-validation errors on average.
#'
#' The parameters in `tune` are searched on the log scale within `lower`
#' and `upper`: `"range"` is one factor that multiplies every non-nugget
#' range of `model` (ratios of nested ranges and the anisotropy are kept),
#' `"kappa"` is the `kappa` of the single `Mat` or `Ste` component, and
#' `"nugget"` is the nugget as a ratio to the structured sill, as in
#' [kcv_nugget()]. With `"nugget"`, each value of the other parameters
#' takes one eigendecomposition, along which the nugget is optimized;
#' without it, each value takes one factorization as in [fastkcv()]. One
#' parameter (the nugget along the path, or the only other one) is
#' searched at five points spread over its bounds and at its start value,
#' then by [stats::optimize()] around the best of them; two other
#' parameters are searched by [stats::optim()] (`"L-BFGS-B"`) from their
#' start values. The start model is evaluated first
#' and kept if nothing better is found, so the returned value is never
#' above that of `model`. A value of the parameters that cannot be
#' cross-validated (a covariance matrix that is not numerically positive
#' definite, for example a Gaussian model without a nugget at a long
#' range) gets `NA` in the trace and is avoided.
#'
#' The mean squared error does not depend on the sill, so every partial
#' sill of the best model is finally multiplied by its `msdr` (see
#' [kcv_rescale()]), which makes the mean squared z-score of the returned
#' model 1. The search may find a local minimum only; the trace shows
#' every evaluation. Range and nugget often trade off: the error can be
#' nearly flat along a ridge of longer ranges with smaller nuggets, so
#' models with quite different ranges may predict about equally well, and
#' the range is better determined when the nugget is fixed.
#'
#' A search takes 15 to 30 evaluations for one parameter and more for
#' two. Without `"nugget"`, an evaluation costs one [fastkcv()]; with it,
#' one eigendecomposition, about ten times as much. At n = 2,000 with an
#' optimized BLAS, tuning the range takes seconds and the range with the
#' nugget under a minute, for leave-one-out and 5-fold alike; the
#' reference BLAS is five to ten times slower. With `"nugget"`, memory is
#' that of [kcv_nugget()].
#'
#' The cross-validation error of the tuned model is optimistic as an
#' estimate of its prediction error, more so than that of a fixed model
#' (see "Cross-validation error of a fitted model" in [fastkcv()]): the
#' parameters were chosen to make it small on the same folds. An unbiased
#' estimate needs nested cross-validation, with the tuning repeated
#' within each outer fold.
#'
#' @inheritParams fastkcv
#' @param formula As in [fastkcv()], with a single response.
#' @param model The start model, a `gstat` variogram model
#'   ([gstat::vgm()]). With `"nugget"` in `tune`, it needs a non-nugget
#'   component with a positive partial sill and at most one `Nug`
#'   component; with `"kappa"`, exactly one `Mat` or `Ste` component.
#' @param tune The parameters to tune: one or more of `"range"`,
#'   `"nugget"` and `"kappa"`.
#' @param lower,upper Named vectors of bounds for some of the parameters
#'   in `tune`, finite and greater than 0, with `lower < upper`. Defaults:
#'   `range` 0.1 to 10 (the factor), `nugget` 1e-4 to 10 (the ratio),
#'   `kappa` 0.1 to 5.
#' @return A list with
#'   * `model`: the tuned model, with its sill calibrated, ready for
#'     [fastkcv()] or [gstat::krige()];
#'   * `value`: its mean squared cross-validation error;
#'   * `trace`: a data.frame with one row per evaluation, the start model
#'     first: the parameters in `tune` (the range factor, the nugget
#'     ratio, `kappa`), `mse`, `sill_scale` (the `msdr`) and `rcond` (as
#'     in [kcv_prepare()] without `"nugget"`, as in [kcv_nugget()] with
#'     it).
#' @seealso [kcv_nugget()] to score a model for many nugget values.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897, 0.05)
#' fit <- kcv_tune(log(zinc) ~ 1, ~ x + y, meuse, model = v)
#' fit$model
#' fit$value
#'
#' # Range and smoothness of a Matern model by 5-fold cross-validation.
#' set.seed(1)
#' fit5 <- kcv_tune(log(zinc) ~ 1, ~ x + y, meuse,
#'   model = gstat::vgm(0.6, "Mat", 300, 0.05, kappa = 1),
#'   tune = c("range", "kappa"), nfold = 5)
#' fit5$model
kcv_tune <- function(formula, locations, data, model,
                     tune = c("range", "nugget"), nfold, folds = NULL,
                     buffer = NULL, lower = NULL, upper = NULL) {
  inp <- kcv_inputs(formula, locations, data, model, NULL)
  model <- inp$model
  inp <- inp$inp
  check_single(inp, "kcv_tune()")
  tune <- check_tune(tune, model)
  bounds <- log(tune_bounds(tune, lower, upper))
  scheme <- path_scheme(nfold, folds, buffer, NULL, nrow(inp$y))
  nug <- "nugget" %in% tune
  outer <- setdiff(tune, "nugget")
  is_nug <- model$model == "Nug"
  mat <- model$model %in% c("Mat", "Ste")
  start <- c(range = 1, kappa = model$kappa[mat][1])[outer]

  # Evaluations are scored without warnings; only the returned model's
  # rcond is checked.
  old <- options(fastkcv.rcond_warn = 0)
  on.exit(options(old))
  exact <- function(m) {
    p <- kcv_factor(inp, m, NULL)
    cv <- if (is.null(scheme$buffer)) {
      run_scheme(p, inp, scheme$fold, NULL, NULL, NULL, FALSE)
    } else {
      run_scheme(p, inp, , NULL, scheme$buffer, NULL, FALSE)
    }
    met <- kcv_metrics(cv)
    data.frame(mse = met$rmse^2, sill_scale = met$msdr, rcond = p$rcond)
  }
  eta <- sum(model$psill[is_nug]) / sum(model$psill[!is_nug])
  trace <- list(data.frame(c(
    as.list(start), if (nug) list(nugget = eta), exact(model)
  )))
  # A failed evaluation counts as ten times the start value, finite so
  # that L-BFGS-B's finite differences stay finite.
  penalty <- 10 * trace[[1]]$mse
  # The weak-trend warning depends on the folds only, so the start model
  # has already given it.
  evaluate <- function(lx) {
    x <- stats::setNames(exp(lx), outer)
    m <- tune_model(model, x)
    row <- withCallingHandlers(
      if (nug) {
        tune_nugget(nugget_path(inp, m, NULL, scheme), bounds[, "nugget"], eta)
      } else {
        tryCatch(exact(m), error = function(e) {
          data.frame(mse = NA_real_, sill_scale = NA_real_, rcond = NA_real_)
        })
      },
      fastkcv_weak_trend = function(w) invokeRestart("muffleWarning")
    )
    trace[[length(trace) + 1]] <<- data.frame(c(as.list(x), row))
    if (is.finite(row$mse)) row$mse else penalty
  }
  if (length(outer) == 0) {
    evaluate(numeric(0))
  } else if (length(outer) == 1) {
    search_1d(evaluate, bounds[, outer], log(start))
  } else {
    stats::optim(pmin(pmax(log(start), bounds[1, outer]), bounds[2, outer]),
      evaluate,
      method = "L-BFGS-B", lower = bounds[1, outer], upper = bounds[2, outer]
    )
  }
  trace <- do.call(rbind, trace)
  b <- which.min(trace$mse)
  best <- model
  if (b > 1) {
    best <- tune_model(model, unlist(trace[b, outer, drop = FALSE]))
    if (nug) best <- with_nugget(best, trace$nugget[b])
  }
  options(old)
  check_rcond(trace$rcond[b])
  list(
    model = scale_vgm(best, trace$sill_scale[b]), value = trace$mse[b],
    trace = trace
  )
}

# The names in `tune`, checked against `model`, in a fixed order.
check_tune <- function(tune, model) {
  if (!is.character(tune) || length(tune) == 0 || anyDuplicated(tune) ||
    !all(tune %in% c("range", "nugget", "kappa"))) {
    stop("`tune` must name one or more of \"range\", \"nugget\" and ",
      "\"kappa\", each once.",
      call. = FALSE
    )
  }
  if ("nugget" %in% tune) check_path_model(model)
  if ("kappa" %in% tune && sum(model$model %in% c("Mat", "Ste")) != 1) {
    stop("Tuning \"kappa\" needs exactly one Mat or Ste component in ",
      "`model`.",
      call. = FALSE
    )
  }
  intersect(c("range", "kappa", "nugget"), tune)
}

# A 2 x length(tune) matrix: lower bounds in row 1, upper in row 2.
tune_bounds <- function(tune, lower, upper) {
  lo <- c(range = 0.1, kappa = 0.1, nugget = 1e-4)[tune]
  hi <- c(range = 10, kappa = 5, nugget = 10)[tune]
  for (b in list(lower, upper)) {
    if (!is.null(b) && (!is.numeric(b) || !all(names(b) %in% tune) ||
      is.null(names(b)))) {
      stop("`lower` and `upper` must be numeric vectors named by ",
        "parameters in `tune`.",
        call. = FALSE
      )
    }
  }
  lo[names(lower)] <- lower
  hi[names(upper)] <- upper
  if (any(!is.finite(c(lo, hi))) || any(lo <= 0) || any(lo >= hi)) {
    stop("Each bound must be finite and greater than 0, with `lower` ",
      "below `upper`.",
      call. = FALSE
    )
  }
  rbind(lo, hi)
}

# `model` with every non-nugget range multiplied by x["range"] and the
# kappa of its Mat or Ste component set to x["kappa"], for those present.
tune_model <- function(model, x) {
  if ("range" %in% names(x)) {
    s <- model$model != "Nug"
    model$range[s] <- model$range[s] * x[["range"]]
  }
  if ("kappa" %in% names(x)) {
    model$kappa[model$model %in% c("Mat", "Ste")] <- x[["kappa"]]
  }
  model
}

# `model` with its nugget set to ratio `eta` of the structured sill.
with_nugget <- function(model, eta) {
  s <- model[model$model != "Nug", ]
  gstat::vgm(eta * sum(s$psill), "Nug", 0, add.to = s)
}

# The best nugget ratio of `path` (from nugget_path()) within log bounds
# `lb`, starting from ratio `eta`: its row, reduced to the trace columns.
tune_nugget <- function(path, lb, eta) {
  best <- NULL
  search_1d(function(le) {
    r <- path(exp(le))
    if (is.null(best) || isTRUE(r$rmse < best$rmse)) best <<- r
    if (is.finite(r$rmse)) r$rmse^2 else .Machine$double.xmax
  }, lb, log(eta))
  data.frame(nugget = best$nugget, mse = best$rmse^2,
    sill_scale = best$sill_scale, rcond = best$rcond)
}

# Minimizes `f` over the interval `lb`: first at 5 points spread over it
# and at `x0` (the start, if inside), so that a basin missed by a golden
# section search from the ends is still found, then by optimize() between
# the neighbors of the best of them.
search_1d <- function(f, lb, x0) {
  x <- sort(unique(c(seq(lb[1], lb[2], length.out = 5),
    x0[is.finite(x0) & x0 > lb[1] & x0 < lb[2]])))
  i <- which.min(vapply(x, f, 0))
  stats::optimize(f, x[c(max(i - 1, 1), min(i + 1, length(x)))])
}
