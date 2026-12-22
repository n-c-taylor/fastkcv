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
#' Positive parameters in `tune` are searched on the log scale within `lower`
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
#' start values clipped to the bounds. If this fails, the search tries
#' the lower bounds for both parameters.
#'
#' The first trace row records the start model, even outside the bounds.
#' If it can be scored and meets the bounds, the returned error is at
#' most its error. A numerically singular model gets an `NA` score, so
#' the search can continue even if the start model fails. If no model
#' tried within the bounds can be scored, the search stops with an error.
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
#'   `kappa` 0.1 to 5. When tuning the nugget, the search also tries
#'   zero separately unless you supply a lower bound for `nugget`.
#'   A fixed nugget stays at its original ratio.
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
  bounds <- tune_bounds(tune, lower, upper)
  try_zero <- !"nugget" %in% names(lower)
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
  exact <- function(m) tryCatch({
    p <- kcv_factor(inp, m, NULL)
    cv <- if (is.null(scheme$buffer)) {
      run_scheme(p, inp, scheme$fold, NULL, NULL, NULL, FALSE)
    } else {
      run_scheme(p, inp, , NULL, scheme$buffer, NULL, FALSE)
    }
    met <- kcv_metrics(cv)
    data.frame(mse = met$rmse^2, sill_scale = met$msdr, rcond = p$rcond)
  }, fastkcv_numerical = function(e) {
    data.frame(mse = NA_real_, sill_scale = NA_real_, rcond = NA_real_)
  })
  eta <- sum(model$psill[is_nug]) / sum(model$psill[!is_nug])
  initial <- c(start, if (nug) c(nugget = eta))
  feasible <- initial >= bounds[1, ] & initial <= bounds[2, ]
  if (nug && try_zero && eta == 0) feasible["nugget"] <- TRUE

  # A singular start may fail before the first weak-trend warning.
  warned <- FALSE
  warn_once <- function(w) {
    if (warned) invokeRestart("muffleWarning")
    warned <<- TRUE
  }
  first <- withCallingHandlers(exact(model), fastkcv_weak_trend = warn_once)
  trace <- list(data.frame(c(as.list(initial), first)))
  evaluate <- function(x) {
    names(x) <- outer
    m <- tune_model(model, x)
    row <- withCallingHandlers(
      if (nug) {
        tune_nugget(nugget_path(inp, m, NULL, scheme), bounds[, "nugget"],
          eta, try_zero)
      } else {
        exact(m)
      },
      fastkcv_weak_trend = warn_once
    )
    trace[[length(trace) + 1]] <<- data.frame(c(as.list(x), row))
    row$mse
  }
  if (length(outer) == 0) {
    evaluate(numeric(0))
  } else if (length(outer) == 1) {
    search_1d(evaluate, bounds[, outer], start)
  } else {
    lo <- bounds[1, outer]
    hi <- bounds[2, outer]
    seed <- pmin(pmax(start, lo), hi)
    score <- if (!nug && all(feasible)) first$mse else evaluate(seed)
    if (!is.finite(score) && any(seed != lo)) {
      seed <- lo
      score <- evaluate(seed)
    }
    if (is.finite(score)) {
      stats::optim(log(seed), penalized(function(lx) {
        evaluate(pmin(pmax(exp(lx), lo), hi))
      }, score), method = "L-BFGS-B", lower = log(lo), upper = log(hi))
    }
  }
  trace <- do.call(rbind, trace)
  eligible <- is.finite(trace$mse)
  eligible[1] <- eligible[1] && all(feasible)
  if (!any(eligible)) {
    stop("No model tried within the bounds could be cross-validated.",
      call. = FALSE)
  }
  b <- which(eligible)[which.min(trace$mse[eligible])]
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

# Zero is a separate candidate outside the positive log-scale search.
tune_nugget <- function(path, bounds, eta, try_zero) {
  best <- NULL
  score <- function(x) {
    r <- path(x)
    if (is.finite(r$rmse) && (is.null(best) || r$rmse < best$rmse)) {
      best <<- r
    }
    r$rmse^2
  }
  if (try_zero) score(0)
  search_1d(score, bounds, eta)
  if (is.null(best)) {
    return(data.frame(nugget = NA_real_, mse = NA_real_,
      sill_scale = NA_real_, rcond = NA_real_))
  }
  data.frame(nugget = best$nugget, mse = best$rmse^2,
    sill_scale = best$sill_scale, rcond = best$rcond)
}

# Give the optimizer a finite value worse than its seed on failure.
# The trace keeps the actual score, never the penalty.
penalized <- function(f, seed) {
  penalty <- min(.Machine$double.xmax, seed + max(1, abs(seed)))
  function(x) {
    value <- f(x)
    if (is.finite(value)) value else penalty
  }
}

# Refine the best finite grid point between its neighbors on the log scale.
search_1d <- function(f, bounds, start) {
  lo <- bounds[1]
  hi <- bounds[2]
  # Distinct ratios can round to the same log value at a boundary.
  grid <- seq(log(lo), log(hi), length.out = 5)
  x <- sort(unique(c(grid, log(start[start > lo & start < hi]))))
  evaluate <- function(lx) {
    if (lx <= log(lo)) return(f(lo))
    if (lx >= log(hi)) return(f(hi))
    f(exp(lx))
  }
  scores <- vapply(x, evaluate, 0)
  scores[!is.finite(scores)] <- NA_real_
  i <- which.min(scores)
  if (!length(i) || length(x) == 1) return(NULL)
  interval <- x[c(max(i - 1, 1), min(i + 1, length(x)))]
  stats::optimize(penalized(evaluate, scores[i]), interval)
}
