#' Summary statistics of a cross-validation
#'
#' Summarizes the output of [fastkcv()], [kcv_run()] or [kcv_cov()] (or of
#' [gstat::krige.cv()], which has the same columns), overall or per fold,
#' to compare variogram models or fold designs on the same data. The
#' columns say how close the predictions are (`rmse`, `mae`, `bias`,
#' `cor2`), whether the kriging variances match the errors (z-scores,
#' `msdr`, interval coverage), and how good the predictive distribution
#' is as a whole (`crps`, `log_score`, interval scores: proper scores,
#' whose expected value is best for the true distribution; lower is
#' better).
#'
#' With residuals \eqn{e_i} (observed minus predicted), kriging variances
#' \eqn{\sigma_i^2} and z-scores \eqn{z_i = e_i / \sigma_i}:
#'
#' * `rmse`: \eqn{\sqrt{\mathrm{mean}(e_i^2)}};
#' * `mae`: \eqn{\mathrm{mean}(|e_i|)};
#' * `bias`: \eqn{\mathrm{mean}(e_i)} (positive when the predictions are too
#'   low on average);
#' * `mean_z`, `var_z`: mean and variance of the z-scores, ideally close to 0
#'   and 1. `var_z` uses the \eqn{n - 1} denominator of [stats::var()], so it
#'   is `NA` for a fold with a single observation;
#' * `coverage_<100 L>` for each `level` \eqn{L}: the proportion of
#'   observations inside the Gaussian prediction interval
#'   \eqn{\hat y_i \pm q \sigma_i}, \eqn{q} = `qnorm((1 + L) / 2)`, i.e.
#'   with \eqn{|z_i| \le q}. Well-calibrated variances give coverage close to
#'   \eqn{L}. The default levels 50, 80, 90 and 95% probe both the center and
#'   the tails of the predictive distribution;
#' * `interval_score_<100 L>` for each `level` \eqn{L}: the mean interval
#'   score of the same intervals (Gneiting and Raftery 2007), their width
#'   plus \eqn{2 / (1 - L)} times the distance from the observation to the
#'   interval when it falls outside,
#'   \eqn{\mathrm{mean}(2 q \sigma_i + \frac{2}{1 - L}
#'   \max(|e_i| - q \sigma_i, 0))}. It is in the units of the response;
#'   lower is better. Unlike coverage, it rewards narrow intervals;
#' * `msdr`: the mean squared deviation ratio \eqn{\mathrm{mean}(z_i^2)},
#'   ideally close to 1. Unlike `var_z`, it does not center the z-scores and
#'   divides by \eqn{n}. Rescaling the sill by `msdr` ([kcv_rescale()],
#'   [scale_vgm()]) makes it exactly 1;
#' * `crps`: the mean continuous ranked probability score of the Gaussian
#'   predictive distributions,
#'   \eqn{\mathrm{mean}(\sigma_i [z_i (2 \Phi(z_i) - 1) + 2 \phi(z_i) -
#'   1 / \sqrt{\pi}])}, with \eqn{\Phi} and \eqn{\phi} the standard normal
#'   distribution and density. It is in the units of the response; lower is
#'   better;
#' * `log_score`: the mean negative log density of the residuals,
#'   \eqn{\mathrm{mean}(\log(2 \pi \sigma_i^2) / 2 + z_i^2 / 2)}; lower is
#'   better. It penalizes variances that are too small more than `crps`
#'   does;
#' * `cor2`: the squared correlation of the observed and predicted values,
#'   `NA` when either is constant or for a fold with a single observation.
#'
#' The z-scores are recomputed from the `residual` and `var1.var` columns,
#' the predicted values as `observed - residual`.
#'
#' With `by_fold = TRUE` and the attribute `cv_cov` of `return_cov = TRUE`
#' ([fastkcv()], [kcv_run()]), two more columns test each fold as a whole:
#'
#' * `chi2`: \eqn{e_I' V_I^{-1} e_I}, with \eqn{e_I} the residuals of fold
#'   \eqn{I} and \eqn{V_I} their covariance matrix from `cv_cov`. Under the
#'   model it follows a chi-square distribution with \eqn{m = |I|} degrees of
#'   freedom, so `chi2 / n` is ideally close to 1. Unlike `msdr`, it accounts
#'   for the correlation of the residuals within the fold;
#' * `chi2_p`: the upper-tail p-value `pchisq(chi2, n, lower.tail = FALSE)`.
#'
#' The matrices are matched to the rows by position, so rows reordered or
#' subset after the cross-validation give an error.
#'
#' The folds are not independent of each other (each fold's residuals
#' depend on the observations of the other folds), so the p-values of
#' different folds are not independent tests: a combined test over the folds
#' (such as summing `chi2`) does not follow a chi-square distribution. With
#' several responses the columns are given per response, and not when
#' `by_response = FALSE` pools them.
#'
#' @references Gneiting, T. and Raftery, A. E. (2007). Strictly proper
#'   scoring rules, prediction, and estimation. *Journal of the American
#'   Statistical Association*, 102(477), 359--378.
#'   \doi{10.1198/016214506000001437}
#'
#' @param x Output of [fastkcv()], [kcv_run()] or [kcv_cov()]: a
#'   data.frame, an `sf` object or an `sp` `SpatialPointsDataFrame`, with
#'   columns `observed`, `residual` and `var1.var` (and `fold` when
#'   `by_fold = TRUE`).
#' @param by_fold If `TRUE`, one row per fold (in `sort(unique(fold))` order)
#'   instead of one overall row.
#' @param level Nominal coverage levels of the prediction intervals, in
#'   (0, 1).
#' @param by_response If `TRUE` (the default) and `x` has a `response`
#'   column (the output of a cross-validation of several responses), one row
#'   per response (in the order of its levels), or per response and fold
#'   with `by_fold = TRUE`. `FALSE` pools the responses. Ignored without a
#'   `response` column.
#' @return A data.frame with columns `n`, `rmse`, `mae`, `bias`, `mean_z`,
#'   `var_z`, one `coverage_*` and then one `interval_score_*` column per
#'   level, `msdr`, `crps`, `log_score` and `cor2`, preceded by `fold` when
#'   `by_fold = TRUE`, and by `response` for several responses. With
#'   `by_fold = TRUE` and the attribute `cv_cov`, followed by `chi2` and
#'   `chi2_p`.
#' @seealso [fastkcv()], [fold_blocks()] and the other fold builders;
#'   [kcv_rescale()] to calibrate the sill with `msdr`.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897, 0.05)
#' cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
#' kcv_metrics(cv)
#'
#' cv5 <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v,
#'   folds = fold_blocks(~ x + y, meuse, blocks = 2))
#' kcv_metrics(cv5, by_fold = TRUE)
kcv_metrics <- function(x, by_fold = FALSE,
                        level = c(0.5, 0.8, 0.9, 0.95), by_response = TRUE) {
  cv_cov <- attr(x, "cv_cov")
  if (inherits(x, "sf")) {
    x <- sf::st_drop_geometry(x)
  } else if (inherits(x, "Spatial")) {
    if (!methods::.hasSlot(x, "data")) {
      stop("`x` must have an attribute table (a Spatial*DataFrame).",
        call. = FALSE
      )
    }
    x <- x@data
  }
  if (!is.data.frame(x)) {
    stop("`x` must be the output of fastkcv(), kcv_run() or kcv_cov(): a ",
      "data.frame, sf or sp object.",
      call. = FALSE
    )
  }
  if (!is.logical(by_fold) || length(by_fold) != 1 || is.na(by_fold)) {
    stop("`by_fold` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(by_response) || length(by_response) != 1 ||
    is.na(by_response)) {
    stop("`by_response` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) == 0 || anyNA(level) ||
    any(level <= 0 | level >= 1) || anyDuplicated(level)) {
    stop("`level` must be a numeric vector of distinct levels strictly ",
      "between 0 and 1.",
      call. = FALSE
    )
  }
  need <- c("observed", "residual", "var1.var", if (by_fold) "fold")
  missing_cols <- setdiff(need, names(x))
  if (length(missing_cols) > 0) {
    stop("`x` lacks column(s) ", paste0("`", missing_cols, "`", collapse = ", "),
      "; it should be the output of fastkcv(), kcv_run() or kcv_cov().",
      call. = FALSE
    )
  }
  o <- x$observed
  e <- x$residual
  v <- x$var1.var
  if (!is.numeric(o) || !is.numeric(e) || !is.numeric(v)) {
    stop("Columns `observed`, `residual` and `var1.var` must be numeric.",
      call. = FALSE
    )
  }
  multi <- "response" %in% names(x)
  # Pooled responses have T m residuals per fold against one m x m matrix.
  if (!by_fold || (multi && !by_response)) cv_cov <- NULL
  if (!is.null(cv_cov) && !identical(e, attr(cv_cov, "residual"))) {
    stop("Rows of `x` were reordered or subset after cross-validation; ",
      "compute the metrics on the unmodified output.",
      call. = FALSE
    )
  }
  q <- stats::qnorm((1 + level) / 2)
  lev_names <- format(100 * level, trim = TRUE, drop0trailing = TRUE)

  # One row of statistics, in the column order set in one() below.
  summarize <- function(o, e, v) {
    s <- sqrt(v)
    z <- e / s
    c(
      length(e), sqrt(mean(e^2)), mean(abs(e)), mean(e), mean(z),
      if (length(z) > 1) stats::var(z) else NA_real_,
      vapply(q, function(qj) mean(abs(e) <= qj * s), 0),
      2 * q * mean(s) + 2 / (1 - level) *
        vapply(q, function(qj) mean(pmax(abs(e) - qj * s, 0)), 0),
      mean(z^2),
      mean(s * (z * (2 * stats::pnorm(z) - 1) + 2 * stats::dnorm(z) -
        1 / sqrt(pi))),
      mean(log(2 * pi * v) / 2 + z^2 / 2),
      # cor() warns and gives NA for a constant vector or a single point.
      suppressWarnings(stats::cor(o, o - e))^2
    )
  }

  one <- function(i) {
    if (!by_fold) {
      rows <- matrix(summarize(o[i], e[i], v[i]), 1)
      folds <- NULL
    } else {
      fold <- x$fold[i]
      folds <- sort(unique(fold))
      # One split() for all folds; a `fold == f` scan per fold is O(n^2).
      idx <- unname(split(i, match(fold, folds)))
      rows <- t(vapply(idx, function(j) summarize(o[j], e[j], v[j]),
        numeric(10 + 2 * length(q))))
    }
    colnames(rows) <- c("n", "rmse", "mae", "bias", "mean_z", "var_z",
      paste0("coverage_", lev_names), paste0("interval_score_", lev_names),
      "msdr", "crps", "log_score", "cor2")
    out <- as.data.frame(rows)
    out$n <- as.integer(out$n)
    if (!is.null(cv_cov)) {
      # cv_cov is in sorted fold order, rows in observation order, as `idx`.
      out$chi2 <- vapply(seq_along(idx), function(k) {
        sum(backsolve(chol(cv_cov[[k]]), e[idx[[k]]], transpose = TRUE)^2)
      }, 0)
      out$chi2_p <- stats::pchisq(out$chi2, out$n, lower.tail = FALSE)
    }
    if (is.null(folds)) out else cbind(fold = folds, out)
  }

  if (!by_response || !multi) {
    return(one(seq_along(e)))
  }
  resp <- x$response
  lev <- if (is.factor(resp)) levels(resp) else sort(unique(resp))
  lev <- lev[lev %in% resp]
  parts <- lapply(lev, function(r) {
    out <- one(which(resp == r))
    cbind(response = rep(r, nrow(out)), out)
  })
  out <- do.call(rbind, parts)
  if (is.factor(resp)) out$response <- factor(out$response, levels = lev)
  rownames(out) <- NULL
  out
}
