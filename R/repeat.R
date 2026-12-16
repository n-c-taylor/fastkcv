#' Average metrics over repeated random folds
#'
#' Random folds give metrics that change from one draw to the next, so a
#' difference between two models or designs on one draw may be chance.
#' `kcv_repeat()` draws the folds `R` times, cross-validates each draw with
#' [kcv_run()] from the same prepared factorization, and summarizes each
#' draw with [kcv_metrics()]. The mean of a metric over the draws is a more
#' stable estimate than a single draw, and its standard deviation shows how
#' much one draw can vary.
#'
#' Draw `r` calls `folds()` and then `kcv_run(prepared, folds = , ...)`, so
#' under the same seed the result equals that loop written by hand.
#'
#' @param prepared A `kcv_prepared` object from [kcv_prepare()].
#' @param folds A function with no arguments that returns a fold vector of
#'   length n, such as `function() fold_random(~ x + y, data, k = 10)` or
#'   another fold builder ([fold_random()], [fold_kmeans()]).
#' @param R The number of draws, a single positive integer.
#' @param ... Further arguments to [kcv_run()], such as `y` or `beta`, but
#'   not `return_cov = TRUE`.
#' @return A list with
#'   * `draws`: a data.frame with column `draw` (1 to `R`) followed by the
#'     columns of [kcv_metrics()], one row per draw (per draw and response
#'     for several responses);
#'   * `summary`: a data.frame with columns `metric`, `mean` and `sd` (the
#'     standard deviation over the draws, `NA` for `R = 1`), one row per
#'     column of [kcv_metrics()] except `n`, preceded by `response` for
#'     several responses.
#' @seealso [kcv_metrics()] for the metrics.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897, 0.05)
#' p <- kcv_prepare(log(zinc) ~ 1, ~ x + y, meuse, model = v)
#' set.seed(1)
#' rep10 <- kcv_repeat(p, function() fold_random(~ x + y, meuse, k = 10))
#' rep10$summary
kcv_repeat <- function(prepared, folds, R = 20, ...) {
  if (!is.function(folds)) {
    stop("`folds` must be a function with no arguments that returns a fold ",
      "vector, such as `function() fold_random(~ x + y, data, k = 10)`.",
      call. = FALSE
    )
  }
  check_count(R, "R")
  if (isTRUE(list(...)$return_cov)) {
    stop("`return_cov` is not used by kcv_repeat(): the metrics of each ",
      "draw are overall, without `chi2`.",
      call. = FALSE
    )
  }
  draws <- do.call(rbind, lapply(seq_len(R), function(r) {
    cbind(draw = r, kcv_metrics(kcv_run(prepared, folds = folds(), ...)))
  }))
  metrics <- setdiff(names(draws), c("draw", "response", "n"))
  stat <- function(d) {
    data.frame(
      metric = metrics, mean = vapply(d[metrics], mean, 0),
      sd = vapply(d[metrics], stats::sd, 0), row.names = NULL
    )
  }
  summary <- if (is.null(draws$response)) {
    stat(draws)
  } else {
    do.call(rbind, lapply(split(draws, draws$response), function(d) {
      cbind(response = d$response[1], stat(d))
    }))
  }
  rownames(summary) <- NULL
  list(draws = draws, summary = summary)
}
