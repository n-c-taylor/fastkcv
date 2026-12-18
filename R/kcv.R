#' Fast exact cross-validation for global kriging
#'
#' A drop-in companion to [gstat::krige.cv()] for global kriging (every
#' observation in the kriging neighborhood). Instead of refitting the kriging
#' system once per fold, `fastkcv()` factorizes the covariance matrix once and
#' obtains every fold's predictions and variances from it. Results match
#' `krige.cv()` to numerical precision; when the covariance matrix is so
#' ill-conditioned that this precision is lost (in both packages), a
#' warning says so (see "Ill-conditioned covariance matrices").
#'
#' Ordinary kriging (`formula = z ~ 1`) and universal kriging (`z ~ x + y`,
#' external drift, ...) re-estimate the trend by generalized least squares in
#' each fold, as gstat does. Simple kriging is used when `beta` is supplied.
#'
#' @param formula Formula defining the response and the trend, e.g.
#'   `log(zinc) ~ 1` or `log(zinc) ~ sqrt(dist)`. A matrix response, such
#'   as `cbind(log(zinc), log(copper)) ~ 1` or a matrix column of `data`,
#'   cross-validates each column with the same model, trend and folds; see
#'   "Several responses" below. Offsets (`offset()` terms) are not
#'   supported: subtract the offset from the response instead.
#' @param locations A formula giving the coordinates (e.g. `~x + y`) when
#'   `data` is a data.frame, or an `sf` object or `sp` `Spatial*DataFrame`
#'   holding both the locations and the variables (then `data` is not used).
#'   Coordinates must be projected (planar, in the units of the variogram
#'   range): `sf` and `sp` objects with a geographic CRS are refused, while
#'   data.frame coordinates and objects without a CRS are used as given.
#' @param data A data.frame, when `locations` is a formula.
#' @param model A `gstat` variogram model ([gstat::vgm()]) with fixed
#'   parameters. Supported: `Nug`, `Exp`, `Sph`, `Gau`, `Mat`, `Ste`, `Cir`,
#'   `Pen`, `Bes`, `Wav`, `Hol` and nested sums of them, with optional 2D
#'   geometric anisotropy.
#' @param nfold As in [gstat::krige.cv()]: missing or `nrow(data)` for
#'   leave-one-out; a single integer `k < n` for random k-fold assignment
#'   (drawn exactly as `krige.cv()` does, so the same seed gives the same
#'   folds); or a vector of length `n` of fold identifiers.
#' @param folds Optional vector of length `n` of fold identifiers, as an
#'   alternative to a vector `nfold`. Giving both `nfold` and `folds` is an
#'   error.
#' @param beta Optional trend coefficients; if given, simple kriging with this
#'   known trend is used. A vector of length p (the number of trend
#'   coefficients) is shared by all responses; with several responses, a
#'   p x T matrix gives one column of coefficients per response.
#' @param buffer Optional radius for buffered leave-one-out, in coordinate
#'   units (\eqn{\ge 0}). Each observation is predicted from the observations
#'   farther than `buffer` from it; see "Buffered leave-one-out" below.
#'   Cannot be combined with `nfold` or `folds`.
#' @param targets Optional, with `buffer`: the observations to predict, as
#'   row numbers or a logical vector of length `n`. The hold-out sets are
#'   still formed from all observations. Useful to estimate buffered
#'   leave-one-out statistics from a sample of points when the radius is
#'   large. By default every observation is predicted.
#' @param return_cov If `TRUE`, also return the covariance matrix of the
#'   cross-validation residuals within each fold, \eqn{Q_{II}^{-1}} (see
#'   [kcv_cov()]), as attribute `cv_cov`: a list with one
#'   \eqn{m \times m} matrix per fold, in the order of the sorted fold
#'   identifiers and named by them, with rows and columns in increasing row
#'   order of the fold's observations. Its diagonal is `var1.var`. The
#'   matrices do not depend on the response, so several responses share
#'   them. They take \eqn{8 m^2} bytes per fold, checked against the
#'   `fastkcv.max_gb` budget left after the factorization. Not available
#'   with `buffer`.
#' @param ... Accepted for compatibility with `krige.cv()`: `verbose` and
#'   `debug.level` are ignored. Local-neighborhood or block arguments
#'   (`nmax`, `nmin`, `maxdist`, `block`) are not supported and raise an error.
#'
#' @return An object of the same kind as the input (a data.frame with the
#'   coordinate columns appended, an `sf` object, or an `sp`
#'   `SpatialPointsDataFrame`) with columns `var1.pred`, `var1.var`,
#'   `observed`, `residual` (observed minus predicted), `zscore` (residual
#'   divided by the kriging standard error) and `fold`, as in `krige.cv()`.
#'   With `buffer`, `fold` is the row number (each observation is its own
#'   hold-out set) and a column `n_heldout` gives the number of observations
#'   held out for it, itself included; with `targets`, only the target rows
#'   are returned, in increasing row order. With a matrix response, the
#'   results of the responses are stacked (all rows of the first response,
#'   then the second, ...) and a factor column `response`, after `fold`
#'   (and `n_heldout`), names the response of each row.
#'
#' @section Several responses:
#' The kriging weights depend only on the locations, the variogram model,
#' the trend and the folds, not on the observed values. A matrix response
#' with T columns is therefore cross-validated from one factorization: each
#' additional response costs a few matrix products (no further
#' factorization), and in buffered leave-one-out the hold-out sets and their
#' factorizations are shared too. Typical uses are many simulated fields,
#' several variables or time slices observed at the same locations, or
#' bootstrap replicates. [kcv_run()] with `y` cross-validates new responses
#' from an existing prepared object.
#'
#' A response with one column (such as `scale(z) ~ 1`, or a one-column
#' matrix column) is a single response, as in [stats::model.response()],
#' unless the left-hand side is an explicit `cbind()`.
#'
#' Every response is predicted at every location, so a missing or
#' non-finite value in any column is an error. Response names come from
#' the column names, else from the arguments of `cbind()`, else they are
#' `"1"`, `"2"`, .... Each response's rows are the output of the
#' single-response call, up to rounding in the last bits (with several
#' columns the BLAS uses matrix-matrix products). [kcv_metrics()]
#' summarizes each response separately. The output holds about
#' \eqn{10 n} numbers per response; several responses are checked against
#' the `fastkcv.max_gb` budget (see [kcv_cov()]) left after the
#' factorization, and the error message gives a batch size that fits.
#'
#' @section Buffered leave-one-out:
#' With `buffer = r`, observation \eqn{i} is held out together with every
#' observation within Euclidean distance \eqn{r} of it (distance
#' \eqn{\le r}, computed on the coordinates as given, without any variogram
#' anisotropy), and only \eqn{i} is predicted and reported. The scores then
#' describe prediction at least \eqn{r} away from the data rather than at
#' the spacing of the sample, which is what ordinary leave-one-out measures.
#' `buffer = 0` gives ordinary leave-one-out exactly.
#'
#' Each point is a separate kriging problem with a hold-out set of size
#' \eqn{m}, solved from the same factorization: its block of the matrix
#' \eqn{Q} (see [kcv_cov()]) is formed either per point (about
#' \eqn{m^2 n} operations and \eqn{8 m n} bytes) or from a cache of the
#' entries for all pairs of points within \eqn{2r} (12 bytes per pair, used
#' only if it fits in the `fastkcv.max_gb` budget), whichever needs fewer
#' operations, and then Cholesky factorized (\eqn{m^3 / 3} operations).
#' The hold-out sets take 4 bytes per member. If the budget left after the
#' factorization cannot hold the hold-out sets with either way of forming
#' the blocks, the run stops with an error.
#' Since \eqn{m} grows with the area of the buffer, large radii are
#' expensive at large \eqn{n}; `targets` restricts the predictions to a
#' sample of points, at a proportional saving. These many small matrix
#' operations do not gain from a multithreaded BLAS; with OpenBLAS, one
#' thread (`OPENBLAS_NUM_THREADS=1`, set before starting R) can be faster.
#'
#' An error names the first point that cannot be predicted: a buffer that
#' holds out every observation, or (universal kriging) one that removes all
#' observations that identify the trend, for example every observation of
#' one level of a factor.
#'
#' @section Performance:
#' Almost all of the time goes into one dense Cholesky factorization and
#' triangular inverse, done by R's BLAS and LAPACK libraries, so an optimized
#' BLAS (OpenBLAS, Intel MKL, Apple's Accelerate) makes `fastkcv()` many times
#' faster than the reference BLAS. Timings, how to switch the BLAS, thread
#' settings, the cost of few large folds, and comparisons with other
#' packages are in `vignette("fastkcv")`; memory requirements are in
#' [kcv_cov()]. To cross-validate several fold schemes or radii from one
#' factorization, use [kcv_prepare()] and [kcv_run()].
#'
#' @section Ill-conditioned covariance matrices:
#' The factorization also estimates the reciprocal condition number of the
#' covariance matrix (LAPACK routine `dpocon`, in the 1-norm), shown by printing a
#' [kcv_prepare()] object. Predictions and variances have a relative error
#' of up to about \eqn{\epsilon / \mathrm{rcond}}, with \eqn{\epsilon
#' \approx 2.2 \times 10^{-16}} the machine precision, and `krige.cv()`
#' degrades in the same way. Below `getOption("fastkcv.rcond_warn", 1e-13)`
#' a warning is given: against a quadruple-precision computation, the
#' largest error in `var1.pred` was at most \eqn{1.2 \times 10^{-5}} of
#' the leave-one-out RMSE above that threshold and reached
#' \eqn{10^{-3}} just below it. Such matrices typically come from a
#' Gaussian (or another very smooth) model without a nugget, or from nearly
#' coincident locations; a small nugget usually restores the accuracy.
#' A fold or buffer of more than one observation whose removal leaves the
#' trend barely identifiable loses accuracy even when the covariance matrix
#' is well conditioned, so it gets its own warning when the identifiability
#' criterion of [kcv_cov()] ("Trend checks") is below \eqn{10^{-9}}: the
#' error in `var1.pred` stayed below \eqn{10^{-4}} of the leave-one-out RMSE
#' above that value and reached twice the RMSE near the cutoff
#' \eqn{10^{-12}}.
#'
#' @section Cross-validation error of a fitted model:
#' Every fold uses `model` as given: the variogram is treated as known and
#' is not refitted without the held-out observations. When it was fitted
#' to the same data (by [gstat::fit.variogram()] or [kcv_tune()]), the
#' held-out observations helped choose it, so the cross-validation error
#' is optimistic as an estimate of the error of fitting and kriging at new
#' locations.
#' @export
#' @examples
#' library(sp)
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897, 0.05)
#' cv <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v)
#' head(cv)
#' sqrt(mean(cv$residual^2))
#'
#' # Buffered leave-one-out: neighbors within 300 m are held out too.
#' cv_buf <- fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v, buffer = 300)
#' summary(cv_buf$n_heldout)
#' kcv_metrics(cv_buf)
#'
#' # The same statistics from a sample of 50 points.
#' set.seed(1)
#' kcv_metrics(fastkcv(log(zinc) ~ 1, ~ x + y, meuse, model = v, buffer = 300,
#'   targets = sample(nrow(meuse), 50)))
#'
#' # Several responses with the same model, trend and folds.
#' cv3 <- fastkcv(cbind(log(zinc), log(copper), log(lead)) ~ 1, ~ x + y, meuse,
#'   model = v, nfold = 5)
#' kcv_metrics(cv3)
fastkcv <- function(formula, locations, data, model, nfold, folds = NULL,
                    beta = NULL, buffer = NULL, targets = NULL,
                    return_cov = FALSE, ...) {
  inp <- kcv_inputs(formula, locations, data, model, beta, ...)
  # run_scheme() checks the fold and buffer arguments before it first uses
  # its argument `p`. R evaluates arguments lazily, so kcv_factor() (the
  # O(n^3) factorization and its memory check) runs only after those checks
  # pass and a bad argument fails fast. Do not force `p` earlier.
  run_scheme(kcv_factor(inp$inp, inp$model, beta), inp$inp, nfold, folds,
    buffer, targets, return_cov)
}

#' Factorize once, cross-validate many times
#'
#' `kcv_prepare()` does the expensive part of [fastkcv()] (building and
#' factorizing the covariance matrix, which depends only on the locations,
#' the variogram model and the trend) and returns it as an object.
#' `kcv_run()` then computes the cross-validation for one fold scheme from
#' it, at a fraction of the cost. Use them whenever the same data and model
#' are cross-validated more than once: several fold designs, buffer radii,
#' random fold draws ([kcv_repeat()]) or new responses at the same
#' locations. `fastkcv(...)` is equivalent to
#' `kcv_run(kcv_prepare(...), ...)`.
#'
#' The prepared object holds an \eqn{n \times n} matrix (\eqn{8 n^2} bytes)
#' and can be saved with [saveRDS()].
#'
#' `kcv_run(prepared, y = )` cross-validates new responses at the same
#' locations, with the trend matrix and model stored in `prepared`, without
#' another factorization: for example, many fields simulated at the
#' observation locations. See "Several responses" in [fastkcv()].
#'
#' @inheritParams fastkcv
#' @param ... As in [fastkcv()].
#' @return `kcv_prepare()`: a `kcv_prepared` object. `kcv_run()`: the same
#'   output as [fastkcv()] (as [kcv_cov()], without coordinates, for an
#'   object from [kcv_cov_prepare()]).
#' @seealso [kcv_cov_prepare()] for a precomputed covariance matrix;
#'   `vignette("fastkcv")` for timings.
#' @export
#' @examples
#' data(meuse, package = "sp")
#' v <- gstat::vgm(0.59, "Sph", 897, 0.05)
#' p <- kcv_prepare(log(zinc) ~ sqrt(dist), ~ x + y, meuse, model = v)
#' p
#' loo <- kcv_run(p)
#' set.seed(1)
#' rmse_10fold <- replicate(5, sqrt(mean(kcv_run(p, nfold = 10)$residual^2)))
#' rmse_10fold
#' # Buffered leave-one-out at several radii from the same factorization.
#' sapply(c(0, 200, 400), function(r) kcv_metrics(kcv_run(p, buffer = r))$rmse)
#'
#' # New responses at the same locations: here 20 random permutations of
#' # the observations, cross-validated from the same factorization.
#' set.seed(2)
#' perm <- replicate(20, sample(log(meuse$zinc)))
#' cv_perm <- kcv_run(p, nfold = 10, y = perm)
#' summary(kcv_metrics(cv_perm)$rmse)
kcv_prepare <- function(formula, locations, data, model, beta = NULL, ...) {
  inp <- kcv_inputs(formula, locations, data, model, beta, ...)
  kcv_factor(inp$inp, inp$model, beta)
}

#' @rdname kcv_prepare
#' @param prepared A `kcv_prepared` object from `kcv_prepare()` or
#'   [kcv_cov_prepare()].
#' @param y New responses, replacing those of the data given to
#'   `kcv_prepare()` (required for an object from [kcv_cov_prepare()], which
#'   holds none): a numeric vector of length n (output as from a single
#'   response) or an n x T matrix (T responses, output with a `response`
#'   column), with rows in the order of that data. The locations, trend
#'   covariates and model are those of `prepared`. Missing or non-finite
#'   values are an error.
#' @param beta Optional, for a `prepared` object made for simple kriging
#'   (with `beta`): new trend coefficients, a vector of length p or a p x T
#'   matrix as in [fastkcv()]. The factorization of simple kriging does not
#'   depend on them.
#' @export
kcv_run <- function(prepared, nfold, folds = NULL, buffer = NULL,
                    targets = NULL, y = NULL, beta = NULL,
                    return_cov = FALSE) {
  check_prepared(prepared)
  if (!is.null(prepared$inp)) {
    inp <- prepared$inp
    if (!is.null(y)) inp <- new_responses(inp, y)
  } else {
    if (is.null(y)) {
      stop("`prepared` was made by kcv_cov_prepare() and holds no ",
        "responses; pass them as `y`.",
        call. = FALSE
      )
    }
    if (!is.null(buffer) || !is.null(targets)) {
      stop("`buffer` and `targets` need coordinates, which a prepared ",
        "object from kcv_cov_prepare() does not have.",
        call. = FALSE
      )
    }
    inp <- cov_inputs(length(prepared$qdiag), y)
  }
  prepared <- use_beta(prepared, beta, ncol(inp$y))
  run_scheme(prepared, inp, nfold, folds, buffer, targets, return_cov)
}

# Replaces the responses of the parsed inputs `inp` by `y` (kcv_run(y = )):
# a vector of length n (one response) or an n x T matrix (T responses).
new_responses <- function(inp, y) {
  n <- nrow(inp$y)
  if (!is.numeric(y) || (!is.null(dim(y)) && length(dim(y)) != 2) ||
    NROW(y) != n) {
    stop(
      "`y` must be a numeric vector of length n = ", n, " or a matrix with ",
      "n rows (one per observation of the prepared data, in the same order).",
      call. = FALSE
    )
  }
  inp$multi <- is.matrix(y)
  if (inp$multi) {
    nm <- colnames(y)
    if (is.null(nm) || any(is.na(nm) | nm == "")) {
      nm <- as.character(seq_len(ncol(y)))
    }
    inp$y <- check_responses(y, nm, "`y`")
  } else {
    inp$y <- check_responses(as.vector(y), what = "`y`")
  }
  inp
}

# Parsed inputs for responses `y` without locations (kcv_cov()).
cov_inputs <- function(n, y) {
  new_responses(list(y = matrix(0, n, 0), kind = "none"), y)
}

# One fold scheme (or buffered leave-one-out) from a prepared factorization
# `p`, which is first used after the arguments are checked. `nfold` may be
# missing, as in fastkcv().
run_scheme <- function(p, inp, nfold, folds, buffer, targets, return_cov) {
  n <- nrow(inp$y)
  if (!isTRUE(return_cov) && !isFALSE(return_cov)) {
    stop("`return_cov` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(buffer) || !is.null(targets)) {
    targets <- check_buffer_args(buffer, missing(nfold), folds, targets, n)
    if (return_cov) {
      stop("`return_cov` cannot be combined with `buffer`: buffered ",
        "leave-one-out predicts one point per hold-out set.",
        call. = FALSE
      )
    }
    budget <- check_run_memory(n, ncol(inp$y), if (is.null(targets)) n else
      length(targets))
    return(build_output(inp,
      run_buffer_prepared(p, inp$y, buffer, targets, budget = budget)))
  }
  # A missing `nfold` stays missing inside resolve_folds().
  fold <- resolve_folds(nfold, folds, n)
  # kcv_cov() input: the user's C is in memory next to the factor.
  matrices <- if (inp$kind == "none") 2 else 1
  cov_bytes <- if (return_cov) check_cov_memory(fold, n, matrices) else 0
  check_run_memory(n, ncol(inp$y), n, reserved = cov_bytes,
    workspace = fold_workspace(fold, n), matrices = matrices)
  res <- run_prepared(p, inp$y, fold, return_cov)
  out <- build_output(inp, res)
  # The residuals let kcv_metrics() detect reordered or subset rows.
  if (return_cov) {
    attr(out, "cv_cov") <- structure(res$cov, residual = out$residual)
  }
  out
}

# The m x m matrices of `return_cov` (8 m^2 bytes per fold) must fit in the
# budget left after `matrices` n x n matrices. Returns their size in bytes.
check_cov_memory <- function(fold, n, matrices) {
  # shortcut: R's per-matrix overhead is not counted (about 15 MB for
  # leave-one-out at n = 65535); count it if budgets that tight matter.
  bytes <- 8 * sum(as.double(tabulate(match(fold, unique(fold))))^2)
  if (bytes > budget_after_factor(n, matrices)) {
    stop(
      "`return_cov = TRUE` needs about ", format(signif(bytes / 1e9, 2)),
      " GB for the fold covariance matrices, more than the memory budget ",
      "of ", format(memory_budget_gb()), " GB leaves after the n x n ",
      "matrices. Use more, smaller folds, or raise the budget with ",
      "options(fastkcv.max_gb = ).",
      call. = FALSE
    )
  }
  invisible(bytes)
}

# Checks the buffered leave-one-out arguments; returns the target rows.
check_buffer_args <- function(buffer, nfold_missing, folds, targets, n) {
  if (is.null(buffer)) {
    stop("`targets` can only be used with `buffer` (buffered ",
      "leave-one-out); use `buffer = 0` for plain leave-one-out.",
      call. = FALSE
    )
  }
  check_buffer(buffer)
  if (!nfold_missing || !is.null(folds)) {
    stop("`buffer` (buffered leave-one-out) cannot be combined with ",
      "`nfold` or `folds`.",
      call. = FALSE
    )
  }
  resolve_targets(targets, n)
}

# Argument checks and input parsing shared by fastkcv() and kcv_prepare().
kcv_inputs <- function(formula, locations, data, model, beta, ...) {
  check_dots(...)

  # krige.cv(formula, <sf/sp>, model) passes the model in third position;
  # accept that too.
  if (!inherits(locations, "formula") && missing(model) && !missing(data) &&
    inherits(data, "variogramModel")) {
    model <- data
  }
  if (missing(model)) {
    stop("`model` (a gstat variogram model) is required.", call. = FALSE)
  }
  if (inherits(locations, "formula") && missing(data)) {
    stop("When `locations` is a formula, `data` must be supplied.",
      call. = FALSE
    )
  }
  validate_model(model)
  inp <- parse_inputs(formula, locations, if (missing(data)) NULL else data)
  check_beta(beta, inp$F, ncol(inp$y))
  if (is.null(beta)) {
    trend_vars <- all.vars(stats::delete.response(stats::terms(formula)))
    check_trend_rank(inp$F, any(trend_vars %in% inp$coord_names))
  }
  list(inp = inp, model = model)
}

# Builds the covariance directly in the factorization buffer (one n x n
# matrix) and factorizes it.
kcv_factor <- function(inp, model, beta) {
  n <- nrow(inp$y)
  check_memory(n, matrices = 1)
  F <- inp$F
  U <- trend_basis(F, beta)
  res <- do.call(prepare_model_cpp, c(
    list(inp$coords), model_cpp_args(model),
    list(F = if (is.null(beta)) U else F, simple = !is.null(beta))
  ))
  new_prepared(res, F, U, beta, inp = inp, matrices = 1)
}

# Fold vector from fastkcv()'s `nfold` / `folds` arguments.
resolve_folds <- function(nfold, folds, n) {
  if (!is.null(folds) && !missing(nfold)) {
    stop("Give either `nfold` or `folds`, not both.", call. = FALSE)
  }
  if (!is.null(folds)) {
    check_engine_folds(folds, n)
    folds
  } else if (missing(nfold)) {
    seq_len(n)
  } else {
    resolve_nfold(nfold, n)
  }
}

# Mirrors krige.cv()'s interpretation of `nfold`.
resolve_nfold <- function(nfold, n) {
  if (length(nfold) == n) {
    if (anyNA(nfold)) {
      stop("`nfold` must not contain missing values.", call. = FALSE)
    }
    return(nfold)
  }
  if (length(nfold) != 1 || !is.numeric(nfold) || is.na(nfold) || nfold < 1 ||
    nfold != round(nfold)) {
    stop(
      "`nfold` must be a single positive integer or a vector of fold ids of ",
      "length n = ", n, ".",
      call. = FALSE
    )
  }
  draw_folds(nfold, n)
}

# Random fold assignment exactly as krige.cv(nfold = k) draws it:
# sample(k, n, replace = TRUE) for k < n (fold sizes vary and a fold may be
# empty), leave-one-out for k >= n. Shared by fastkcv() and fold_random(), so
# that the same seed gives the same folds in fastkcv and gstat.
draw_folds <- function(k, n) {
  if (k < n) sample(k, n, replace = TRUE) else seq_len(n)
}

check_dots <- function(...) {
  dots <- names(list(...))
  if (...length() > 0 && (is.null(dots) || any(dots == ""))) {
    stop("Unexpected unnamed argument(s) in `...`.", call. = FALSE)
  }
  local_args <- intersect(dots, c("nmax", "nmin", "maxdist", "block"))
  if (length(local_args) > 0) {
    stop(
      "Argument(s) ", paste0("`", local_args, "`", collapse = ", "),
      " are not supported. fastkcv performs global kriging (every ",
      "observation in the neighborhood) with point support; local ",
      "neighborhoods and block kriging change the kriging system for each ",
      "prediction, so the single-factorization shortcut does not apply. ",
      "Use gstat::krige.cv() for those.",
      call. = FALSE
    )
  }
  unknown <- setdiff(dots, c("verbose", "debug.level"))
  if (length(unknown) > 0) {
    stop("Unknown argument(s): ", paste0("`", unknown, "`", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Output in the format of krige.cv(). With a matrix response (`inp$multi`),
# one block per response, stacked in column order, with a factor column
# `response`.
build_output <- function(inp, res) {
  rows <- res$rows
  y <- if (is.null(rows)) inp$y else inp$y[rows, , drop = FALSE]
  n_resp <- ncol(y)
  observed <- as.vector(y)
  pred <- as.vector(res$pred)
  var <- rep(res$var, n_resp)
  residual <- observed - pred
  out <- data.frame(
    var1.pred = pred,
    var1.var = var,
    observed = observed,
    residual = residual,
    zscore = residual / sqrt(var),
    fold = rep(res$folds, n_resp)
  )
  if (!is.null(res$n_heldout)) {
    out$n_heldout <- rep(res$n_heldout, n_resp)
  }
  if (!isTRUE(inp$multi)) {
    return(attach_locations(out, inp, rows))
  }
  resp <- colnames(y)
  out$response <- factor(rep(resp, each = nrow(y)), levels = resp)
  if (is.null(rows)) rows <- seq_len(nrow(y))
  attach_locations(out, inp, rep(rows, n_resp))
}

# Appends the locations of input rows `idx` (all rows, unchanged, when
# `idx` is NULL) to `out`; kcv_cov() output has none. Only the
# coordinates, the geometry (sf) or the CRS (sp) are used, so the input's
# attribute table is never subset.
attach_locations <- function(out, inp, idx = NULL) {
  if (inp$kind == "none") {
    return(out)
  }
  coords <- inp$coords
  if (!is.null(idx)) coords <- coords[idx, , drop = FALSE]
  # Named as in the input, so that sp output has the coordinate names that
  # krige.cv() gives (unnamed, sp would call them coords.x1, coords.x2).
  colnames(coords) <- inp$coord_names
  switch(inp$kind,
    data.frame = cbind(out, as.data.frame(coords)),
    sf = {
      geom <- sf::st_geometry(inp$locations)
      if (!is.null(idx)) geom <- geom[idx]
      sf::st_sf(out, geometry = geom)
    },
    sp = sp::SpatialPointsDataFrame(
      coords, out,
      proj4string = inp$locations@proj4string
    )
  )
}
