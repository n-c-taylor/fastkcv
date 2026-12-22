#' Cross-validation from your own covariance matrix
#'
#' Cross-validates kriging from a covariance matrix that you supply instead
#' of a gstat variogram model: a kernel from another package, a covariance
#' estimated some other way, or one built by hand. Give the covariance
#' matrix `C` of the observations, the trend matrix `F` (the covariates of
#' the mean, a column of ones for ordinary kriging) and the response; the
#' result is the table of [fastkcv()] without coordinates.
#' `kcv_cov_prepare()` factorizes `C` once, for [kcv_run()] to
#' cross-validate several fold designs or responses from it.
#'
#' This is also the engine behind [fastkcv()] and [kcv_run()], implemented
#' in C++; the rest of this page describes how it works and the memory it
#' needs. It computes the predictions and variances of every fold from a
#' single factorization of `C`:
#'
#' * ordinary/universal kriging (`beta = NULL`, trend re-estimated by GLS in
#'   each fold): \eqn{Q = C^{-1} - C^{-1}F(F'C^{-1}F)^{-1}F'C^{-1}};
#' * simple kriging (known `beta`): \eqn{Q = C^{-1}}, applied to
#'   \eqn{y - F\beta}.
#'
#' For a fold \eqn{I}, the residual is \eqn{e_I = Q_{II}^{-1}(Qy)_I}, the
#' prediction \eqn{y_I - e_I}, and the prediction-error variance
#' \eqn{\mathrm{diag}(Q_{II}^{-1})}.
#'
#' Only the diagonal blocks \eqn{Q_{II}} are formed, never the full
#' \eqn{n \times n} matrix \eqn{Q}. Leave-one-out (every fold of size one)
#' uses \eqn{e_i = (Qy)_i / Q_{ii}} and \eqn{1 / Q_{ii}} directly.
#'
#' @section Memory:
#' Factorizing `C` needs one \eqn{n \times n} workspace in addition to `C`,
#' so the peak memory of `kcv_cov()` is about \eqn{16 n^2} bytes. (The
#' model-based [fastkcv()] builds the covariance directly in the workspace and
#' needs half of that.) Because operating systems often over-commit memory,
#' an allocation that is too large may not fail cleanly, so the estimate is
#' checked up front against a budget of `getOption("fastkcv.max_gb", 6.4)`
#' GB, which allows \eqn{n} up to about 20,000 here and 28,000 in [fastkcv()].
#' Raise it with `options(fastkcv.max_gb = )` on machines with enough
#' memory. A prepared object keeps its \eqn{n \times n} factor (\eqn{8 n^2}
#' bytes) for as long as it exists.
#'
#' Leave-one-out needs little beyond the factor. Other fold schemes form
#' the block \eqn{Q_{II}} of one fold at a time: a fold of \eqn{m}
#' observations whose smallest row number is \eqn{c} needs about
#' \eqn{8 \max((n - c) m + m^2, 4 m^2)} bytes. For the most demanding fold
#' this must fit in the budget left after the factor and `C` (only the
#' factor in [fastkcv()]), checked before the first block is formed. The
#' same holds for [kcv_run()] with an object from `kcv_cov_prepare()`,
#' since `C` is usually still in memory. Two random folds need about
#' \eqn{8 n^2} bytes, as much as the factor, so 2-fold cross-validation
#' reaches \eqn{n} of about 16,000 here and 20,000 in [fastkcv()]; with
#' more, smaller folds the matrices dominate.
#'
#' @section Trend checks:
#' Ordinary and universal kriging need a trend matrix `F` of full column
#' rank, checked once before the factorization with a pivoted QR
#' decomposition at R's default tolerance (`qr(F)$rank`, tolerance 1e-7).
#' Each fold must also leave the trend identifiable: with \eqn{U} an
#' orthonormal basis of the columns of `F`, a fold \eqn{I} is accepted when
#' the smallest eigenvalue of \eqn{U_{-I}' U_{-I}} (the rows outside the
#' fold) is at least \eqn{10^{-12}}, that is, its smallest singular value
#' is at least \eqn{10^{-6}}. This per-fold criterion is the same for every
#' fold scheme and for buffered leave-one-out.
#'
#' @param C n x n covariance matrix of the observations (symmetric positive
#'   definite; an asymmetric matrix or a non-finite entry is an error).
#' @param F n x p trend matrix (a column of ones for ordinary kriging).
#' @param y Response: a numeric vector of length n or an n x T matrix (T
#'   responses, output with a `response` column as in [fastkcv()]). Each
#'   column is cross-validated with the same kriging weights.
#' @inheritParams fastkcv
#' @param beta Optional trend coefficients for simple kriging: a length-p
#'   vector shared by every column of `y`, or a p x T matrix with one column
#'   per column of `y`.
#' @return `kcv_cov()`: the output of [fastkcv()] without coordinate
#'   columns, a data.frame with `var1.pred`, `var1.var`, `observed`,
#'   `residual`, `zscore` and `fold` (and `response` for several
#'   responses), ready for [kcv_metrics()]. `kcv_cov_prepare()`: a
#'   `kcv_prepared` object holding the factorization, to be passed to
#'   [kcv_run()] with `y` any number of times with different responses or
#'   folds (buffered leave-one-out needs coordinates and is not available).
#' @seealso [kcv_prepare()] and [kcv_run()] for the model-based equivalent.
#' @export
#' @examples
#' set.seed(1)
#' xy <- matrix(runif(100), ncol = 2)
#' C <- exp(-as.matrix(dist(xy)) / 0.3)
#' y <- rnorm(50)
#' res <- kcv_cov(C, matrix(1, 50, 1), y)
#' head(res)
#' kcv_metrics(res)
#'
#' # Factorize once, then cross-validate several fold schemes.
#' p <- kcv_cov_prepare(C, matrix(1, 50, 1))
#' loo <- kcv_run(p, y = y)
#' k5 <- kcv_run(p, folds = rep(1:5, 10), y = y)
kcv_cov <- function(C, F, y, nfold, folds = NULL, beta = NULL,
                    return_cov = FALSE) {
  n <- NROW(y)
  if (!is.matrix(C) || nrow(C) != n || ncol(C) != n) {
    stop("`C` must be an n x n matrix with n = NROW(y).", call. = FALSE)
  }
  inp <- cov_inputs(n, y)
  # As in fastkcv(), the folds are checked before the lazy argument `p`
  # (the factorization) is first used.
  run_scheme(engine_prepare(C, F, beta, ncol(inp$y)), inp, nfold, folds,
    NULL, NULL, return_cov)
}

#' @rdname kcv_cov
#' @export
kcv_cov_prepare <- function(C, F, beta = NULL) {
  if (!is.matrix(C) || nrow(C) != ncol(C)) {
    stop("`C` must be a square n x n matrix.", call. = FALSE)
  }
  engine_prepare(C, F, beta)
}

# kcv_cov_prepare() for a square matrix C; `n_resp` (when known) is the
# number of responses a p x T `beta` must match.
engine_prepare <- function(C, F, beta, n_resp = NULL) {
  n <- nrow(C)
  F <- as.matrix(F)
  if (nrow(F) != n) {
    stop("`F` must have n = nrow(C) rows.", call. = FALSE)
  }
  check_trend(F)
  if (!is.numeric(F) || any(!is.finite(F))) {
    stop("`F` must be numeric, with no missing or non-finite values.",
      call. = FALSE
    )
  }
  check_beta(beta, F, n_resp)
  if (is.null(beta)) check_trend_rank(F)
  check_memory(n, matrices = 2)
  # Assigning a storage mode copies C even when it is already double, which
  # would add a third n x n matrix to the peak.
  if (!is.double(C)) storage.mode(C) <- "double"
  storage.mode(F) <- "double"
  U <- trend_basis(F, beta)
  res <- prepare_matrix_cpp(C, if (is.null(beta)) U else F, !is.null(beta))
  new_prepared(res, F, U, beta, inp = NULL, matrices = 2)
}

check_engine_folds <- function(folds, n) {
  if (length(folds) != n || anyNA(folds)) {
    stop("`folds` must have length n = ", n, " and no missing values.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' @export
print.kcv_prepared <- function(x, ...) {
  n <- length(x$qdiag)
  type <- if (!is.null(x$beta)) {
    "simple kriging"
  } else if (ncol(x$F) == 1 && all(x$F == 1)) {
    "ordinary kriging"
  } else {
    "universal kriging"
  }
  cat(
    "<kcv_prepared> ", type, ", n = ", n, ", p = ", ncol(x$F), ", ",
    format(structure(8 * as.double(n)^2, class = "object_size"),
      units = "auto"
    ),
    if (is.null(x$inp)) ", from a covariance matrix" else "", "\n",
    sep = ""
  )
  cat("Estimated reciprocal condition number of C: ",
    format(signif(x$rcond, 2)), "\n",
    sep = ""
  )
  invisible(x)
}

# Orthonormal basis U of the column space of F for ordinary/universal
# kriging (empty for simple kriging). Q depends on F only through its column
# space, so the factorization uses U in place of F: cond(U'C^-1 U) <=
# cond(C), whereas F'C^-1 F can be numerically singular for a full-rank F
# whose columns differ in scale by many orders of magnitude (a polynomial
# trend in large raw coordinates). U also serves the per-fold
# identifiability checks.
trend_basis <- function(F, beta) {
  if (is.null(beta)) qr.Q(qr(F)) else matrix(0, 0, 0)
}

# Wraps the C++ factorization into a kcv_prepared object. `F` is kept as
# given (simple kriging uses F beta, in the parametrization of `beta`); B, S
# and G of ordinary/universal kriging are in the basis `U`.
new_prepared <- function(res, F, U, beta, inp, matrices) {
  if (res$status != 0) {
    raise_status(res$status, NA, nrow(F), matrices)
  }
  check_rcond(res$rcond)
  simple <- !is.null(beta)
  structure(
    list(
      Wt = res$Wt, B = res$B, S = res$S, G = res$G, U = U,
      qdiag = res$qdiag, rcond = res$rcond, F = F,
      beta = if (simple) store_beta(beta) else NULL,
      inp = inp
    ),
    class = "kcv_prepared"
  )
}

# Warns below getOption("fastkcv.rcond_warn"); see ?fastkcv, "Ill-conditioned
# covariance matrices", and inst/bench/bench-conditioning.R.
check_rcond <- function(rcond) {
  thr <- getOption("fastkcv.rcond_warn", rcond_warn_default)
  if (rcond >= 0 && rcond < thr) {
    warning(
      "The covariance matrix is ill-conditioned (estimated reciprocal ",
      "condition number ", format(signif(rcond, 2)), "), so predictions ",
      "and variances may be accurate to only about ",
      format(signif(.Machine$double.eps / rcond, 1)), " in relative terms. ",
      "This is typical of a Gaussian (or very smooth) model without a ",
      "nugget, or of nearly coincident locations; adding a small nugget ",
      "usually helps.",
      call. = FALSE
    )
  }
  invisible(rcond)
}

rcond_warn_default <- 1e-13

# A vector beta is kept as a double vector, a p x T matrix as a double
# matrix without dimnames (beta_cpp() turns either into the C++ form).
store_beta <- function(beta) {
  if (is.matrix(beta)) {
    matrix(as.double(beta), nrow(beta), ncol(beta))
  } else {
    as.double(beta)
  }
}

# beta for the C++ engine: p x 1 (shared) or p x T; empty for OK/UK.
beta_cpp <- function(p) {
  if (is.null(p$beta)) matrix(0, 0, 0) else as.matrix(p$beta)
}

# Returns `p` with `beta` replacing its simple-kriging coefficients (when
# given), after checking it against the `n_resp` responses.
use_beta <- function(p, beta, n_resp) {
  if (!is.null(beta)) {
    if (is.null(p$beta)) {
      stop(
        "`beta` can only be given for a prepared object made for simple ",
        "kriging (with `beta`); ordinary and universal kriging estimate ",
        "the trend in every fold.",
        call. = FALSE
      )
    }
    check_beta(beta, p$F, n_resp)
    p$beta <- store_beta(beta)
  } else if (is.matrix(p$beta) && ncol(p$beta) > 1 &&
    ncol(p$beta) != n_resp) {
    stop(
      "The prepared object's `beta` has ", ncol(p$beta), " columns (one ",
      "per response) but there are ", n_resp, " response(s); pass a ",
      "matching `beta`.",
      call. = FALSE
    )
  }
  p
}

# Up-front memory check of the run stage. The per-fold `workspace` (from
# fold_workspace()) must fit in the budget left after `matrices` n x n
# matrices (the factor, and for kcv_cov() the user's C) and `reserved`
# bytes (the fold matrices of `return_cov`); those matrices are checked
# first, so that their error wins. For several responses, the C++
# work matrices (y, Wt y, Q y, predictions: about 4 n doubles per response)
# and the output (about 10 columns of n_out doubles per response) must fit
# in what is left; one response is not counted. Returns the bytes left.
check_run_memory <- function(n, n_resp, n_out, reserved = 0,
                             workspace = 0, matrices = 1) {
  avail <- budget_after_factor(n, matrices) - reserved - workspace
  if (workspace > 0) {
    check_memory(n, matrices)
    if (avail < 0) err_run_memory("more, smaller folds")
  }
  if (n_resp <= 1) {
    return(invisible(avail))
  }
  max_gb <- memory_budget_gb()
  per_col <- 8 * (4 * as.double(n) + 10 * as.double(n_out))
  if (per_col * n_resp > avail) {
    err_responses_memory(n, n_resp, per_col * n_resp / 1e9, max_gb,
      max(0, floor(avail / per_col)))
  }
  invisible(avail - per_col * n_resp)
}

# Peak bytes of the per-fold work in run_cpp(), for the fold that needs the
# most: with m points and smallest row c, the gathered rows c..n of m
# columns of Wt plus Q[I, I] (q_block()), then Q[I, I], its Cholesky factor,
# the inverse factor and the inverse (fold_inverse()). Leave-one-out forms
# no blocks.
fold_workspace <- function(folds, n) {
  g <- match(folds, unique(folds))
  m <- as.double(tabulate(g))
  if (max(m) == 1) {
    return(0)
  }
  first <- which(!duplicated(g)) # smallest row of each fold, in g's order
  8 * max((n - first + 1) * m + m^2, 4 * m^2)
}

err_responses_memory <- function(n, n_resp, gb, max_gb, batch) {
  stop(
    n_resp, " responses at n = ", n, " need about ",
    format(signif(gb, 2)), " GB for the cross-validation work matrices ",
    "and output, more than the memory budget of ", format(max_gb),
    " GB leaves after the n x n matrices. ",
    if (batch >= 1) {
      paste0("Run the responses in batches of at most ", batch,
        " columns (kcv_run(prepared, y = )), or raise ")
    } else {
      "Raise "
    },
    "the budget with options(fastkcv.max_gb = ).",
    call. = FALSE
  )
}

# Buffered leave-one-out from a prepared factorization: each target point i
# (row numbers, all rows by default) is predicted from the observations
# farther than `radius` from it. `rows` is set only when `targets` is given,
# so that build_output() subsets the input only then. `method` ("auto",
# "pairs" or "points") selects how the blocks Q[I, I] are formed, within
# `budget` bytes; see run_buffer_cpp().
run_buffer_prepared <- function(p, y, radius, targets = NULL,
                                method = c("auto", "pairs", "points"),
                                budget = budget_after_factor(nrow(y))) {
  method <- match.arg(method)
  n <- nrow(y)
  rows <- targets
  if (is.null(targets)) targets <- seq_len(n)
  simple <- !is.null(p$beta)
  res <- run_buffer_cpp(
    p$Wt, p$B, p$S, p$G, p$U, p$qdiag, p$F, y, p$inp$coords,
    as.double(radius), as.integer(targets) - 1L, simple, beta_cpp(p),
    match(method, c("auto", "pairs", "points")) - 1L,
    max(0, budget)
  )
  if (res$status != 0) {
    raise_buffer_status(res$status, res$fold, res$size, radius, n)
  }
  if (res$weak > 0) {
    warn_weak_trend(res$weak_ev,
      buffer_label(targets[res$weak], res$size[res$weak], radius, n),
      buffered = TRUE
    )
  }
  pred <- res$pred
  dimnames(pred) <- list(rownames(y)[targets], colnames(y))
  # `method` (the strategy used) is read only by the tests and benchmarks.
  list(pred = pred, var = res$var, folds = targets,
    n_heldout = res$size, rows = rows, method = res$method)
}

# Resolves `targets` to sorted row numbers.
resolve_targets <- function(targets, n) {
  if (is.null(targets)) {
    return(NULL)
  }
  if (is.logical(targets)) {
    if (length(targets) != n || anyNA(targets)) {
      stop("A logical `targets` must have length n = ", n, " and no ",
        "missing values.",
        call. = FALSE
      )
    }
    targets <- which(targets)
  } else if (!is.numeric(targets) || anyNA(targets) ||
    any(targets != round(targets)) || any(targets < 1 | targets > n)) {
    stop("`targets` must be row numbers between 1 and n = ", n,
      " or a logical vector of length n.",
      call. = FALSE
    )
  }
  if (anyDuplicated(targets)) {
    stop("`targets` contains duplicate row numbers.", call. = FALSE)
  }
  if (length(targets) == 0) {
    stop("`targets` selects no observations.", call. = FALSE)
  }
  sort(as.integer(targets))
}

check_buffer <- function(buffer) {
  if (!is.numeric(buffer) || length(buffer) != 1 || !is.finite(buffer) ||
    buffer < 0) {
    stop("`buffer` must be a single non-negative number (a radius in ",
      "coordinate units).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Cross-validates one fold scheme from a prepared factorization. With
# `return_cov`, `cov` holds Q[I, I]^-1 per fold, named by fold label.
run_prepared <- function(p, y, folds, return_cov = FALSE) {
  storage.mode(y) <- "double"
  simple <- !is.null(p$beta)
  labels <- sort(unique(folds))
  # All folds in one pass, in `labels` order: O(n) time and memory, also for
  # leave-one-out (a which() per fold would be O(n^2)).
  fold_idx <- unname(split(seq_along(folds) - 1L, match(folds, labels)))
  res <- run_cpp(
    p$Wt, p$B, p$S, p$G, p$U, p$qdiag, p$F, y, fold_idx, simple,
    beta_cpp(p), return_cov
  )
  if (res$status != 0) {
    f <- if (res$fold > 0) labels[res$fold] else NA
    raise_status(res$status, f, nrow(y), 0)
  }
  if (res$weak > 0) {
    warn_weak_trend(res$weak_ev, paste("Fold", labels[res$weak]))
  }
  pred <- res$pred
  dimnames(pred) <- dimnames(y)
  out <- list(pred = pred, var = res$var, folds = folds)
  if (return_cov) out$cov <- stats::setNames(res$cov, labels)
  out
}

raise_status <- function(status, f, n, matrices) {
  switch(status,
    err_not_pd(),
    err_trend_singular(),
    err_every_obs(f),
    err_unidentifiable(f),
    err_singular(f),
    if (matrices == 0) {
      err_run_memory("more, smaller folds")
    } else {
      err_memory(n, matrices)
    },
    err_not_symmetric(),
    err_not_finite_c(),
    stop("The eigendecomposition of the covariance matrix failed (LAPACK ",
      "dsyevd, whose workspace limits n to 32,766).",
      call. = FALSE
    )
  )
}

check_prepared <- function(x) {
  if (!inherits(x, "kcv_prepared")) {
    stop("`prepared` must be a kcv_prepared object from kcv_prepare() or ",
      "kcv_cov_prepare().",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# `beta` is a length-p vector shared by every response or a p x T matrix
# (column t for response t); `n_resp` is T when known.
check_beta <- function(beta, F, n_resp = NULL) {
  if (is.null(beta)) {
    return(invisible(TRUE))
  }
  if (is.matrix(beta)) {
    if (nrow(beta) != ncol(F)) {
      stop(
        "`beta` has ", nrow(beta), " row(s) but the trend has ", ncol(F),
        " coefficient(s); a matrix `beta` must be p x T, one column per ",
        "response.",
        call. = FALSE
      )
    }
    if (!is.null(n_resp) && ncol(beta) != 1 && ncol(beta) != n_resp) {
      stop(
        "`beta` has ", ncol(beta), " columns but there are ", n_resp,
        " response(s); give one column per response, or a vector shared ",
        "by all.",
        call. = FALSE
      )
    }
  } else if (length(beta) != ncol(F)) {
    stop(
      "`beta` has length ", length(beta), " but the trend has ", ncol(F),
      " coefficient(s).",
      call. = FALSE
    )
  }
  if (!is.numeric(beta) || any(!is.finite(beta))) {
    stop("`beta` must be numeric, with no missing or non-finite values.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# A trend matrix without columns (formula z ~ 0) is neither ordinary nor
# universal kriging; gstat rejects it too.
check_trend <- function(F) {
  if (ncol(F) == 0) {
    stop("The trend has no terms (e.g. formula z ~ 0); use z ~ 1 for ",
      "ordinary kriging, or a known mean with `beta`.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# The only rank check of the full F for OK/UK (pivoted QR, tolerance 1e-7):
# the C++ engine sees only the orthonormal basis of trend_basis().
# `uses_coords`: the trend formula uses the coordinate names, so the
# message suggests centering them (a polynomial in raw UTM coordinates is
# the usual cause).
check_trend_rank <- function(F, uses_coords = FALSE) {
  q <- qr(F)
  p <- ncol(F)
  if (q$rank < p) {
    dropped <- q$pivot[(q$rank + 1):p]
    nm <- colnames(F)
    cols <- if (is.null(nm)) dropped else paste0("`", nm[dropped], "`")
    norms <- sqrt(colSums(F^2))
    norms[norms == 0] <- 1
    cond <- kappa(sweep(F, 2, norms, "/"), exact = TRUE)
    err_rank_deficient(cols, cond, uses_coords)
  }
  invisible(TRUE)
}

# Guard against inputs whose dense n x n matrices cannot reasonably be held
# in memory: `matrices` n x n double matrices must fit in the budget
# getOption("fastkcv.max_gb"). See the "Memory" section of ?kcv_cov.
check_memory <- function(n, matrices) {
  # Armadillo's 32-bit indices (arma::uword) cap a matrix at 2^32 - 1
  # elements.
  if (n > 65535) {
    stop("n = ", n, " observations exceed the largest supported n = 65535 ",
      "(the n x n matrix would have more than 2^32 - 1 elements).",
      call. = FALSE
    )
  }
  if (matrices * 8 * as.double(n)^2 / 1e9 > memory_budget_gb()) {
    err_memory(n, matrices, memory_budget_gb())
  }
  invisible(TRUE)
}

# The memory budget in GB, and the bytes of it left after `matrices` n x n
# matrices (the factor, plus the user's C for kcv_cov()).
memory_budget_gb <- function() getOption("fastkcv.max_gb", 6.4)
budget_after_factor <- function(n, matrices = 1) {
  memory_budget_gb() * 1e9 - matrices * 8 * as.double(n)^2
}

# Error conditions shared by the C++ and R engines.
# Tuning can skip a singular model, but input and resource errors must stop it.
err_numerical <- function(...) {
  stop(errorCondition(paste0(...), class = "fastkcv_numerical"))
}

err_not_pd <- function() {
  err_numerical(
    "The covariance matrix is not positive definite (Cholesky failed). ",
    "This usually means duplicate or near-duplicate locations, or a ",
    "Gaussian model without nugget; consider adding a small nugget."
  )
}

err_rank_deficient <- function(cols, cond, uses_coords) {
  stop(
    "The trend matrix F is rank deficient or nearly so: ",
    if (length(cols) == 1) {
      paste0("column ", cols, " is (nearly) a linear combination")
    } else {
      paste0(
        "columns ", paste(cols, collapse = ", "),
        " are (nearly) linear combinations"
      )
    },
    " of the others (condition number of F with unit-length columns: ",
    format(signif(cond, 2)), "). ",
    if (uses_coords) {
      paste0(
        "The trend uses the coordinates: with large coordinate values ",
        "(e.g. UTM), powers and products of them are nearly collinear. ",
        "Center the coordinates first (e.g. x - mean(x), y - mean(y)); for ",
        "a full polynomial trend this does not change the predictions."
      )
    } else {
      "Drop or combine those columns."
    },
    call. = FALSE
  )
}

# C++ status 2: the Cholesky factor of U'C^-1 U (U an orthonormal basis of
# the trend) failed or has reciprocal condition number below machine
# precision. Since cond(U'C^-1 U) <= cond(C), this means C is too
# ill-conditioned, not that the trend is badly scaled.
err_trend_singular <- function() {
  err_numerical(
    "The generalized least squares matrix F'C^-1 F of the trend is ",
    "numerically singular, so the trend cannot be estimated: the ",
    "covariance matrix is too ill-conditioned. Consider adding a nugget."
  )
}

err_every_obs <- function(f, label = NULL) {
  stop(
    if (is.null(label)) {
      paste("Fold", f, "contains every observation")
    } else {
      paste0(label, ": every observation is held out")
    },
    "; nothing is left to predict from.",
    call. = FALSE
  )
}

err_unidentifiable <- function(f, label = paste("Fold", f),
                               region = "this fold",
                               advice = "different folds") {
  stop(
    label, ": the trend is not identifiable from the data outside ",
    region, " (the remaining rows of the trend matrix are rank ",
    "deficient). Use ", advice, " or a simpler trend.",
    call. = FALSE
  )
}

err_singular <- function(f, label = paste("Fold", f), region = "fold") {
  err_numerical(
    label, ": the matrix Q[I, I] is numerically singular, so this ",
    region, " cannot be predicted from the remaining data."
  )
}

# A hold-out set of more than one point whose identifiability criterion
# (`ev`, see ?kcv_cov, "Trend checks") lies between the error cutoff and
# 1e-9 (weak_tol in src/engine.cpp); see ?fastkcv, "Ill-conditioned
# covariance matrices". Classed so that kcv_tune() can show it once.
warn_weak_trend <- function(ev, label, buffered = FALSE) {
  region <- if (buffered) "the buffer" else "this fold"
  advice <- if (buffered) "a smaller radius" else "different folds"
  warning(warningCondition(paste0(
    label, ": the trend is barely identifiable from the data outside ",
    region, " (criterion ", format(signif(ev, 2)), ", below 1e-9), so its ",
    "predictions may be inaccurate. Use ", advice, " or a simpler trend."
  ), class = "fastkcv_weak_trend"))
}

# Names point i (row number) of buffered leave-one-out and its hold-out set.
buffer_label <- function(i, m, radius, n) {
  paste0(
    "Point ", i, " (the buffer of radius ", format(radius), " holds out ",
    m, " of ", n, " observations)"
  )
}

# Errors of buffered leave-one-out, naming the point (row number) and its
# hold-out set.
raise_buffer_status <- function(status, i, m, radius, n) {
  label <- buffer_label(i, m, radius, n)
  # Status 1 belongs to the prepare stage; 2 only for a modified prepared
  # object whose S fails the solve in compute_Qy().
  switch(status,
    stop("Unexpected status 1.", call. = FALSE),
    err_trend_singular(),
    err_every_obs(i, label),
    err_unidentifiable(i, label,
      region = "the buffer", advice = "a smaller radius"
    ),
    err_singular(i, label, region = "point"),
    err_run_memory("`targets` or a smaller `buffer`")
  )
}

err_not_finite_c <- function() {
  stop("`C` contains missing or non-finite values.", call. = FALSE)
}

err_not_symmetric <- function() {
  stop("`C` is not symmetric (C[i, j] and C[j, i] differ by more than ",
    "1e-8 times the largest diagonal entry).",
    call. = FALSE
  )
}

# Out of memory after the factorization, while forming the blocks Q[I, I].
err_run_memory <- function(advice) {
  stop("Out of memory while forming the blocks Q[I, I] of the ",
    "cross-validation (after the factorization). Use ", advice, ".",
    call. = FALSE
  )
}

err_memory <- function(n, matrices, max_gb = NULL) {
  gb <- matrices * 8 * as.double(n)^2 / 1e9
  # Rounded up to two significant digits, so the suggested budget suffices.
  step <- 10^(floor(log10(gb)) - 1)
  need <- ceiling(gb / step) * step
  stop(
    "n = ", n, " observations need ", matrices, " dense n x n matri",
    if (matrices == 1) "x" else "ces", " (about ", format(need), " GB)",
    if (!is.null(max_gb)) {
      paste0(
        ", above the memory budget of ", format(max_gb), " GB. If this ",
        "machine has enough memory, raise it with options(fastkcv.max_gb = ",
        format(need), ")"
      )
    } else {
      ", which could not be allocated"
    },
    ".",
    call. = FALSE
  )
}
