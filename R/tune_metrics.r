# Scoring front end: metric registry, evaluation-time grid,
# per-pair-R-driver, and the exported `bhcrr_score()`.
#
# Indices follow design/tuning-functions.tex (sec:kernel):
#   i = subject row (new data), j = tuning pair (column of lp,
#   2nd dim of cumhaz), k = evaluation time u_k (eq:ibs and the
#   trapezoid grid), m = fitted model (3rd dim of cumhaz;
#   row_model[i] + 1). Row-wise CIF is eq:rowcif; concordance is
#   eq:cindex; Brier is eq:brier; IBS is eq:ibs.

# ---- Registry -------------------------------------------------------------

#' @keywords internal
.tune_metrics <- function() {
  list(
    harrell = list(
      type      = "cindex",
      competing = "censor",
      weights   = "none",
      truncate  = FALSE,
      time_ties = "survival",
      direction = "max",
      needs     = "horizon"
    ),
    wolbers = list(
      type      = "cindex",
      competing = "keep",
      weights   = "wolbers",
      truncate  = TRUE,
      time_ties = "survival",
      direction = "max",
      needs     = "horizon"
    ),
    brier = list(
      type      = "brier",
      direction = "min",
      needs     = "horizon"
    ),
    ibs = list(
      type      = "ibs",
      direction = "min",
      needs     = "grid"
    )
    # uno_cr (later): list(type = "cindex", competing = "keep",
    #   weights = "uno", truncate = TRUE, time_ties = "survival",
    #   direction = "max", needs = "horizon")
  )
}

#' @keywords internal
.resolve_metrics <- function(metrics, time_ties = NULL) {
  reg <- .tune_metrics()
  if (!is.character(metrics) || length(metrics) == 0L ||
      any(is.na(metrics)))
    stop("`metrics` must be a non-empty character vector.")
  if (anyDuplicated(metrics))
    stop("`metrics` must not contain duplicates.")
  unknown <- setdiff(metrics, names(reg))
  if (length(unknown))
    stop("Unknown metric(s): ", paste(unknown, collapse = ", "),
         ". Available: ", paste(names(reg), collapse = ", "), ".")
  if (!is.null(time_ties)) {
    if (!is.character(time_ties) || length(time_ties) != 1L ||
        !(time_ties %in% c("survival", "strict")))
      stop("`time_ties` must be \"survival\" or \"strict\".")
  }
  L  <- length(metrics)
  mn <- metrics
  mt <- character(L); co <- character(L); wt <- character(L)
  tr <- character(L); tt <- character(L)
  for (l in seq_len(L)) {
    m <- reg[[metrics[l]]]
    mt[l] <- m$type
    if (m$type == "cindex") {
      co[l] <- m$competing
      wt[l] <- m$weights
      tr[l] <- if (isTRUE(m$truncate)) "yes" else "no"
      tt[l] <- time_ties %||% m$time_ties
    } else {
      # Placeholders the kernel ignores for brier / ibs.
      co[l] <- "censor"
      wt[l] <- "none"
      tr[l] <- "no"
      tt[l] <- "survival"
    }
  }
  list(metric_names = mn, metric_type = mt,
       competing    = co, weights     = wt,
       truncate     = tr, time_ties   = tt)
}

# ---- Evaluation-time grid -------------------------------------------------

#' @keywords internal
.tune_eval_times <- function(horizon, metrics, eval_times = NULL,
                              eval_n = 50L) {
  if (!is.numeric(horizon) || length(horizon) != 1L ||
      !is.finite(horizon) || horizon <= 0)
    stop("`horizon` must be a single positive finite number.")
  reg <- .tune_metrics()
  if (!is.character(metrics) || length(metrics) == 0L)
    stop("`metrics` must be a non-empty character vector.")
  unknown <- setdiff(metrics, names(reg))
  if (length(unknown))
    stop("Unknown metric(s): ", paste(unknown, collapse = ", "), ".")
  needs_grid <- any(vapply(metrics,
                           function(nm) identical(reg[[nm]]$needs, "grid"),
                           logical(1)))
  if (!needs_grid) return(as.numeric(horizon))

  if (!is.null(eval_times)) {
    if (!is.numeric(eval_times) || length(eval_times) < 1L ||
        !all(is.finite(eval_times)) || any(eval_times <= 0))
      stop("`eval_times` must be a vector of positive finite numbers.")
    if (length(eval_times) > 1L && any(diff(eval_times) <= 0))
      stop("`eval_times` must be strictly increasing.")
    if (any(eval_times > horizon))
      stop("`eval_times` entries must not exceed `horizon`.")
    if (eval_times[length(eval_times)] != horizon)
      eval_times <- c(eval_times, horizon)
    return(as.numeric(eval_times))
  }
  if (!is.numeric(eval_n) || length(eval_n) != 1L ||
      !is.finite(eval_n) || eval_n < 1 ||
      eval_n != as.integer(eval_n))
    stop("`eval_n` must be a single positive integer.")
  as.numeric(seq(horizon / eval_n, horizon, length.out = eval_n))
}

# ---- R driver for cpp_tune_scores ----------------------------------------

#' @keywords internal
.score_lp <- function(time, status, lp, cumhaz, eval_times, ipcw_fit,
                       metrics, time_ties = NULL, row_model = NULL) {
  n <- length(time)
  K <- length(eval_times)
  # lp -> n x J matrix.
  if (is.null(dim(lp))) {
    if (length(lp) != n)
      stop("`lp` vector must have length equal to length(time).")
    lp <- matrix(lp, n, 1)
  } else {
    if (nrow(lp) != n)
      stop("nrow(lp) must equal length(time).")
  }
  J <- ncol(lp)

  # cumhaz -> K x J x M array.
  if (is.null(dim(cumhaz))) {
    if (length(cumhaz) != K)
      stop("`cumhaz` vector must have length equal to length(eval_times).")
    if (J != 1L)
      stop("A `cumhaz` vector requires J = 1; got J = ", J, ".")
    cumhaz <- array(as.numeric(cumhaz), dim = c(K, 1L, 1L))
  } else if (length(dim(cumhaz)) == 2L) {
    d <- dim(cumhaz)
    if (d[1] != K || d[2] != J)
      stop(sprintf("dim(cumhaz) must be c(%d, %d); got c(%d, %d).",
                   K, J, d[1], d[2]))
    cumhaz <- array(as.numeric(cumhaz), dim = c(K, J, 1L))
  } else if (length(dim(cumhaz)) == 3L) {
    d <- dim(cumhaz)
    if (d[1] != K || d[2] != J)
      stop(sprintf("dim(cumhaz)[1:2] must be c(%d, %d); got c(%d, %d).",
                   K, J, d[1], d[2]))
  } else {
    stop("`cumhaz` must be a K-vector, a K x J matrix, or a K x J x M array.")
  }

  if (is.null(row_model)) row_model <- rep(0L, n)
  r <- .resolve_metrics(metrics, time_ties)
  cpp_tune_scores(
    time        = as.numeric(time),
    status      = as.integer(status),
    lp          = lp,
    cumhaz      = cumhaz,
    row_model   = as.integer(row_model),
    eval_times  = as.numeric(eval_times),
    G_times     = ipcw_fit$G_times,
    G_values    = ipcw_fit$G_values,
    gate        = ipcw_fit$gate,
    eps_keep    = ipcw_fit$eps_keep,
    metric_names = r$metric_names,
    metric_type  = r$metric_type,
    competing    = r$competing,
    weights      = r$weights,
    truncate     = r$truncate,
    time_ties    = r$time_ties
  )
}

# ---- bhcrr_score() --------------------------------------------------------

#' Score a fitted ssl_psdh model on new data
#'
#' Evaluates one fitted model against new outcomes using the bhCRR
#' tuning stack's scoring kernel. Supported metrics:
#'
#' * `"harrell"` -- cause-specific Harrell C-index (treats competing
#'   events as censored, unweighted, no truncation; higher is better;
#'   Harrell et al. 1996).
#' * `"wolbers"` -- IPCW competing-risks C-index with the Wolbers
#'   weights, truncated at the horizon (higher is better; Wolbers et
#'   al. 2014).
#' * `"brier"` -- IPCW cause-1 Brier score at the horizon (lower is
#'   better; Graf et al. 1999; Schoop et al. 2011 for the competing-
#'   risks extension).
#' * `"ibs"` -- integrated Brier score over `(0, horizon]` with the
#'   trapezoid rule and `BS(0) = 0` (lower is better).
#'
#' Censoring weights are the reverse Kaplan-Meier of the censoring
#' distribution (`status == 0` is the KM event; cause-1 and competing
#' events are censored), gated per `ipcw`; see
#' [ipcw_control()] and [ess_gate()]. When `ipcw$cens_source = "eval"`
#' the KM is fit on `newy`; `"train"` fits it on `fit$y`. With gate
#' `g > 0` the whole weight becomes `ipcw$eps_keep` whenever ANY of
#' its factors is below `g`, bounding every retained weight by `g^-2`.
#'
#' This entry point scores a single fitted model against one new
#' dataset. Pooled cross-validation (ranking rows predicted by
#' different fold models at a shared horizon) is done elsewhere; the
#' kernel itself supports it via `row_model` and a 3D `cumhaz`.
#'
#' @param fit A fitted `"ssl_psdh"` object from [fit_ssl_psdh()].
#' @param newx Numeric matrix of new predictors (m x p), columns in
#'   the same order as the training design.
#' @param newy Numeric matrix (m x 2) with columns `time` and
#'   `status` (0 censored, 1 cause-1, 2 competing).
#' @param horizon A positive numeric scalar, or a horizon strategy
#'   ([horizon_quantile()] or [horizon_ess()]).
#' @param metrics Character vector of metric names in the registry.
#'   Defaults to `c("wolbers", "harrell", "brier", "ibs")`.
#' @param ipcw An [ipcw_control()] object.
#' @param time_ties Optional scalar `"survival"` or `"strict"` that
#'   overrides the per-metric tie rule for C-index metrics only (the
#'   kernel ignores it for Brier / IBS).
#' @param eval_times,eval_n Explicit grid or number of equally spaced
#'   grid points on `(0, horizon]` for IBS. Only consulted when IBS is
#'   requested.
#' @param horizon_from `"train"` (default) resolves a horizon strategy
#'   on `fit$y`; `"new"` resolves it on `newy`. Ignored for scalar
#'   `horizon`.
#' @return A named numeric vector of length `length(metrics)` with
#'   attributes `horizon` (the list returned by `.resolve_horizon()`),
#'   `gate`, `ess`, and `ess_met`.
#' @export
bhcrr_score <- function(fit, newx, newy, horizon,
                         metrics = c("wolbers", "harrell", "brier", "ibs"),
                         ipcw = ipcw_control(),
                         time_ties = NULL,
                         eval_times = NULL,
                         eval_n = 50L,
                         horizon_from = c("train", "new")) {
  if (!inherits(fit, "ssl_psdh"))
    stop("`fit` must be an ssl_psdh object.")
  if (!inherits(ipcw, "bhcrr_ipcw_control"))
    stop("`ipcw` must be an ipcw_control() object.")
  horizon_from <- match.arg(horizon_from)
  if (!is.matrix(newx))
    stop("`newx` must be a numeric matrix.")
  if (!is.matrix(newy) || ncol(newy) != 2L)
    stop("`newy` must be a numeric matrix with 2 columns (time, status).")
  if (nrow(newx) != nrow(newy))
    stop("nrow(newx) must equal nrow(newy).")
  new_time   <- as.numeric(newy[, 1])
  new_status <- as.integer(newy[, 2])

  # Horizon: scalar used as is; strategy resolved on fit$y or newy.
  if (is.numeric(horizon)) {
    h <- .resolve_horizon(horizon, new_time, new_status)
  } else {
    if (horizon_from == "train") {
      tr_time   <- as.numeric(fit$y[, 1])
      tr_status <- as.integer(fit$y[, 2])
      h <- .resolve_horizon(horizon, tr_time, tr_status)
    } else {
      h <- .resolve_horizon(horizon, new_time, new_status)
    }
  }
  tau <- h$value

  # IPCW fit: on the rows requested by cens_source.
  if (ipcw$cens_source == "eval") {
    ipcw_fit <- .ipcw_fit(new_time, new_status, ipcw)
  } else {
    ipcw_fit <- .ipcw_fit(as.numeric(fit$y[, 1]),
                          as.integer(fit$y[, 2]), ipcw)
  }

  # Evaluation grid (horizon alone unless IBS is requested).
  evt <- .tune_eval_times(tau, metrics, eval_times, eval_n)
  K   <- length(evt)

  # lp and cumhaz from the fit; eq:rowcif.
  beta   <- as.vector(fit$final_model_object$coef)
  lp_vec <- as.vector(newx %*% beta)
  H0     <- .baseline_cumhaz(fit, evt)

  mat <- .score_lp(
    time        = new_time,
    status      = new_status,
    lp          = matrix(lp_vec, length(lp_vec), 1L),
    cumhaz      = array(H0, dim = c(K, 1L, 1L)),
    eval_times  = evt,
    ipcw_fit    = ipcw_fit,
    metrics     = metrics,
    time_ties   = time_ties,
    row_model   = rep(0L, length(lp_vec))
  )
  out <- stats::setNames(as.numeric(mat[1L, ]), colnames(mat))
  attr(out, "horizon") <- h
  attr(out, "gate")    <- ipcw_fit$gate
  attr(out, "ess")     <- ipcw_fit$ess
  attr(out, "ess_met") <- ipcw_fit$ess_met
  out
}
