# IPCW machinery for the new tuning stack. Everything in this file is
# outcome-only: no fitted model is involved. The three user-facing
# entry points are ipcw_control(), horizon_quantile() / horizon_ess()
# and ess_gate(). Internal helpers implement the reverse Kaplan-Meier
# (eq. rkm), the Kish ESS (eq. ess) with a search over candidate gates,
# and the horizon strategies (Section 6 of design/tuning-functions.tex).
#
# Factor conventions (def:factor): a "factor" of an IPC weight is a
# value of G whose reciprocal enters it. Pair weights have two factors,
# Brier weights one. The ESS below is computed over cause-1 events'
# single factor G(T_i-).

# ---- ess_gate() -----------------------------------------------------------

#' Effective-sample-size gate for IPCW weights
#'
#' Marker object requesting that `ipcw_control()`'s gate be chosen by
#' the Kish ESS rule (eq. ess of design/tuning-functions.tex): the
#' smallest gate at which the effective sample size of the cause-1
#' event weights is at least `max(ess_min, ceiling(ess_frac * d1))`.
#'
#' @param ess_frac Fraction of cause-1 events, in `(0, 1]`.
#' @param ess_min Minimum required effective sample size (positive
#'   integer).
#' @return An object of class `"bhcrr_ess_gate"`.
#' @export
ess_gate <- function(ess_frac = 0.2, ess_min = 20L) {
  if (!is.numeric(ess_frac) || length(ess_frac) != 1L ||
      !is.finite(ess_frac) || ess_frac <= 0 || ess_frac > 1)
    stop("`ess_frac` must be a single number in (0, 1].")
  if (!is.numeric(ess_min) || length(ess_min) != 1L ||
      !is.finite(ess_min) || ess_min <= 0 || ess_min != as.integer(ess_min))
    stop("`ess_min` must be a single positive integer.")
  structure(list(ess_frac = ess_frac, ess_min = as.integer(ess_min)),
            class = "bhcrr_ess_gate")
}

#' @export
print.bhcrr_ess_gate <- function(x, ...) {
  cat("<ess_gate>  ess_frac =", x$ess_frac, "  ess_min =", x$ess_min, "\n")
  invisible(x)
}

# ---- ipcw_control() -------------------------------------------------------

#' Control object for IPCW weights
#'
#' Collects everything the scoring kernel needs about the censoring
#' step function: where to fit it (`cens_source`), whether to gate the
#' weights (`stabilize`), and the residual weight assigned to gated
#' terms (`eps_keep`). `stabilize` may be:
#'
#' * `"none"` (default): no gate (`gate = 0`); any zero factor still
#'   skips the term.
#' * A single number in `(0, 1)`: that fixed gate is used.
#' * An `ess_gate()` object: the gate is picked by the ESS rule, per
#'   evaluation set, inside `.ipcw_fit()`.
#'
#' @param cens_source Either `"eval"` (default; fit G on the rows
#'   being scored) or `"train"` (fit on the split's training rows and
#'   evaluate at the test times; allowed only under mean aggregation).
#' @param stabilize `"none"`, a single number in `(0, 1)`, or an
#'   [ess_gate()] object.
#' @param eps_keep Non-negative residual weight assigned to gated
#'   factors; defaults to machine precision.
#' @return An object of class `"bhcrr_ipcw_control"`.
#' @seealso [ess_gate()], [horizon_quantile()], [horizon_ess()].
#' @export
ipcw_control <- function(cens_source = c("eval", "train"),
                          stabilize = "none",
                          eps_keep = .Machine$double.eps) {
  cens_source <- match.arg(cens_source)
  .validate_stabilize(stabilize)
  if (!is.numeric(eps_keep) || length(eps_keep) != 1L ||
      !is.finite(eps_keep) || eps_keep < 0)
    stop("`eps_keep` must be a single non-negative finite number.")
  structure(list(cens_source = cens_source,
                 stabilize   = stabilize,
                 eps_keep    = eps_keep),
            class = "bhcrr_ipcw_control")
}

#' @export
print.bhcrr_ipcw_control <- function(x, ...) {
  stab <- if (identical(x$stabilize, "none")) "none"
          else if (inherits(x$stabilize, "bhcrr_ess_gate"))
            sprintf("ess_gate(frac = %g, min = %d)",
                    x$stabilize$ess_frac, x$stabilize$ess_min)
          else sprintf("gate = %g", x$stabilize)
  cat("<ipcw_control>\n")
  cat("  cens_source :", x$cens_source, "\n")
  cat("  stabilize   :", stab, "\n")
  cat("  eps_keep    :", x$eps_keep, "\n")
  invisible(x)
}

# Helper, not exported, shared by ipcw_control() and .ipcw_fit().
.validate_stabilize <- function(stabilize) {
  if (identical(stabilize, "none")) return(invisible())
  if (inherits(stabilize, "bhcrr_ess_gate")) return(invisible())
  if (is.numeric(stabilize) && length(stabilize) == 1L &&
      is.finite(stabilize) && stabilize > 0 && stabilize < 1)
    return(invisible())
  stop("`stabilize` must be \"none\", a single number in (0, 1), or an ess_gate() object.")
}

# ---- horizon strategies ---------------------------------------------------

#' Horizon = q-quantile of cause-1 event times
#'
#' Marker object for `bhcrr_tune_control(horizon = ...)`. The horizon
#' is `stats::quantile(time[status == 1], q, names = FALSE)`, matching
#' the current `bhcrr_cv()` behaviour.
#'
#' @param q Quantile in `(0, 1)`.
#' @return An object of class `c("bhcrr_horizon_quantile", "bhcrr_horizon")`.
#' @export
horizon_quantile <- function(q = 0.5) {
  if (!is.numeric(q) || length(q) != 1L ||
      !is.finite(q) || q <= 0 || q >= 1)
    stop("`q` must be a single number in (0, 1).")
  structure(list(q = q),
            class = c("bhcrr_horizon_quantile", "bhcrr_horizon"))
}

#' @export
print.bhcrr_horizon_quantile <- function(x, ...) {
  cat("<horizon_quantile>  q =", x$q, "\n")
  invisible(x)
}

#' Horizon = latest cause-1 event time inside the ESS gate
#'
#' Marker object: the gate is picked by [ess_gate()] on the same rows,
#' and the horizon is the latest cause-1 event time whose G(T-) is at
#' or above that gate. The ESS rule was designed to stabilise weights,
#' not to pick a clinically meaningful horizon; loose targets can push
#' the horizon late into the tail.
#'
#' @inheritParams ess_gate
#' @return An object of class `c("bhcrr_horizon_ess", "bhcrr_horizon")`.
#' @export
horizon_ess <- function(ess_frac = 0.2, ess_min = 20L) {
  gate_spec <- ess_gate(ess_frac = ess_frac, ess_min = ess_min)
  structure(list(ess_frac = gate_spec$ess_frac,
                 ess_min  = gate_spec$ess_min),
            class = c("bhcrr_horizon_ess", "bhcrr_horizon"))
}

#' @export
print.bhcrr_horizon_ess <- function(x, ...) {
  cat("<horizon_ess>  ess_frac =", x$ess_frac,
      "  ess_min =", x$ess_min, "\n")
  invisible(x)
}

# ---- Reverse Kaplan-Meier (eq. rkm) ---------------------------------------

#' @keywords internal
.km_censoring_fit <- function(time, status) {
  cens <- as.integer(status == 0)
  fit  <- survival::survfit(survival::Surv(time, cens) ~ 1)
  list(G_times  = as.numeric(fit$time),
       G_values = as.numeric(fit$surv))
}

#' @keywords internal
.G_at <- function(t, G) {
  if (length(G$G_times) == 0L) return(rep(1, length(t)))
  idx  <- findInterval(t, G$G_times)
  out  <- rep(1, length(t))
  keep <- idx > 0L
  if (any(keep)) out[keep] <- G$G_values[idx[keep]]
  out
}

#' @keywords internal
.G_at_minus <- function(t, G) {
  if (length(G$G_times) == 0L) return(rep(1, length(t)))
  idx  <- findInterval(t, G$G_times, left.open = TRUE)
  out  <- rep(1, length(t))
  keep <- idx > 0L
  if (any(keep)) out[keep] <- G$G_values[idx[keep]]
  out
}

# ---- Kish ESS and the ESS-gate search (eq. ess) ---------------------------

#' @keywords internal
.ess <- function(time, status, G, gate = 0) {
  is_e1 <- status == 1L
  d1    <- sum(is_e1)
  if (d1 == 0L) return(list(ess = 0, n_retained = 0L, d1 = 0L))
  g_tm  <- .G_at_minus(time[is_e1], G)
  keep  <- g_tm >= gate & g_tm > 0
  n_ret <- sum(keep)
  if (n_ret == 0L) return(list(ess = 0, n_retained = 0L, d1 = d1))
  w     <- 1 / g_tm[keep]^2
  ess   <- (sum(w))^2 / sum(w^2)
  list(ess = ess, n_retained = n_ret, d1 = d1)
}

#' @keywords internal
.ess_select <- function(time, status, G, ess_frac, ess_min) {
  is_e1 <- status == 1L
  d1    <- sum(is_e1)
  target <- max(as.integer(ess_min), as.integer(ceiling(ess_frac * d1)))
  # Candidate gates: 0 and the distinct G(T_i-) of cause-1 events,
  # sorted ascending. Raising the gate to g drops every subject with
  # G(T_i-) < g, i.e. the largest-weight contributors.
  g_tm <- if (d1 == 0L) numeric(0) else .G_at_minus(time[is_e1], G)
  cand <- sort(unique(c(0, g_tm[g_tm > 0])))
  ess_vec <- vapply(cand, function(g) .ess(time, status, G, g)$ess, 0)
  meets <- ess_vec >= target
  if (any(meets)) {
    k    <- which(meets)[1L]
    gate <- cand[k]
    ess  <- ess_vec[k]
    ess_met <- TRUE
  } else {
    k    <- which.max(ess_vec)
    gate <- cand[k]
    ess  <- ess_vec[k]
    ess_met <- FALSE
  }
  n_ret <- .ess(time, status, G, gate)$n_retained
  list(gate = gate, ess = ess, target = target,
       ess_met = ess_met, n_retained = n_ret, d1 = d1)
}

# ---- .ipcw_fit() ---------------------------------------------------------

#' @keywords internal
.ipcw_fit <- function(time, status, ipcw) {
  if (!inherits(ipcw, "bhcrr_ipcw_control"))
    stop("`ipcw` must be a bhcrr_ipcw_control object (see ipcw_control()).")
  G <- .km_censoring_fit(time, status)
  stab <- ipcw$stabilize
  if (identical(stab, "none")) {
    e  <- .ess(time, status, G, 0)
    out <- list(gate = 0, ess = e$ess,
                ess_target = NA_real_, ess_met = NA,
                d1 = e$d1)
  } else if (inherits(stab, "bhcrr_ess_gate")) {
    sel <- .ess_select(time, status, G, stab$ess_frac, stab$ess_min)
    out <- list(gate = sel$gate, ess = sel$ess,
                ess_target = sel$target, ess_met = sel$ess_met,
                d1 = sel$d1)
  } else {
    gate <- as.numeric(stab)
    e    <- .ess(time, status, G, gate)
    out  <- list(gate = gate, ess = e$ess,
                 ess_target = NA_real_, ess_met = NA,
                 d1 = e$d1)
  }
  list(G_times   = G$G_times,
       G_values  = G$G_values,
       gate      = out$gate,
       eps_keep  = ipcw$eps_keep,
       ess       = out$ess,
       ess_target = out$ess_target,
       ess_met   = out$ess_met,
       d1        = out$d1,
       n         = length(time))
}

# ---- .resolve_horizon() ---------------------------------------------------

#' @keywords internal
.resolve_horizon <- function(horizon, time, status) {
  if (is.numeric(horizon)) {
    if (length(horizon) != 1L || !is.finite(horizon) || horizon <= 0)
      stop("A numeric `horizon` must be a single positive finite value.")
    return(list(value = as.numeric(horizon), source = "supplied",
                details = list()))
  }
  is_e1 <- status == 1L
  if (!any(is_e1))
    stop("Cannot derive a horizon from cause-1 event times: none observed.")

  if (inherits(horizon, "bhcrr_horizon_quantile")) {
    tau <- stats::quantile(time[is_e1], horizon$q, names = FALSE)
    return(list(value = as.numeric(tau), source = "quantile",
                details = list(q = horizon$q)))
  }
  if (inherits(horizon, "bhcrr_horizon_ess")) {
    G   <- .km_censoring_fit(time, status)
    sel <- .ess_select(time, status, G, horizon$ess_frac, horizon$ess_min)
    g_tm   <- .G_at_minus(time[is_e1], G)
    inside <- g_tm >= sel$gate & g_tm > 0
    if (!any(inside))
      stop("horizon_ess: no cause-1 event survives the selected gate (gate = ",
           sel$gate, ").")
    tau <- max(time[is_e1][inside])
    return(list(value = as.numeric(tau), source = "ess",
                details = list(gate = sel$gate, ess = sel$ess,
                               target = sel$target,
                               ess_met = sel$ess_met)))
  }
  stop("`horizon` must be a positive number, a horizon_quantile() or a horizon_ess() object.")
}
