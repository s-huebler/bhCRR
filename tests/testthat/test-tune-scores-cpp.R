# Tests for cpp_tune_scores(). The slow pure-R references are in
# helper-tune-scores-ref.R; comparisons to survival::concordance() and
# wolbers_c() cover the two external tie conventions the kernel is
# contracted to match.

# ---- helpers ----------------------------------------------------------------

.call_kernel <- function(time, status, lp, cumhaz, row_model, eval_times,
                         G_times, G_values, gate = 0,
                         eps_keep = .Machine$double.eps,
                         metrics,
                         time_ties = "survival") {
  # time_ties is per-metric in the kernel; recycle a scalar to length L
  # so existing callers that pass a single string keep working.
  L  <- length(metrics$name)
  tt <- rep(time_ties, length.out = L)
  cpp_tune_scores(
    time        = as.numeric(time),
    status      = as.integer(status),
    lp          = lp,
    cumhaz      = cumhaz,
    row_model   = as.integer(row_model),
    eval_times  = as.numeric(eval_times),
    G_times     = as.numeric(G_times),
    G_values    = as.numeric(G_values),
    gate        = gate,
    eps_keep    = eps_keep,
    metric_names = metrics$name,
    metric_type  = metrics$type,
    competing    = metrics$competing,
    weights      = metrics$weights,
    truncate     = metrics$truncate,
    time_ties    = tt
  )
}

# Row-wise CIF reference identical to the C++ row_cif().
.cif_row <- function(H, lp) 1 - exp(-H * exp(lp))

# ---- harrell preset vs survival::concordance -------------------------------

test_that("harrell preset matches survival::concordance(reverse = TRUE)", {
  skip_if_not_installed("survival")
  d <- make_tune_test_data(n = 80, seed = 11)
  n <- length(d$time)

  # Single pair, M = 1. Risk is monotone in lp; horizon arbitrary (not
  # used by the harrell preset since truncate = "no").
  horizon <- 2.5
  H0 <- 0.4
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk <- .cif_row(H0, d$lp)

  gg <- ref_G(d$time, d$status)
  metrics <- list(name = "harrell", type = "cindex",
                  competing = "censor", weights = "none", truncate = "no")

  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "survival")

  conc <- survival::concordance(survival::Surv(d$time, d$status == 1) ~ risk,
                                reverse = TRUE)$concordance
  ref  <- ref_cindex(d$time, d$status, risk, horizon,
                     competing = "censor", weights = "none",
                     truncate = "no", time_ties = "survival")

  # First guard: our reference must match survival::concordance. If this
  # fails, a tie convention disagrees and we need to talk about it rather
  # than paper over it (see CLAUDE.md note in the prompt).
  if (!isTRUE(all.equal(ref, conc, tolerance = 1e-10))) {
    stop(sprintf(
      "Tie-convention disagreement: ref_cindex() = %.10f, survival::concordance() = %.10f.",
      ref, conc))
  }
  expect_equal(unname(out[1, 1]), conc, tolerance = 1e-10)
})

# ---- wolbers strict vs wolbers_c(), M = 1 and M > 1 ------------------------

test_that("wolbers strict preset reproduces wolbers_c() for M = 1", {
  d <- make_tune_test_data(n = 70, seed = 23)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk   <- .cif_row(H0, d$lp)

  gg <- ref_G(d$time, d$status)
  metrics <- list(name = "wolbers_strict", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "strict")
  y <- cbind(d$time, d$status)
  wc <- wolbers_c(y, risk, horizon)
  expect_equal(unname(out[1, 1]), wc, tolerance = 1e-12)
})

test_that("wolbers strict preset reproduces wolbers_c() for M > 1", {
  d <- make_tune_test_data(n = 70, seed = 29)
  n <- length(d$time)
  M <- 3L
  set.seed(42)
  row_model <- sample.int(M, n, replace = TRUE) - 1L
  m_factor  <- c(0.3, 0.6, 1.1)
  horizon   <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)

  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(0, dim = c(1, 1, M))
  for (m in seq_len(M)) cumhaz[1, 1, m] <- m_factor[m]
  risk <- vapply(seq_len(n), function(i) {
    .cif_row(m_factor[row_model[i] + 1L], d$lp[i])
  }, 0)

  gg <- ref_G(d$time, d$status)
  metrics <- list(name = "wolbers_strict", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, row_model,
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "strict")
  y  <- cbind(d$time, d$status)
  wc <- wolbers_c(y, risk, horizon)
  expect_equal(unname(out[1, 1]), wc, tolerance = 1e-12)
})

# ---- wolbers survival ties and uno vs the R references --------------------

test_that("wolbers survival-tie preset matches ref_cindex()", {
  d <- make_tune_test_data(n = 75, seed = 31)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)
  H0 <- 0.4
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk <- .cif_row(H0, d$lp)
  gg <- ref_G(d$time, d$status)

  metrics <- list(name = "wolbers", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "survival")
  ref <- ref_cindex(d$time, d$status, risk, horizon,
                    competing = "keep", weights = "wolbers",
                    truncate = "yes", time_ties = "survival",
                    G_times = gg$G_times, G_values = gg$G_values)
  expect_equal(unname(out[1, 1]), ref, tolerance = 1e-12)
})

test_that("uno_cr preset matches ref_cindex()", {
  d <- make_tune_test_data(n = 75, seed = 37)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)
  H0 <- 0.45
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk <- .cif_row(H0, d$lp)
  gg <- ref_G(d$time, d$status)

  metrics <- list(name = "uno_cr", type = "cindex",
                  competing = "keep", weights = "uno", truncate = "yes")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "survival")
  ref <- ref_cindex(d$time, d$status, risk, horizon,
                    competing = "keep", weights = "uno",
                    truncate = "yes", time_ties = "survival",
                    G_times = gg$G_times, G_values = gg$G_values)
  expect_equal(unname(out[1, 1]), ref, tolerance = 1e-12)
})

# ---- Brier at several times, IBS -------------------------------------------

test_that("Brier at several times matches ref_brier()", {
  d <- make_tune_test_data(n = 80, seed = 41)
  n <- length(d$time)
  gg <- ref_G(d$time, d$status)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)

  for (t in c(0.8, 1.5, 2.2)) {
    cumhaz <- array(H0 * t, dim = c(1, 1, 1))
    risk <- .cif_row(H0 * t, d$lp)
    metrics <- list(name = "brier", type = "brier",
                    competing = "censor", weights = "none", truncate = "no")
    out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                        eval_times = t,
                        G_times = gg$G_times, G_values = gg$G_values,
                        metrics = metrics, time_ties = "survival")
    ref <- ref_brier(d$time, d$status, risk, t,
                     G_times = gg$G_times, G_values = gg$G_values)
    expect_equal(unname(out[1, 1]), ref, tolerance = 1e-12,
                 info = sprintf("t = %g", t))
  }
})

test_that("IBS matches ref_ibs() over a trapezoid grid", {
  d <- make_tune_test_data(n = 80, seed = 43)
  n <- length(d$time)
  gg <- ref_G(d$time, d$status)
  horizon <- 2.4
  K <- 8L
  eval_times <- seq(horizon / K, horizon, length.out = K)

  # One pair, M = 1, cumhaz grows linearly across eval_times.
  k_haz <- 0.3 * eval_times
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(0, dim = c(K, 1, 1))
  cumhaz[, 1, 1] <- k_haz
  risk_mat <- matrix(0, n, K)
  for (k in seq_len(K)) risk_mat[, k] <- .cif_row(k_haz[k], d$lp)

  metrics <- list(name = "ibs", type = "ibs",
                  competing = "censor", weights = "none", truncate = "no")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = eval_times,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "survival")
  ref <- ref_ibs(d$time, d$status, risk_mat, eval_times,
                 G_times = gg$G_times, G_values = gg$G_values)
  expect_equal(unname(out[1, 1]), ref, tolerance = 1e-12)
})

# ---- Gate semantics --------------------------------------------------------

test_that("gate = 0 reproduces the ungated reference", {
  d <- make_tune_test_data(n = 70, seed = 51)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk <- .cif_row(H0, d$lp)
  gg <- ref_G(d$time, d$status)

  metrics <- list(name = "wolbers", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      gate = 0,
                      metrics = metrics, time_ties = "survival")
  ref <- ref_cindex(d$time, d$status, risk, horizon,
                    competing = "keep", weights = "wolbers",
                    truncate = "yes", time_ties = "survival",
                    G_times = gg$G_times, G_values = gg$G_values,
                    gate = 0)
  expect_equal(unname(out[1, 1]), ref, tolerance = 1e-12)
})

test_that("gate above every G value collapses wolbers to unweighted C on the same pair set", {
  d <- make_tune_test_data(n = 70, seed = 53)
  # Ensure the earliest observation is a censoring event so that G drops
  # below 1 before any cause-1 event; otherwise G(T_i-) = 1 for the
  # earliest-time index case and no gate < 1 can cover it.
  i0 <- which.min(d$time)
  if (d$status[i0] != 0L) d$status[i0] <- 0L
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk <- .cif_row(H0, d$lp)
  gg <- ref_G(d$time, d$status)
  stopifnot(max(gg$G_values) < 1)  # guard the premise

  big_gate <- (max(gg$G_values) + 1) / 2  # strictly between max(G) and 1
  metrics <- list(name = "wolbers", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  # Weighted with the gate above every G value: every surviving pair has
  # weight eps_keep, so the weighted C-index equals the unweighted one.
  gated <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                        eval_times = horizon,
                        G_times = gg$G_times, G_values = gg$G_values,
                        gate = big_gate,
                        metrics = metrics, time_ties = "survival")
  # Unweighted pair set: competing = keep, weights = none, same truncation,
  # same tie rule - the gated branch counts every comparable pair with the
  # same (constant) weight, so numerator/denominator collapse to counts.
  metrics_none <- list(name = "unw", type = "cindex",
                       competing = "keep", weights = "none", truncate = "yes")
  unw <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics_none, time_ties = "survival")
  expect_equal(unname(gated[1, 1]), unname(unw[1, 1]), tolerance = 1e-12)
})

test_that("intermediate gate matches the reference", {
  d <- make_tune_test_data(n = 70, seed = 57)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1], 0.5, type = 7, names = FALSE)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk <- .cif_row(H0, d$lp)
  gg <- ref_G(d$time, d$status)

  g_mid <- stats::quantile(gg$G_values, 0.5, names = FALSE)
  metrics <- list(name = "wolbers", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(d$time, d$status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      gate = g_mid, eps_keep = 1e-6,
                      metrics = metrics, time_ties = "survival")
  ref <- ref_cindex(d$time, d$status, risk, horizon,
                    competing = "keep", weights = "wolbers",
                    truncate = "yes", time_ties = "survival",
                    G_times = gg$G_times, G_values = gg$G_values,
                    gate = g_mid, eps_keep = 1e-6)
  expect_equal(unname(out[1, 1]), ref, tolerance = 1e-12)
})

# ---- NA when no cause-1 index case survives truncation --------------------

test_that("truncated C-index is NA when no cause-1 event falls at or before the horizon", {
  n <- 20L
  time   <- seq(1, 2, length.out = n)
  status <- rep(0L, n); status[c(5, 10, 15)] <- 1L
  lp_mat <- matrix(0.5, n, 1)
  cumhaz <- array(0.5, dim = c(1, 1, 1))
  gg <- ref_G(time, status)

  horizon <- 0.5  # smaller than every event time
  metrics <- list(name = "wolbers", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(time, status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      metrics = metrics, time_ties = "survival")
  expect_true(is.na(out[1, 1]))
})

# ---- gate = 1 is accepted (ESS gate can hit the boundary) ------------------
#
# When every cause-1 event sits before the first censoring, .ess_select()
# selects gate = 1, the upper endpoint of [0, 1]. The kernel's validation
# must accept this value, and the resulting IPCW reference C-index / Brier
# must match the pure-R loops at the same gate.
test_that("cpp_tune_scores accepts gate = 1 from .ess_select", {
  # Matches the .ess_fixture() from test-tune-ipcw.R:
  time   <- c(1.0, 1.5, 2.0, 3.0, 4.0)
  status <- c(1L,  1L,  0L,  0L,  1L)
  n      <- length(time)
  horizon <- 4
  risk    <- c(0.70, 0.60, 0.30, 0.40, 0.55)

  fit <- .ipcw_fit(time, status,
                   ipcw_control(stabilize = ess_gate(0.1, 2L),
                                eps_keep = 1e-10))
  expect_equal(fit$gate, 1)
  expect_true(isTRUE(fit$ess_met))

  # Score a single pair with risk == CIF at horizon by picking H and lp
  # so that 1 - exp(-H * exp(lp)) = risk. Here lp = log(-log(1-risk)/H).
  H  <- 0.5
  lp <- log(-log(1 - risk) / H)
  lp_mat <- matrix(lp, n, 1)
  cumhaz <- array(H, dim = c(1, 1, 1))

  metrics <- list(name = c("wolbers", "brier"),
                  type = c("cindex", "brier"),
                  competing = c("keep", "censor"),
                  weights   = c("wolbers", "none"),
                  truncate  = c("yes", "no"),
                  time_ties = c("survival", "survival"))
  out <- cpp_tune_scores(
    time = as.numeric(time), status = as.integer(status),
    lp = lp_mat, cumhaz = cumhaz, row_model = rep(0L, n),
    eval_times = horizon,
    G_times = fit$G_times, G_values = fit$G_values,
    gate = fit$gate, eps_keep = fit$eps_keep,
    metric_names = metrics$name, metric_type = metrics$type,
    competing    = metrics$competing, weights = metrics$weights,
    truncate     = metrics$truncate,  time_ties = metrics$time_ties
  )
  expect_equal(unname(out[1, "wolbers"]),
               ref_cindex(time, status, risk, horizon,
                          competing = "keep", weights = "wolbers",
                          truncate = "yes", time_ties = "survival",
                          G_times = fit$G_times, G_values = fit$G_values,
                          gate = fit$gate, eps_keep = fit$eps_keep),
               tolerance = 1e-12)
  expect_equal(unname(out[1, "brier"]),
               ref_brier(time, status, risk, horizon,
                         G_times = fit$G_times, G_values = fit$G_values,
                         gate = fit$gate, eps_keep = fit$eps_keep),
               tolerance = 1e-12)
})

# ---- Input validation ------------------------------------------------------

test_that("cpp_tune_scores rejects malformed inputs with clear messages", {
  d <- make_tune_test_data(n = 20, seed = 2)
  n <- length(d$time)
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz_ok <- array(0.3, dim = c(1, 1, 1))
  gg <- ref_G(d$time, d$status)
  metrics <- list(name = "h", type = "cindex",
                  competing = "censor", weights = "none", truncate = "no")

  call <- function(...) .call_kernel(d$time, d$status, lp_mat, cumhaz_ok,
                                     rep(0L, n), eval_times = 1,
                                     G_times = gg$G_times, G_values = gg$G_values,
                                     metrics = metrics, ...)

  # status length mismatch
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status[-1]), lp_mat, cumhaz_ok,
                    rep(0L, n), 1, gg$G_times, gg$G_values,
                    0, .Machine$double.eps,
                    metrics$name, metrics$type, metrics$competing,
                    metrics$weights, metrics$truncate, "survival"),
    "length\\(status\\)"
  )

  # non-strictly-increasing eval_times
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status), lp_mat,
                    array(0.3, dim = c(2, 1, 1)),
                    rep(0L, n), c(1, 1), gg$G_times, gg$G_values,
                    0, .Machine$double.eps,
                    metrics$name, metrics$type, metrics$competing,
                    metrics$weights, metrics$truncate, "survival"),
    "strictly increasing"
  )

  # non-positive eval_times
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status), lp_mat, cumhaz_ok,
                    rep(0L, n), 0, gg$G_times, gg$G_values,
                    0, .Machine$double.eps,
                    metrics$name, metrics$type, metrics$competing,
                    metrics$weights, metrics$truncate, "survival"),
    "strictly positive"
  )

  # cumhaz missing dim
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status), lp_mat,
                    as.numeric(cumhaz_ok),  # dim attr stripped
                    rep(0L, n), 1, gg$G_times, gg$G_values,
                    0, .Machine$double.eps,
                    metrics$name, metrics$type, metrics$competing,
                    metrics$weights, metrics$truncate, "survival"),
    "dim"
  )

  # row_model out of range
  bad_rm <- rep(0L, n); bad_rm[3] <- 5L
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status), lp_mat, cumhaz_ok,
                    bad_rm, 1, gg$G_times, gg$G_values,
                    0, .Machine$double.eps,
                    metrics$name, metrics$type, metrics$competing,
                    metrics$weights, metrics$truncate, "survival"),
    "row_model"
  )

  # gate out of range
  expect_error(call(gate = 1.5), "gate")
  expect_error(call(gate = -0.1), "gate")

  # negative eps_keep
  expect_error(call(eps_keep = -1), "eps_keep")

  # bad metric_type
  bad_metrics <- list(name = "x", type = "bogus",
                      competing = "censor", weights = "none", truncate = "no")
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status), lp_mat, cumhaz_ok,
                    rep(0L, n), 1, gg$G_times, gg$G_values,
                    0, .Machine$double.eps,
                    bad_metrics$name, bad_metrics$type, bad_metrics$competing,
                    bad_metrics$weights, bad_metrics$truncate, "survival"),
    "metric_type"
  )

  # bad G_values range
  expect_error(
    cpp_tune_scores(d$time, as.integer(d$status), lp_mat, cumhaz_ok,
                    rep(0L, n), 1, gg$G_times, pmin(gg$G_values + 2, 2),
                    0, .Machine$double.eps,
                    metrics$name, metrics$type, metrics$competing,
                    metrics$weights, metrics$truncate, "survival"),
    "G_values"
  )
})

# ---- Gate rule when a censoring time ties with a cause-1 event -------------
#
# Hand-built n = 5 dataset where subject 4 is censored at the same time T = 2
# as subject 3's cause-1 event. This drops G at T_i = 2 strictly below
# G(T_i-), creating a Wolbers type-A pair whose factor G(T_i) is below a
# well-chosen gate while G(T_i-) is above it. The old "gate on G(T_i-) only"
# rule would keep this pair at weight 1 / (G(T_i-) * G(T_i)) > gate^-2; the
# new "gate any factor" rule collapses it to eps_keep, so the kept weights
# never exceed gate^-2.
#
#   i | T_i | D_i | G(T_i-) | G(T_i) | notes
#   --+-----+-----+---------+--------+----------------------------------
#   1 | 0.5 |  1  |   1.00  |  1.00  | earliest event, before any censor
#   2 | 1.0 |  0  |   1.00  |  0.75  | first censor
#   3 | 2.0 |  1  |   0.75  |  0.50  | **critical index case (tied with j=4)**
#   4 | 2.0 |  0  |   0.75  |  0.50  | censor tied with event
#   5 | 3.0 |  1  |   0.50  |  0.50  | last event; G(T_i-) = 0.5
#
# With gate = 0.7, Wolbers (keep, survival ties, truncate = yes, tau = 3):
#   i = 1 pairs (vs j = 2, 3, 4, 5): factors (1, 1), never gated,
#       weight = 1 each.
#   i = 3 pairs (vs j = 4 and j = 5): factors (0.75, 0.5). G(T_i) = 0.5 < 0.7
#       triggers the new gate -> weight = eps_keep each.
#   i = 5: no j has T_j > T_5 and no competing event, so no comparable pair.
# Risks are chosen so the i = 1 index is discordant on 3 of 4 pairs and the
# i = 3 index is concordant on both of its pairs, so the two gate rules give
# different C-indices.
test_that("new gate rule collapses the tied-time Wolbers pair weight to eps_keep", {
  time    <- c(0.5, 1.0, 2.0, 2.0, 3.0)
  status  <- c(1L, 0L, 1L, 0L, 1L)
  risk    <- c(0.3, 0.1, 0.6, 0.4, 0.5)
  n       <- length(time)
  horizon <- 3
  gate    <- 0.7
  eps_keep <- .Machine$double.eps

  gg <- ref_G(time, status)
  # Guard the fixture's assumptions before we test the gate rule.
  expect_equal(gg$G_times,  c(0.5, 1.0, 2.0, 3.0))
  expect_equal(gg$G_values, c(1, 0.75, 0.5, 0.5))
  stopifnot(ref_G_at_minus(gg$G_times, gg$G_values, 2.0) == 0.75,
            ref_G_at(gg$G_times, gg$G_values, 2.0) == 0.5,
            ref_G_at(gg$G_times, gg$G_values, 2.0) < gate,
            ref_G_at_minus(gg$G_times, gg$G_values, 2.0) >= gate)

  # ref_cindex with detail so we can inspect each comparable pair.
  detail <- ref_cindex(time, status, risk, horizon,
                       competing = "keep", weights = "wolbers",
                       truncate = "yes", time_ties = "survival",
                       G_times = gg$G_times, G_values = gg$G_values,
                       gate = gate, eps_keep = eps_keep,
                       .return_detail = TRUE)

  # Hand-computed comparable (i, j, weight, q) list for the new gate rule.
  hand <- data.frame(
    i    = c(1L, 1L, 1L, 1L, 3L, 3L),
    j    = c(2L, 3L, 4L, 5L, 4L, 5L),
    is_A = rep(TRUE, 6),
    is_B = rep(FALSE, 6),
    w    = c(1, 1, 1, 1, eps_keep, eps_keep),
    q    = c(1, 0, 0, 0, 1, 1)
  )
  expect_equal(detail$pairs, hand, tolerance = 0)

  # Hand-computed C under the new rule: numerator ~ 1, denominator ~ 4.
  C_hand <- (1 + 2 * eps_keep) / (4 + 2 * eps_keep)
  expect_equal(detail$C, C_hand, tolerance = 1e-14)

  # Kernel should agree with the reference.
  H_at <- 0.4  # any positive constant; risk below is set directly
  cumhaz <- array(0, dim = c(1, 1, 1))
  cumhaz[1, 1, 1] <- H_at
  # Choose lp so that risk_i = .cif_row(H_at, lp_i) equals the hand risks.
  # risk = 1 - exp(-H_at * exp(lp))  =>  lp = log(-log(1 - risk) / H_at)
  lp_vec <- log(-log(1 - risk) / H_at)
  lp_mat <- matrix(lp_vec, n, 1)

  metrics <- list(name = "wolbers", type = "cindex",
                  competing = "keep", weights = "wolbers", truncate = "yes")
  out <- .call_kernel(time, status, lp_mat, cumhaz, rep(0L, n),
                      eval_times = horizon,
                      G_times = gg$G_times, G_values = gg$G_values,
                      gate = gate, eps_keep = eps_keep,
                      metrics = metrics, time_ties = "survival")
  expect_equal(unname(out[1, 1]), detail$C, tolerance = 1e-12)

  # Bound: every kept weight is <= gate^-2. Gated terms are eps_keep, well
  # below the bound; non-gated terms are 1, also below gate^-2 ~ 2.04.
  expect_true(max(detail$pairs$w) <= 1 / gate^2)
})

# ---- J > 1 batching: every metric in one kernel call -----------------------
#
# Exercise the j = 1..J loop with distinct baselines per pair (j_factor) and
# per model (m_factor), a random row_model, a different lp column per pair,
# and one NA in lp to confirm NA propagation into the kernel's risk array.
# Every metric the kernel supports is requested in a single call and each
# column j of the result is compared to the slow R reference on
# risk_eval[, , j] / risk_horizon[, j].
.j_gt_1_metrics <- function() {
  list(
    name      = c("harrell",  "wolbers_s", "wolbers_strict", "uno",   "brier",  "ibs"),
    type      = c("cindex",   "cindex",    "cindex",         "cindex","brier",  "ibs"),
    competing = c("censor",   "keep",      "keep",           "keep",  "censor", "censor"),
    weights   = c("none",     "wolbers",   "wolbers",        "uno",   "none",   "none"),
    truncate  = c("no",       "yes",       "yes",            "yes",   "no",     "no"),
    time_ties = c("survival", "survival",  "strict",         "survival","survival","survival")
  )
}

.j_gt_1_setup <- function(seed) {
  d <- make_tune_test_data(n = 40, p = 4, seed = seed)
  n <- length(d$time)
  J <- 3L; K <- 4L; M <- 2L
  set.seed(seed + 1)
  # A different perturbation of d$lp per pair, so the three columns rank
  # subjects differently.
  lp_mat <- matrix(0, n, J)
  for (j in seq_len(J)) {
    lp_mat[, j] <- round(d$lp + rnorm(n, sd = 0.3), 2)
  }
  # One NA in lp for one (row, pair) to exercise NA propagation.
  lp_mat[5, 2] <- NA_real_
  row_model <- sample.int(M, n, replace = TRUE) - 1L
  horizon   <- stats::quantile(d$time[d$status == 1], 0.5,
                               type = 7, names = FALSE)
  eval_times <- seq(horizon / K, horizon, length.out = K)
  m_factor <- c(0.5, 1.0)
  j_factor <- c(1.0, 1.4, 0.7)
  k_haz    <- 0.3 * eval_times
  ref <- build_lp_cumhaz(lp_mat, eval_times,
                         m_factor = m_factor, j_factor = j_factor,
                         row_model = row_model, k_haz = k_haz)
  list(d = d, n = n, J = J, K = K, M = M, horizon = horizon,
       eval_times = eval_times, row_model = row_model,
       lp_mat = lp_mat, ref = ref)
}

.j_gt_1_check <- function(s, gate, label) {
  metrics <- .j_gt_1_metrics()
  L <- length(metrics$name)
  gg <- ref_G(s$d$time, s$d$status)
  out <- cpp_tune_scores(
    time = as.numeric(s$d$time), status = as.integer(s$d$status),
    lp = s$lp_mat, cumhaz = s$ref$cumhaz,
    row_model = as.integer(s$row_model),
    eval_times = as.numeric(s$eval_times),
    G_times = gg$G_times, G_values = gg$G_values,
    gate = gate, eps_keep = .Machine$double.eps,
    metric_names = metrics$name,  metric_type = metrics$type,
    competing    = metrics$competing, weights    = metrics$weights,
    truncate     = metrics$truncate,  time_ties  = metrics$time_ties
  )
  expect_equal(colnames(out), metrics$name,
               info = sprintf("colnames @ %s", label))
  expect_equal(dim(out), c(s$J, L),
               info = sprintf("dim @ %s", label))

  for (j in seq_len(s$J)) {
    risk_h <- s$ref$risk_horizon[, j]
    risk_e <- s$ref$risk_eval[, , j]

    expect_equal(unname(out[j, "harrell"]),
                 ref_cindex(s$d$time, s$d$status, risk_h, s$horizon,
                            competing = "censor", weights = "none",
                            truncate = "no", time_ties = "survival",
                            G_times = gg$G_times, G_values = gg$G_values,
                            gate = gate),
                 tolerance = 1e-12,
                 info = sprintf("harrell[j=%d] @ %s", j, label))

    expect_equal(unname(out[j, "wolbers_s"]),
                 ref_cindex(s$d$time, s$d$status, risk_h, s$horizon,
                            competing = "keep", weights = "wolbers",
                            truncate = "yes", time_ties = "survival",
                            G_times = gg$G_times, G_values = gg$G_values,
                            gate = gate),
                 tolerance = 1e-12,
                 info = sprintf("wolbers_s[j=%d] @ %s", j, label))

    expect_equal(unname(out[j, "wolbers_strict"]),
                 ref_cindex(s$d$time, s$d$status, risk_h, s$horizon,
                            competing = "keep", weights = "wolbers",
                            truncate = "yes", time_ties = "strict",
                            G_times = gg$G_times, G_values = gg$G_values,
                            gate = gate),
                 tolerance = 1e-12,
                 info = sprintf("wolbers_strict[j=%d] @ %s", j, label))

    expect_equal(unname(out[j, "uno"]),
                 ref_cindex(s$d$time, s$d$status, risk_h, s$horizon,
                            competing = "keep", weights = "uno",
                            truncate = "yes", time_ties = "survival",
                            G_times = gg$G_times, G_values = gg$G_values,
                            gate = gate),
                 tolerance = 1e-12,
                 info = sprintf("uno[j=%d] @ %s", j, label))

    expect_equal(unname(out[j, "brier"]),
                 ref_brier(s$d$time, s$d$status, risk_h, s$horizon,
                           G_times = gg$G_times, G_values = gg$G_values,
                           gate = gate),
                 tolerance = 1e-12,
                 info = sprintf("brier[j=%d] @ %s", j, label))

    expect_equal(unname(out[j, "ibs"]),
                 ref_ibs(s$d$time, s$d$status, risk_e, s$eval_times,
                         G_times = gg$G_times, G_values = gg$G_values,
                         gate = gate),
                 tolerance = 1e-12,
                 info = sprintf("ibs[j=%d] @ %s", j, label))
  }
}

test_that("every metric matches the R reference per j for J > 1 (no gate)", {
  s <- .j_gt_1_setup(seed = 101)
  .j_gt_1_check(s, gate = 0, label = "gate=0")
})

test_that("every metric matches the R reference per j for J > 1 (binding gate)", {
  s <- .j_gt_1_setup(seed = 101)
  gg <- ref_G(s$d$time, s$d$status)
  # Choose a gate that binds for some but not all rows: just below the
  # median of G_values ensures some G factors fall below it.
  gate <- stats::quantile(gg$G_values[gg$G_values > 0], 0.5, names = FALSE)
  .j_gt_1_check(s, gate = gate, label = sprintf("gate=%.3f", gate))
})

