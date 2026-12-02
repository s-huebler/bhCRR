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
    time_ties    = time_ties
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
  expect_error(call(gate = 1.0), "gate")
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
