# Tests for R/tune_ipcw.r. All functions are outcome-only; nothing
# fitted. The helpers must agree with the ref_G / ref_G_at /
# ref_G_at_minus the scoring kernel was tested against
# (helper-tune-scores-ref.R), so these tests also act as a pin against
# accidental drift between the R IPCW layer and the C++ kernel's
# contract on G_times / G_values.

# ---- .km_censoring_fit matches ref_G --------------------------------------

test_that(".km_censoring_fit is identical to ref_G on several datasets", {
  cases <- list(
    small_tied = list(
      time   = c(0.5, 1.0, 2.0, 2.0, 3.0),
      status = c(1L, 0L, 1L, 0L, 1L)
    ),
    all_events = list(
      time   = c(1, 2, 3),
      status = c(1L, 1L, 2L)
    ),
    no_cause1 = list(
      time   = c(1, 2, 3),
      status = c(0L, 0L, 2L)
    ),
    larger = {
      set.seed(1)
      list(time = round(runif(40, 0.5, 5), 2),
           status = sample(0:2, 40, TRUE, prob = c(0.3, 0.5, 0.2)))
    }
  )
  for (nm in names(cases)) {
    d <- cases[[nm]]
    expect_identical(.km_censoring_fit(d$time, d$status),
                     ref_G(d$time, d$status),
                     info = nm)
  }
})

# ---- .G_at and .G_at_minus match the ref lookups --------------------------

test_that(".G_at and .G_at_minus agree with ref_G_at / ref_G_at_minus with ties", {
  # Fixture mirrors the tie-case data used by the kernel tests: a
  # censor at t = 2 ties with a cause-1 event at t = 2, so G drops at
  # the event's own time.
  time   <- c(0.5, 1.0, 2.0, 2.0, 3.0)
  status <- c(1L,  0L,  1L,  0L,  1L)
  G <- .km_censoring_fit(time, status)
  expect_equal(G$G_times,  c(0.5, 1.0, 2.0, 3.0))
  expect_equal(G$G_values, c(1,   0.75, 0.5, 0.5))

  # Probe times inside steps, exactly at step times, before the first
  # step, and after the last.
  probes <- c(-1, 0, 0.1, 0.5, 0.7, 1.0, 1.5, 2.0, 2.0 - 1e-8,
              2.0 + 1e-8, 3.0, 10)
  at_vec    <- vapply(probes, function(t) ref_G_at(G$G_times, G$G_values, t), 0)
  minus_vec <- vapply(probes, function(t) ref_G_at_minus(G$G_times, G$G_values, t), 0)
  expect_equal(.G_at(probes, G),       at_vec)
  expect_equal(.G_at_minus(probes, G), minus_vec)

  # Specific lookups made explicit so the fixture's intent survives
  # any future refactor of the references.
  expect_equal(.G_at(0.5, G),       1)      # right-continuous at step 1
  expect_equal(.G_at_minus(0.5, G), 1)      # strictly before: fall back to 1
  expect_equal(.G_at(2.0, G),       0.5)    # the step the tied censor causes
  expect_equal(.G_at_minus(2.0, G), 0.75)   # left limit at that same t
  expect_equal(.G_at(10,  G),       0.5)    # after last step: carry-forward
})

test_that("empty G_times gives G = 1 everywhere", {
  G <- list(G_times = numeric(0), G_values = numeric(0))
  expect_equal(.G_at(c(-1, 0.5, 100), G),       c(1, 1, 1))
  expect_equal(.G_at_minus(c(-1, 0.5, 100), G), c(1, 1, 1))
})

# ---- .ess and .ess_select: hand-worked fixture ----------------------------
#
# Fixture: 5 subjects, 3 cause-1 events with G(T_i-) = (1, 1, 1/3).
# Weights w_i = (1, 1, 9). ESS(0) = 11^2 / 83 ~ 1.458; raising the gate
# to 1 drops the largest weight (9), leaving the two equal weights, so
# ESS(gate = 1) = 2. This is precisely "drop the largest weights until
# the target holds".
.ess_fixture <- function() {
  time   <- c(1.0, 1.5, 2.0, 3.0, 4.0)
  status <- c(1L,  1L,  0L,  0L,  1L)
  G <- .km_censoring_fit(time, status)
  list(time = time, status = status, G = G,
       # Hand-derived G(T_i-) for cause-1 events = c(1, 1, 1/3):
       G_cause1_minus = c(1, 1, 1 / 3),
       w = c(1, 1, 9))
}

test_that(".ess implements the Kish formula on the hand fixture", {
  f <- .ess_fixture()
  # Check the fixture itself before testing .ess.
  expect_equal(.G_at_minus(f$time[f$status == 1L], f$G),
               f$G_cause1_minus)

  # Ungated: all three contribute.
  w <- f$w
  expect_equal(.ess(f$time, f$status, f$G, 0),
               list(ess = (sum(w))^2 / sum(w^2),
                    n_retained = 3L, d1 = 3L))

  # Gate strictly between 1/3 and 1 drops subject 5 only: equal weights.
  w2 <- c(1, 1)
  mid <- (1 / 3 + 1) / 2
  expect_equal(.ess(f$time, f$status, f$G, mid),
               list(ess = (sum(w2))^2 / sum(w2^2),
                    n_retained = 2L, d1 = 3L))
  expect_equal(.ess(f$time, f$status, f$G, mid)$ess, 2)

  # Gate above every G drops everything.
  expect_equal(.ess(f$time, f$status, f$G, 1.5),
               list(ess = 0, n_retained = 0L, d1 = 3L))
})

test_that(".ess_select drops the largest weights until the target holds", {
  f <- .ess_fixture()
  # Target 2 is reached by dropping subject 5 (largest weight 9); the
  # smallest candidate that achieves this is the gate equal to 1 (the
  # next distinct G(T_i-) above 1/3). d1 = 3, so ess_frac = 0.1 gives
  # target = max(2, ceiling(0.3)) = 2.
  sel <- .ess_select(f$time, f$status, f$G, ess_frac = 0.1, ess_min = 2L)
  expect_equal(sel$gate, 1)
  expect_equal(sel$ess, 2)
  expect_equal(sel$target, 2L)
  expect_true(sel$ess_met)
  expect_equal(sel$n_retained, 2L)
  expect_equal(sel$d1, 3L)
})

# ---- Edge cases -----------------------------------------------------------

test_that("all cause-1 weights equal gives ESS = d1", {
  # Three cause-1 events all before any censoring: G(T_i-) = 1 for all,
  # so w_i = 1 for all and ESS = d1 = 3 at every gate below 1.
  time   <- c(1, 2, 3, 4)
  status <- c(1L, 1L, 1L, 0L)
  G <- .km_censoring_fit(time, status)
  for (g in c(0, 0.5, 0.9999)) {
    e <- .ess(time, status, G, g)
    expect_equal(e$ess, 3,         info = sprintf("gate=%g", g))
    expect_equal(e$n_retained, 3L, info = sprintf("gate=%g", g))
  }
})

test_that("d1 < ess_min yields ess_met = FALSE and returns the max-ESS candidate", {
  f <- .ess_fixture()
  sel <- .ess_select(f$time, f$status, f$G,
                     ess_frac = 0.5, ess_min = 20L)
  expect_false(sel$ess_met)
  expect_equal(sel$target, 20L)
  # Candidate ESS values for this fixture: ESS(0) = 11^2/83, ESS(1) = 2.
  # The max is 2 at gate = 1.
  expect_equal(sel$gate, 1)
  expect_equal(sel$ess, 2)
})

test_that(".resolve_horizon errors when there are no cause-1 events", {
  time   <- c(1, 2, 3)
  status <- c(0L, 2L, 0L)
  expect_error(.resolve_horizon(horizon_quantile(0.5), time, status),
               "cause-1")
  expect_error(.resolve_horizon(horizon_ess(0.2, 5L), time, status),
               "cause-1")
})

# ---- horizon_quantile and horizon_ess ------------------------------------

test_that("horizon_quantile matches stats::quantile(..., names = FALSE)", {
  set.seed(3)
  time   <- round(runif(60, 0.5, 5), 2)
  status <- sample(0:2, 60, TRUE, prob = c(0.3, 0.5, 0.2))
  y <- cbind(time, status)
  for (q in c(0.25, 0.5, 0.75)) {
    r <- .resolve_horizon(horizon_quantile(q), time, status)
    expect_equal(r$value,
                 as.numeric(stats::quantile(y[y[, 2] == 1L, 1], q,
                                            names = FALSE)))
    expect_equal(r$source, "quantile")
    expect_equal(r$details$q, q)
  }
})

test_that("horizon_ess returns a cause-1 event time inside the selected gate", {
  set.seed(4)
  time   <- round(runif(60, 0.5, 5), 2)
  status <- sample(0:2, 60, TRUE, prob = c(0.3, 0.5, 0.2))
  r <- .resolve_horizon(horizon_ess(0.2, 5L), time, status)
  expect_equal(r$source, "ess")
  expect_true(r$value %in% time[status == 1L])
  G <- .km_censoring_fit(time, status)
  expect_true(.G_at_minus(r$value, G) >= r$details$gate)
})

test_that("horizon_ess is non-increasing in ess_frac on a simulated dataset", {
  set.seed(5)
  time   <- round(runif(100, 0.5, 5), 2)
  status <- sample(0:2, 100, TRUE, prob = c(0.3, 0.5, 0.2))
  fracs <- c(0.05, 0.10, 0.20, 0.35, 0.50, 0.70)
  taus <- vapply(fracs, function(f) {
    .resolve_horizon(horizon_ess(f, ess_min = 2L), time, status)$value
  }, 0)
  # Non-increasing: as ess_frac rises the target rises, the ESS gate
  # rises, and the horizon can only move earlier. If this ever breaks
  # on a concrete seed we want the failure, not a silent skip.
  expect_true(all(diff(taus) <= 0),
              info = paste(fracs, taus, sep = ": ", collapse = "; "))
})

# ---- Constructors: validation --------------------------------------------

test_that("ess_gate rejects malformed inputs", {
  expect_error(ess_gate(0), "ess_frac")
  expect_error(ess_gate(1.1), "ess_frac")
  expect_error(ess_gate(c(0.1, 0.2)), "ess_frac")
  expect_error(ess_gate(NA_real_), "ess_frac")
  expect_error(ess_gate(0.2, 0), "ess_min")
  expect_error(ess_gate(0.2, 1.5), "ess_min")
  expect_error(ess_gate(0.2, -1L), "ess_min")
})

test_that("ipcw_control rejects malformed inputs", {
  expect_error(ipcw_control(cens_source = "bogus"))
  expect_error(ipcw_control(stabilize = 0),    "stabilize")
  expect_error(ipcw_control(stabilize = 1),    "stabilize")
  expect_error(ipcw_control(stabilize = "x"),  "stabilize")
  expect_error(ipcw_control(stabilize = c(0.1, 0.2)), "stabilize")
  expect_error(ipcw_control(eps_keep = -1),    "eps_keep")
  expect_error(ipcw_control(eps_keep = NA_real_), "eps_keep")
  # ess_gate() is accepted.
  ok <- ipcw_control(stabilize = ess_gate(0.2, 5L))
  expect_s3_class(ok, "bhcrr_ipcw_control")
})

test_that("horizon_quantile and horizon_ess reject malformed inputs", {
  expect_error(horizon_quantile(0),    "q")
  expect_error(horizon_quantile(1),    "q")
  expect_error(horizon_quantile(c(0.3, 0.5)), "q")
  expect_error(horizon_ess(0, 5L),     "ess_frac")
  expect_error(horizon_ess(0.2, 0),    "ess_min")
})

# ---- Integration: .ipcw_fit feeds cpp_tune_scores -------------------------

test_that(".ipcw_fit + cpp_tune_scores reproduces ref_cindex and ref_brier with a numeric gate", {
  d <- make_tune_test_data(n = 50, seed = 61)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1L], 0.5,
                              type = 7, names = FALSE)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk   <- 1 - exp(-H0 * exp(d$lp))

  fit <- .ipcw_fit(d$time, d$status,
                   ipcw_control(stabilize = 0.5,
                                eps_keep = 1e-10))

  # Scoring kernel call, wolbers survival ties.
  metrics <- list(
    name      = c("wolbers", "brier"),
    type      = c("cindex", "brier"),
    competing = c("keep",   "censor"),
    weights   = c("wolbers","none"),
    truncate  = c("yes",    "no"),
    time_ties = c("survival", "survival")
  )
  out <- cpp_tune_scores(
    time = as.numeric(d$time), status = as.integer(d$status),
    lp = lp_mat, cumhaz = cumhaz, row_model = rep(0L, n),
    eval_times = horizon,
    G_times = fit$G_times, G_values = fit$G_values,
    gate = fit$gate, eps_keep = fit$eps_keep,
    metric_names = metrics$name, metric_type = metrics$type,
    competing    = metrics$competing, weights = metrics$weights,
    truncate     = metrics$truncate,  time_ties = metrics$time_ties
  )
  expect_equal(unname(out[1, "wolbers"]),
               ref_cindex(d$time, d$status, risk, horizon,
                          competing = "keep", weights = "wolbers",
                          truncate = "yes", time_ties = "survival",
                          G_times = fit$G_times, G_values = fit$G_values,
                          gate = fit$gate, eps_keep = fit$eps_keep),
               tolerance = 1e-12)
  expect_equal(unname(out[1, "brier"]),
               ref_brier(d$time, d$status, risk, horizon,
                         G_times = fit$G_times, G_values = fit$G_values,
                         gate = fit$gate, eps_keep = fit$eps_keep),
               tolerance = 1e-12)
})

test_that(".ipcw_fit with ess_gate(): kernel matches the reference at the selected gate", {
  d <- make_tune_test_data(n = 80, seed = 67)
  n <- length(d$time)
  horizon <- stats::quantile(d$time[d$status == 1L], 0.5,
                              type = 7, names = FALSE)
  H0 <- 0.5
  lp_mat <- matrix(d$lp, n, 1)
  cumhaz <- array(H0, dim = c(1, 1, 1))
  risk   <- 1 - exp(-H0 * exp(d$lp))

  fit <- .ipcw_fit(d$time, d$status,
                   ipcw_control(stabilize = ess_gate(0.2, 20L),
                                eps_keep = 1e-10))
  expect_true(is.finite(fit$gate))
  expect_false(is.na(fit$ess_met))

  metrics <- list(
    name      = "wolbers",   type = "cindex",
    competing = "keep",      weights = "wolbers",
    truncate  = "yes",       time_ties = "survival"
  )
  out <- cpp_tune_scores(
    time = as.numeric(d$time), status = as.integer(d$status),
    lp = lp_mat, cumhaz = cumhaz, row_model = rep(0L, n),
    eval_times = horizon,
    G_times = fit$G_times, G_values = fit$G_values,
    gate = fit$gate, eps_keep = fit$eps_keep,
    metric_names = metrics$name, metric_type = metrics$type,
    competing    = metrics$competing, weights = metrics$weights,
    truncate     = metrics$truncate,  time_ties = metrics$time_ties
  )
  expect_equal(unname(out[1, 1]),
               ref_cindex(d$time, d$status, risk, horizon,
                          competing = "keep", weights = "wolbers",
                          truncate = "yes", time_ties = "survival",
                          G_times = fit$G_times, G_values = fit$G_values,
                          gate = fit$gate, eps_keep = fit$eps_keep),
               tolerance = 1e-12)
})

test_that(".ipcw_fit under stabilize = \"none\" uses gate = 0 and still reports the ESS", {
  d <- make_tune_test_data(n = 50, seed = 71)
  fit <- .ipcw_fit(d$time, d$status, ipcw_control())
  expect_equal(fit$gate, 0)
  expect_true(is.na(fit$ess_target))
  expect_true(is.na(fit$ess_met))
  expect_equal(fit$d1, sum(d$status == 1L))
  # ESS at gate 0 equals the Kish ESS of all cause-1 weights.
  G <- .km_censoring_fit(d$time, d$status)
  expect_equal(fit$ess, .ess(d$time, d$status, G, 0)$ess)
})
