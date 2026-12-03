# Tests for R/tune_metrics.r (the scoring front end) and for
# .baseline_cumhaz() in R/predict.r.

# ---- Baseline cumulative hazard: bit-identical to the old .predict_cif ---
#
# Verbatim copy of the pre-refactor .predict_cif() body so this test is
# locked to the exact arithmetic that .baseline_cumhaz() now performs
# per time point (sum over the stored order, no cumsum over sorted
# times).
.predict_cif_pre_refactor <- function(object, newx, prediction_time) {
  beta <- as.vector(object$final_model_object$coef)
  lp <- as.vector(newx %*% beta)

  base_haz_jumps <- object$final_model_object$breslowJump[, 2]
  failure_times <- object$final_model_object$uftime

  valid_indices <- which(failure_times <= prediction_time)
  if (length(valid_indices) == 0) {
    cum_base_haz <- 0
  } else {
    cum_base_haz <- sum(base_haz_jumps[valid_indices])
  }
  1 - exp(- cum_base_haz * exp(lp))
}

# Small fit reused across tests. Keep fast: n = 60, p = 8, zero init.
.small_fit <- function(seed = 20261202) {
  dat <- make_ssl_fixture_data(n = 60, p = 8, seed = seed)
  split <- seq_len(40)
  fit <- suppressWarnings(fit_ssl_psdh(
    x = dat$x[split, , drop = FALSE],
    y = dat$y[split, , drop = FALSE],
    init_method = "zero",
    ss = c(0.1, 5),
    maxit = 50
  ))
  list(fit = fit,
       x_test = dat$x[-split, , drop = FALSE],
       y_test = dat$y[-split, , drop = FALSE])
}

test_that(".baseline_cumhaz reproduces the pre-refactor .predict_cif bit-for-bit", {
  bundle <- .small_fit()
  fit <- bundle$fit; x_test <- bundle$x_test
  uft <- fit$final_model_object$uftime
  times <- c(min(uft) / 2, min(uft), (min(uft) + max(uft)) / 2,
             max(uft), max(uft) * 2)
  for (t in times) {
    expect_identical(predict(fit, x_test, prediction_time = t),
                     .predict_cif_pre_refactor(fit, x_test, t),
                     info = sprintf("t = %g", t))
  }
})

test_that(".baseline_cumhaz vector form equals per-time .predict_cif sums", {
  bundle <- .small_fit()
  fit <- bundle$fit
  uft <- fit$final_model_object$uftime
  times <- c(min(uft) / 2, min(uft), (min(uft) + max(uft)) / 2,
             max(uft), max(uft) * 2)
  expected <- vapply(times, function(t) {
    jumps <- fit$final_model_object$breslowJump[, 2]
    idx   <- which(uft <= t)
    if (length(idx) == 0) 0 else sum(jumps[idx])
  }, numeric(1))
  expect_identical(.baseline_cumhaz(fit, times), expected)
})

# ---- Registry and .resolve_metrics ---------------------------------------

test_that(".tune_metrics() registry has valid kernel factors for every entry", {
  reg <- .tune_metrics()
  expect_true(all(c("harrell", "wolbers", "brier", "ibs") %in% names(reg)))
  for (nm in names(reg)) {
    m <- reg[[nm]]
    expect_true(m$type %in% c("cindex", "brier", "ibs"), info = nm)
    expect_true(m$direction %in% c("max", "min"),        info = nm)
    expect_true(m$needs %in% c("horizon", "grid"),       info = nm)
    if (m$type == "cindex") {
      expect_true(m$competing %in% c("censor", "keep"),      info = nm)
      expect_true(m$weights   %in% c("none", "wolbers", "uno"), info = nm)
      expect_true(is.logical(m$truncate),                    info = nm)
      expect_true(m$time_ties %in% c("survival", "strict"),  info = nm)
    }
  }
})

test_that(".resolve_metrics produces parallel vectors and respects time_ties override", {
  r <- .resolve_metrics(c("wolbers", "harrell", "brier", "ibs"))
  expect_equal(r$metric_names, c("wolbers", "harrell", "brier", "ibs"))
  expect_equal(r$metric_type,  c("cindex",  "cindex",  "brier", "ibs"))
  expect_equal(r$time_ties,    c("survival","survival","survival","survival"))

  r2 <- .resolve_metrics(c("wolbers", "harrell", "brier", "ibs"),
                         time_ties = "strict")
  expect_equal(r2$time_ties[1:2], c("strict", "strict"))
  # Brier / IBS still carry the placeholder the kernel ignores.
  expect_equal(r2$time_ties[3:4], c("survival", "survival"))
})

test_that(".resolve_metrics rejects unknown metrics, duplicates, and bad time_ties", {
  expect_error(.resolve_metrics(character(0)), "character")
  expect_error(.resolve_metrics("bogus"), "Unknown")
  expect_error(.resolve_metrics(c("wolbers", "wolbers")), "duplicates")
  expect_error(.resolve_metrics("wolbers", time_ties = "bad"), "time_ties")
})

# ---- .tune_eval_times ----------------------------------------------------

test_that(".tune_eval_times returns horizon alone when no metric needs a grid", {
  expect_equal(.tune_eval_times(5, "wolbers"), 5)
  expect_equal(.tune_eval_times(5, c("harrell", "brier")), 5)
})

test_that(".tune_eval_times uses eval_n equally spaced points when IBS requested", {
  evt <- .tune_eval_times(4, c("ibs"), eval_n = 8L)
  expect_equal(length(evt), 8L)
  expect_equal(evt[1],  4 / 8)
  expect_equal(evt[8],  4)
  expect_true(all(diff(evt) > 0))
})

test_that(".tune_eval_times respects a user eval_times, appending horizon if absent", {
  evt <- .tune_eval_times(5, c("ibs"), eval_times = c(1, 2, 3))
  expect_equal(evt, c(1, 2, 3, 5))
  evt2 <- .tune_eval_times(5, c("ibs"), eval_times = c(1, 2, 5))
  expect_equal(evt2, c(1, 2, 5))
})

test_that(".tune_eval_times validation errors", {
  expect_error(.tune_eval_times(0, "wolbers"),       "horizon")
  expect_error(.tune_eval_times(5, character(0)),    "metrics")
  expect_error(.tune_eval_times(5, "bogus"),         "Unknown")
  expect_error(.tune_eval_times(5, "ibs",
                                eval_times = c(3, 2, 1)),
               "increasing")
  expect_error(.tune_eval_times(5, "ibs",
                                eval_times = c(1, 2, 10)),
               "horizon")
  expect_error(.tune_eval_times(5, "ibs",
                                eval_times = c(-1, 1)),
               "positive")
  expect_error(.tune_eval_times(5, "ibs", eval_n = 2.5), "eval_n")
})

# ---- bhcrr_score integration --------------------------------------------

test_that("bhcrr_score wolbers matches wolbers_c under strict ties and scalar horizon", {
  bundle <- .small_fit()
  fit <- bundle$fit; x_test <- bundle$x_test; y_test <- bundle$y_test
  horizon <- stats::quantile(y_test[, 1][y_test[, 2] == 1L], 0.5,
                              type = 7, names = FALSE)
  risk <- predict(fit, x_test, prediction_time = horizon)

  s <- bhcrr_score(fit, x_test, y_test, horizon,
                    metrics = "wolbers", time_ties = "strict",
                    ipcw = ipcw_control())
  expect_equal(unname(s[["wolbers"]]),
               wolbers_c(y_test, risk, horizon),
               tolerance = 1e-12)
  expect_equal(attr(s, "horizon")$source, "supplied")
  expect_equal(attr(s, "gate"), 0)
})

test_that("bhcrr_score harrell matches survival::concordance on test rows", {
  skip_if_not_installed("survival")
  bundle <- .small_fit()
  fit <- bundle$fit; x_test <- bundle$x_test; y_test <- bundle$y_test
  horizon <- max(y_test[, 1]) * 2  # unused for harrell (truncate = no)
  risk <- predict(fit, x_test, prediction_time = horizon)
  cc <- survival::concordance(
    survival::Surv(y_test[, 1], y_test[, 2] == 1) ~ risk,
    reverse = TRUE
  )$concordance

  s <- bhcrr_score(fit, x_test, y_test, horizon,
                    metrics = "harrell")
  expect_equal(unname(s[["harrell"]]), cc, tolerance = 1e-12)
})

test_that("bhcrr_score brier and ibs match ref_brier / ref_ibs", {
  bundle <- .small_fit()
  fit <- bundle$fit; x_test <- bundle$x_test; y_test <- bundle$y_test
  horizon <- stats::quantile(y_test[, 1][y_test[, 2] == 1L], 0.5,
                              type = 7, names = FALSE)
  s <- bhcrr_score(fit, x_test, y_test, horizon,
                    metrics = c("brier", "ibs"),
                    eval_n = 10L)
  gg <- ref_G(y_test[, 1], y_test[, 2])

  # Brier at the horizon, reference built from predict(fit, ..., horizon).
  risk_tau <- predict(fit, x_test, prediction_time = horizon)
  expect_equal(unname(s[["brier"]]),
               ref_brier(y_test[, 1], y_test[, 2], risk_tau, horizon,
                         G_times = gg$G_times, G_values = gg$G_values),
               tolerance = 1e-12)

  # IBS over the same grid bhcrr_score built internally.
  evt <- .tune_eval_times(horizon, c("brier", "ibs"), eval_n = 10L)
  risk_mat <- vapply(evt,
                     function(t) predict(fit, x_test, prediction_time = t),
                     numeric(nrow(x_test)))
  expect_equal(unname(s[["ibs"]]),
               ref_ibs(y_test[, 1], y_test[, 2], risk_mat, evt,
                       G_times = gg$G_times, G_values = gg$G_values),
               tolerance = 1e-12)
})

test_that("horizon_from controls which y resolves a horizon strategy", {
  bundle <- .small_fit()
  fit <- bundle$fit; x_test <- bundle$x_test; y_test <- bundle$y_test
  strat <- horizon_quantile(0.5)

  s_train <- bhcrr_score(fit, x_test, y_test, horizon = strat,
                          metrics = "wolbers", horizon_from = "train")
  s_new   <- bhcrr_score(fit, x_test, y_test, horizon = strat,
                          metrics = "wolbers", horizon_from = "new")
  expect_equal(attr(s_train, "horizon")$value,
               .resolve_horizon(strat, fit$y[, 1], as.integer(fit$y[, 2]))$value)
  expect_equal(attr(s_new,   "horizon")$value,
               .resolve_horizon(strat, y_test[, 1], as.integer(y_test[, 2]))$value)
})

test_that("ipcw$cens_source controls which rows G is fit on", {
  bundle <- .small_fit()
  fit <- bundle$fit; x_test <- bundle$x_test; y_test <- bundle$y_test
  horizon <- 2
  s_eval  <- bhcrr_score(fit, x_test, y_test, horizon = horizon,
                          metrics = "wolbers",
                          ipcw = ipcw_control(cens_source = "eval"))
  s_train <- bhcrr_score(fit, x_test, y_test, horizon = horizon,
                          metrics = "wolbers",
                          ipcw = ipcw_control(cens_source = "train"))
  G_eval  <- .ipcw_fit(y_test[, 1], as.integer(y_test[, 2]), ipcw_control())
  G_train <- .ipcw_fit(fit$y[, 1],  as.integer(fit$y[, 2]),  ipcw_control())
  risk    <- predict(fit, x_test, prediction_time = horizon)
  expect_equal(unname(s_eval[["wolbers"]]),
               ref_cindex(y_test[, 1], y_test[, 2], risk, horizon,
                          competing = "keep", weights = "wolbers",
                          truncate = "yes", time_ties = "survival",
                          G_times = G_eval$G_times, G_values = G_eval$G_values),
               tolerance = 1e-12)
  expect_equal(unname(s_train[["wolbers"]]),
               ref_cindex(y_test[, 1], y_test[, 2], risk, horizon,
                          competing = "keep", weights = "wolbers",
                          truncate = "yes", time_ties = "survival",
                          G_times = G_train$G_times, G_values = G_train$G_values),
               tolerance = 1e-12)
})

# Kept skipped until a riskRegression comparison is wired up: riskRegression
# expects a `prodlim::Hist()` LHS and a matrix-valued predicted-risk column
# in a specific shape, and getting those exactly right for a single scored
# time point is more plumbing than this test warrants. The ref_brier() path
# above is the authoritative check against the eq:brier formula; the
# riskRegression comparison would be a cross-package sanity check only.
# If you want this live, point me at a short recipe and I'll wire it up
# rather than guessing at its contract.
test_that("brier at horizon matches riskRegression::Score (if installed)", {
  skip("Not wired up; see comment above the test block.")
})
