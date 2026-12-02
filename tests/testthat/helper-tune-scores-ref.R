# Slow pure-R references for the cpp_tune_scores() kernel. Written
# directly from the equations in design/tuning-functions.tex:
#   - reverse Kaplan-Meier G:             eq. (12)
#   - gated single-factor inverse weight: eq. (13)
#   - pair-weight and C-index:            eqs. (16)-(19)
#   - Brier score and IBS:                eqs. (20)-(21)
# Nothing here is a translation of the C++; the C++ is tested against
# these loops.

ref_G <- function(time, status) {
  cens <- as.integer(status == 0)
  fit  <- survival::survfit(survival::Surv(time, cens) ~ 1)
  list(G_times = as.numeric(fit$time), G_values = as.numeric(fit$surv))
}

ref_G_at <- function(G_times, G_values, t) {
  if (length(G_times) == 0L) return(1)
  idx <- findInterval(t, G_times)
  if (idx == 0L) 1 else G_values[idx]
}

ref_G_at_minus <- function(G_times, G_values, t) {
  if (length(G_times) == 0L) return(1)
  idx <- sum(G_times < t)
  if (idx == 0L) 1 else G_values[idx]
}

ref_inv_factor <- function(factor, gate, eps_keep) {
  if (gate > 0 && factor < gate) return(eps_keep)
  if (factor <= 0) return(0)
  1 / factor
}

ref_pair_weight <- function(weights, is_A,
                            G_Ti_minus, G_Ti, G_Tj_minus,
                            gate, eps_keep) {
  if (weights == "none") return(1)
  if (gate > 0 && G_Ti_minus < gate) return(eps_keep)
  a <- G_Ti_minus
  b <- if (weights == "wolbers") {
    if (is_A) G_Ti else G_Tj_minus
  } else {
    if (is_A) G_Ti_minus else G_Tj_minus
  }
  if (a <= 0 || b <= 0) 0 else 1 / (a * b)
}

ref_cindex <- function(time, status, risk, horizon,
                       competing = c("censor", "keep"),
                       weights   = c("none", "wolbers", "uno"),
                       truncate  = c("yes", "no"),
                       time_ties = c("survival", "strict"),
                       G_times = NULL, G_values = NULL,
                       gate = 0, eps_keep = .Machine$double.eps) {
  competing <- match.arg(competing)
  weights   <- match.arg(weights)
  truncate  <- match.arg(truncate)
  time_ties <- match.arg(time_ties)
  if (is.null(G_times)) {
    gg <- ref_G(time, status)
    G_times <- gg$G_times
    G_values <- gg$G_values
  }
  n <- length(time)
  G_Ti       <- vapply(time, function(t) ref_G_at(G_times, G_values, t), 0)
  G_Ti_minus <- vapply(time, function(t) ref_G_at_minus(G_times, G_values, t), 0)
  num <- 0; den <- 0
  keep   <- competing == "keep"
  strict <- time_ties == "strict"
  for (i in seq_len(n)) {
    if (status[i] != 1L) next
    if (truncate == "yes" && time[i] > horizon) next
    if (is.na(risk[i])) next
    Ti <- time[i]
    for (j in seq_len(n)) {
      if (j == i) next
      if (is.na(risk[j])) next
      Tj <- time[j]
      Dj <- status[j]
      is_A <- FALSE; is_B <- FALSE
      if (Tj > Ti) {
        is_A <- TRUE
      } else if (Tj == Ti) {
        if (!strict) {
          if (Dj == 0L || (Dj == 2L && !keep)) is_A <- TRUE
        }
        if (keep && Dj == 2L) is_B <- TRUE
      } else {
        if (keep && Dj == 2L) is_B <- TRUE
      }
      if (!is_A && !is_B) next
      w <- ref_pair_weight(weights, is_A,
                           G_Ti_minus[i], G_Ti[i], G_Ti_minus[j],
                           gate, eps_keep)
      if (w <= 0) next
      q <- if (risk[i] > risk[j]) 1
           else if (risk[i] < risk[j]) 0
           else 0.5
      num <- num + w * q
      den <- den + w
    }
  }
  if (den <= 0) NA_real_ else num / den
}

ref_brier <- function(time, status, risk_t, t,
                      G_times = NULL, G_values = NULL,
                      gate = 0, eps_keep = .Machine$double.eps) {
  if (is.null(G_times)) {
    gg <- ref_G(time, status)
    G_times <- gg$G_times
    G_values <- gg$G_values
  }
  n <- length(time)
  G_Ti_minus <- vapply(time, function(tt) ref_G_at_minus(G_times, G_values, tt), 0)
  G_t <- ref_G_at(G_times, G_values, t)
  total <- 0; n_E <- 0L
  for (i in seq_len(n)) {
    if (is.na(risk_t[i])) next
    n_E <- n_E + 1L
    if (time[i] <= t && status[i] == 0L) next
    factor <- if (time[i] <= t) G_Ti_minus[i] else G_t
    w <- ref_inv_factor(factor, gate, eps_keep)
    if (w <= 0) next
    N1 <- if (time[i] <= t && status[i] == 1L) 1 else 0
    total <- total + w * (N1 - risk_t[i])^2
  }
  if (n_E == 0L) NA_real_ else total / n_E
}

ref_ibs <- function(time, status, risk_matrix, eval_times,
                    G_times = NULL, G_values = NULL,
                    gate = 0, eps_keep = .Machine$double.eps) {
  # risk_matrix: n x K, risk_matrix[i, k] = F_hat(u_k | x_i).
  if (is.null(G_times)) {
    gg <- ref_G(time, status)
    G_times <- gg$G_times
    G_values <- gg$G_values
  }
  K <- length(eval_times)
  bs <- vapply(seq_len(K), function(k) {
    ref_brier(time, status, risk_matrix[, k], eval_times[k],
              G_times, G_values, gate, eps_keep)
  }, 0)
  if (any(is.na(bs))) return(NA_real_)
  tau <- eval_times[K]
  prev_t <- 0; prev_bs <- 0; ibs <- 0
  for (k in seq_len(K)) {
    t <- eval_times[k]
    ibs <- ibs + 0.5 * (t - prev_t) * (bs[k] + prev_bs)
    prev_t <- t; prev_bs <- bs[k]
  }
  ibs / tau
}

# Small simulator with ties in both times and risk scores and all three
# status codes. Times are rounded to 0.01 so that distinct times stay
# at least 1e-2 apart, which keeps wolbers_c()'s `T - 1e-8` left-limit
# trick safe.
make_tune_test_data <- function(n = 60, p = 3, seed = 7) {
  set.seed(seed)
  x      <- matrix(rnorm(n * p), n, p)
  time   <- round(runif(n, 0.4, 3.0), 2)
  status <- sample(0:2, n, replace = TRUE, prob = c(0.25, 0.55, 0.20))
  beta   <- runif(p, -0.5, 0.5)
  lp_vec <- as.numeric(x %*% beta)
  # Introduce ties in risk by rounding the linear predictor.
  lp_vec <- round(lp_vec, 1)
  list(x = x, time = time, status = as.integer(status),
       lp = lp_vec, beta = beta)
}

# Build the (lp, cumhaz, risk) stack for a given M and a chosen baseline
# schedule `m_factor`. Returns:
#   lp      : n x J numeric
#   cumhaz  : K x J x M numeric array; cumhaz[k, j, m] = m_factor[m] * k_haz[k]
#   row_model : 0-based model index per row
#   risk_eval : n x K risk matrix at eval_times (per-row model honoured)
#   risk_horizon : n-vector at eval_times[K]
build_lp_cumhaz <- function(lp_mat, eval_times, m_factor, row_model,
                             k_haz = NULL) {
  n <- nrow(lp_mat); J <- ncol(lp_mat)
  K <- length(eval_times); M <- length(m_factor)
  if (is.null(k_haz)) k_haz <- eval_times * 0.3
  stopifnot(length(k_haz) == K, length(row_model) == n,
            all(row_model >= 0L), all(row_model < M))
  cumhaz <- array(0, dim = c(K, J, M))
  for (m in seq_len(M)) {
    for (j in seq_len(J)) {
      cumhaz[, j, m] <- m_factor[m] * k_haz
    }
  }
  risk_eval <- matrix(NA_real_, n, K)
  for (i in seq_len(n)) {
    m <- row_model[i] + 1L
    for (k in seq_len(K)) {
      H <- cumhaz[k, 1, m]
      risk_eval[i, k] <- 1 - exp(-H * exp(lp_mat[i, 1]))
    }
  }
  list(lp = lp_mat, cumhaz = cumhaz, row_model = row_model,
       risk_eval = risk_eval, risk_horizon = risk_eval[, K])
}
