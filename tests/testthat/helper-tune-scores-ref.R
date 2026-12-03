# Slow pure-R references for the cpp_tune_scores() kernel. Written
# directly from the equations in design/tuning-functions.tex, found by
# \label (never by counted number):
#   - reverse Kaplan-Meier G:             eq:rkm
#   - weight factors and gate rule:       def:factor and the following
#                                         "Gate rule" paragraph (sec:ipcw)
#   - pair-weight and C-index:            eq:Aij, eq:Bij, eq:pairw, eq:cindex
#   - Brier score and IBS:                eq:brier, eq:ibs
#   - row-wise CIF (per subject):         eq:rowcif
# Nothing here is a translation of the C++; the C++ is tested against
# these loops.
#
# -------------------------------------------------------------------------
# Indices used in this file (named consistently with
# design/tuning-functions.tex):
#   i -- row (subject) of the evaluation set; matches the index case in
#        the C-index sums and the row loop in ref_brier(). Symbol: i.
#   j -- IN ref_cindex(): the comparison subject, j != i. Symbol: j.
#        IN build_lp_cumhaz() and the kernel-facing arrays: the tuning
#        pair (column of lp, 2nd dim of cumhaz, column of risk_horizon).
#        Symbol in the tex: j (as in h_j = (s_0^{(j)}, s_1^{(j)})). The
#        letter is reused because each function's local scope is small
#        enough that only one meaning is ever active at once.
#   k -- evaluation time u_k (1st dim of cumhaz, 2nd dim of risk_eval,
#        element of eval_times). Symbol: k; u_K = tau is the horizon.
#   m -- fitted model that predicted a row (3rd dim of cumhaz).
#        0-based in row_model; 1-based inside R loops (m = row_model + 1).
#        Symbol in the tex: m(i).
#   L -- number of metrics in one kernel call. Symbol: not in the tex.
#   n -- number of rows in the evaluation set. Symbol: n (= |E|).
# -------------------------------------------------------------------------

# Reverse Kaplan-Meier of the censoring distribution.
# No index variable of its own; returns the step function
# (G_times, G_values) shared by every subsequent index.
ref_G <- function(time, status) {
  cens <- as.integer(status == 0)
  fit  <- survival::survfit(survival::Surv(time, cens) ~ 1)
  list(G_times = as.numeric(fit$time), G_values = as.numeric(fit$surv))
}

# G at time t (right-continuous). t is a scalar; k implicit is the
# largest G_times index at or before t.
ref_G_at <- function(G_times, G_values, t) {
  if (length(G_times) == 0L) return(1)
  idx <- findInterval(t, G_times)
  if (idx == 0L) 1 else G_values[idx]
}

# G(t-) (left limit). Same t scalar; the implicit index is the largest
# G_times index strictly below t.
ref_G_at_minus <- function(G_times, G_values, t) {
  if (length(G_times) == 0L) return(1)
  idx <- sum(G_times < t)
  if (idx == 0L) 1 else G_values[idx]
}

# Single-factor gated inverse weight. `factor` is one value of G(.);
# used by the Brier reference where each row has one factor.
ref_inv_factor <- function(factor, gate, eps_keep) {
  if (gate > 0 && factor < gate) return(eps_keep)
  if (factor <= 0) return(0)
  1 / factor
}

# Two-factor gated pair weight (tex "Weight factor" definition). `is_A`
# selects between the type-A and type-B factor pairs; i and j in the
# arguments are the index case and its comparison subject in the
# C-index sum.
ref_pair_weight <- function(weights, is_A,
                            G_Ti_minus, G_Ti, G_Tj_minus,
                            gate, eps_keep) {
  # Gate rule per design/tuning-functions.tex sec:ipcw (def:factor and
  # the "Gate rule" paragraph): with gate > 0
  # the whole weight collapses to eps_keep when ANY factor is below
  # gate. The pair weight has two factors (wolbers A: G(T_i-), G(T_i);
  # wolbers B / uno B: G(T_i-), G(T_j-); uno A: G(T_i-) twice). Without
  # a gate, a zero factor gives weight 0 and the pair is skipped.
  if (weights == "none") return(1)
  a <- G_Ti_minus
  b <- if (weights == "wolbers") {
    if (is_A) G_Ti else G_Tj_minus
  } else {
    if (is_A) G_Ti_minus else G_Tj_minus
  }
  if (gate > 0 && (a < gate || b < gate)) return(eps_keep)
  if (a <= 0 || b <= 0) 0 else 1 / (a * b)
}

# General pairwise C-index (eqs. eq:Aij, eq:Bij, eq:pairw, eq:cindex).
# Index conventions:
#   i -- index case (cause-1 event, optionally restricted by truncate).
#   j -- comparison subject, j != i.
# With .return_detail = TRUE, returns list(C, pairs) where `pairs` is a
# data.frame of every comparable (i, j) with its weight w and credit q;
# used by the tie-case test to assert the kept weights are bounded by
# gate^-2.
ref_cindex <- function(time, status, risk, horizon,
                       competing = c("censor", "keep"),
                       weights   = c("none", "wolbers", "uno"),
                       truncate  = c("yes", "no"),
                       time_ties = c("survival", "strict"),
                       G_times = NULL, G_values = NULL,
                       gate = 0, eps_keep = .Machine$double.eps,
                       .return_detail = FALSE) {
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
  rows <- if (.return_detail)
    list(i = integer(), j = integer(), is_A = logical(), is_B = logical(),
         w = numeric(), q = numeric())
  else NULL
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
      if (.return_detail) {
        rows$i    <- c(rows$i, i)
        rows$j    <- c(rows$j, j)
        rows$is_A <- c(rows$is_A, is_A)
        rows$is_B <- c(rows$is_B, is_B)
        rows$w    <- c(rows$w, w)
        rows$q    <- c(rows$q, q)
      }
    }
  }
  C <- if (den <= 0) NA_real_ else num / den
  if (.return_detail) list(C = C, pairs = as.data.frame(rows)) else C
}

# IPCW cause-1 Brier at a single time t (eq:brier). i indexes rows of
# the evaluation set.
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

# IBS (eq:ibs). k indexes the trapezoid evaluation times; the row index
# of risk_matrix is i, the column is k.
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
# trick safe. i indexes rows (subjects).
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

# Build the (lp, cumhaz, risk) stack for one call to the kernel, with
# J tuning pairs, K evaluation times and M fitted models:
#
#   cumhaz[k, j, m] = m_factor[m] * j_factor[j] * k_haz[k]
#
# Indices used here (all match the kernel's `cumhaz` layout and the tex
# notation):
#   i -- row (subject). Length n = nrow(lp_mat).
#   j -- tuning pair (column of lp_mat, 2nd dim of cumhaz, column of
#        risk_horizon, 3rd dim of risk_eval). Length J = ncol(lp_mat).
#   k -- evaluation time u_k (1st dim of cumhaz, 2nd dim of risk_eval,
#        element of eval_times). Length K = length(eval_times).
#   m -- fitted model (3rd dim of cumhaz). 0-based in row_model,
#        1-based inside R loops.
#
# Returns a list with:
#   lp           -- the input n x J numeric matrix
#   cumhaz       -- K x J x M numeric array
#   row_model    -- the input 0-based vector of length n
#   risk_eval    -- n x K x J array; risk_eval[i, k, j] = F_hat at (u_k,
#                   row i, pair j, model m(i))
#   risk_horizon -- n x J matrix equal to risk_eval[, K, ]
build_lp_cumhaz <- function(lp_mat, eval_times, m_factor, row_model,
                            j_factor = rep(1, ncol(lp_mat)),
                            k_haz = NULL) {
  n <- nrow(lp_mat); J <- ncol(lp_mat)
  K <- length(eval_times); M <- length(m_factor)
  if (is.null(k_haz)) k_haz <- eval_times * 0.3
  stopifnot(length(k_haz) == K, length(row_model) == n,
            all(row_model >= 0L), all(row_model < M),
            length(j_factor) == J, length(m_factor) == M)
  cumhaz <- array(0, dim = c(K, J, M))
  for (m in seq_len(M)) {
    for (j in seq_len(J)) {
      cumhaz[, j, m] <- m_factor[m] * j_factor[j] * k_haz
    }
  }
  risk_eval <- array(NA_real_, dim = c(n, K, J))
  for (j in seq_len(J)) {
    for (i in seq_len(n)) {
      m <- row_model[i] + 1L
      lp_ij <- lp_mat[i, j]
      for (k in seq_len(K)) {
        H <- cumhaz[k, j, m]
        risk_eval[i, k, j] <- 1 - exp(-H * exp(lp_ij))
      }
    }
  }
  risk_horizon <- matrix(NA_real_, n, J)
  for (j in seq_len(J)) risk_horizon[, j] <- risk_eval[, K, j]
  list(lp = lp_mat, cumhaz = cumhaz, row_model = row_model,
       risk_eval = risk_eval, risk_horizon = risk_horizon)
}
