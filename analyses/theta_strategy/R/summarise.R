# analyses/theta_strategy/R/summarise.R -- compact tables from one fit
#
# OWNS
#   .ts_pip(beta, s0, s1, theta)            P(slab | beta), computed on the log-odds scale
#   .ts_slab_threshold(s0, s1, theta)       |beta| at which P(slab | beta) = 0.5
#   .ts_log_M(beta, s0, s1, p, a, b)        log of the collapse multiplier M (collapse.tex)
#   .ts_jaccard(a, b)                       support overlap; 1 when both are empty
#   .ts_bind(dfs)                           rbind with NA fill for missing columns
#   ts_cindex(beta, x, y, tau)              Wolbers IPCW C-index of the linear
#                                           predictor x %*% beta at horizon tau
#   ts_ref_row(ref, s0, cell_id, truth)     one row describing the reference lasso
#   ts_summarise_cell(res, cell, ref, dat, a)
#                                           list(fit = 1 row, path = 1 row per EM
#                                           iteration, coefs = 1 row per kept coef)
#
# SLAB OR SPIKE
#   A nonzero coefficient is "slab" when P(slab | beta_j) >= 0.5, evaluated at the
#   FINAL beta and at fit$theta: the theta the next E-step would use. The same
#   definition is used for every rule, so the classification is comparable across
#   rules even though the rules time their theta updates differently (expected
#   and expected_clamp form theta from the PIPs at beta^(t-1); count forms it from
#   the support of beta^(t)).
#
# OUTCOME (per fit)
#   null       no nonzero coefficients
#   collapsed  nonzero coefficients, all on the spike side
#   escaped    at least one coefficient on the slab side
#
# PATH INDEXING (fit_ssl_psdh stores Initial + one column per EM iteration)
#   iteration t uses theta_path[t] in its E-step at betas_path[, t] (= beta^(t-1)),
#   runs the M-step to get betas_path[, t + 1] (= beta^(t)), and then produces
#   theta_path[t + 1].
#     theta_used  = theta_path[t]
#     theta_next  = theta_path[t + 1]
#     n_slab      classified at (beta^(t), theta_next), the same as the final rule
#     log_M       log M evaluated at beta^(t-1), the beta the E-step saw. Under the
#                 expected rules, with theta small and a = 1,
#                 theta_next ~= theta_used * M, so log_ratio_obs ~= log_M.
#                 That linearization is the one derived in collapse.tex. It is
#                 also recorded for count, where it has no predictive meaning.

# Both are vectorized over every argument (pmin/pmax, not min/max).
.ts_pip <- function(beta, s0, s1, theta) {
  theta <- pmin(pmax(theta, 1e-300), 1 - 1e-16)
  stats::plogis(log(theta) - log1p(-theta) + log(s0 / s1) +
                abs(beta) * (1 / s0 - 1 / s1))
}

.ts_slab_threshold <- function(s0, s1, theta) {
  theta <- pmin(pmax(theta, 1e-300), 1 - 1e-16)
  pmax(0, (log(s1 / s0) + log1p(-theta) - log(theta)) / (1 / s0 - 1 / s1))
}

# log( sum_j psi1(beta_j)/psi0(beta_j) / (p + a + b - 2) ) with Laplace psi_k of
# scale s_k, so psi1/psi0 = (s0/s1) exp(|beta| (1/s0 - 1/s1)). Log-sum-exp keeps
# it finite when a coefficient is large.
.ts_log_M <- function(beta, s0, s1, p, a, b) {
  lr <- log(s0 / s1) + abs(beta) * (1 / s0 - 1 / s1)
  mx <- max(lr)
  mx + log(sum(exp(lr - mx))) - log(p + a + b - 2)
}

# rbind data frames whose column sets differ (an errored fit has fewer columns);
# missing columns are filled with NA. NULL entries are dropped.
.ts_bind <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  if (!length(dfs)) return(NULL)
  cols <- unique(unlist(lapply(dfs, names)))
  dfs <- lapply(dfs, function(d) {
    for (m in setdiff(cols, names(d))) d[[m]] <- NA
    d[cols]
  })
  out <- do.call(rbind, dfs)
  rownames(out) <- NULL
  out
}

# wolbers_c() is rank based and the predicted CIF at tau is a monotone function
# of the linear predictor, so scoring the linear predictor gives the same value
# as scoring predict.ssl_psdh() (the same argument sim/R/score.r makes for the
# comparators). A null fit has a constant predictor; whatever wolbers_c returns
# for all-tied scores is kept as is.
ts_cindex <- function(beta, x, y, tau) {
  if (is.null(beta) || anyNA(beta)) return(NA_real_)
  lp <- drop(x %*% beta)
  tryCatch(as.numeric(wolbers_c(y_true = y, risk_score = lp,
                                evaluation_time = tau)),
           error = function(e) NA_real_)
}

.ts_jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) return(1)
  length(intersect(a, b)) / length(u)
}

ts_ref_row <- function(ref, s0, cell_id, truth) {
  nz <- which(ref$beta != 0)
  data.frame(run_id    = cell_id$run_id,
             seed      = cell_id$seed,
             s0        = s0,
             n_nonzero = length(nz),
             tp        = sum(nz %in% truth),
             fp        = sum(!nz %in% truth),
             converged = ref$converged,
             seconds   = ref$seconds,
             stringsAsFactors = FALSE)
}

ts_summarise_cell <- function(res, cell, ref, dat, a) {
  truth     <- dat$truth
  beta_true <- dat$beta1
  id <- data.frame(run_id  = cell$run_id,
                   seed    = cell$seed,
                   rule    = cell$rule,
                   b_label = cell$b_label,
                   b       = cell$b,
                   s0      = cell$s0,
                   s1      = cell$s1,
                   stringsAsFactors = FALSE)

  fit <- res$fit
  if (inherits(fit, "error")) {
    row <- cbind(id, theta0 = cell$theta0, outcome = NA_character_,
                 seconds = res$seconds,
                 n_warnings = length(res$warnings),
                 warnings = paste(res$warnings, collapse = " | "),
                 error = conditionMessage(fit),
                 stringsAsFactors = FALSE)
    return(list(fit = row, path = NULL, coefs = NULL))
  }

  s0    <- fit$ss[1]
  s1    <- fit$ss[2]
  beta  <- as.numeric(fit$coefficients$Estimate)
  vars  <- as.character(fit$coefficients$Variable)
  p     <- length(beta)
  theta <- fit$theta

  nz        <- which(beta != 0)
  pip_final <- .ts_pip(beta, s0, s1, theta)
  slab      <- nz[pip_final[nz] >= 0.5]
  spike     <- setdiff(nz, slab)
  ref_nz    <- which(ref$beta != 0)

  bp    <- as.matrix(fit$betas_path)
  th    <- as.numeric(fit$theta_path)
  n_it  <- min(ncol(bp) - 1L, length(th) - 1L)
  conv  <- isTRUE(fit$conv)

  outcome <- if (!length(nz)) "null"
             else if (!length(slab)) "collapsed"
             else "escaped"

  row <- cbind(id,
    theta0           = cell$theta0,
    theta_final      = theta,
    theta_min        = min(th),
    conv             = conv,
    n_iter           = n_it,
    hit_maxit        = !conv && n_it >= cell$maxit,
    inner_fail       = !conv && n_it <  cell$maxit,
    n_nonzero        = length(nz),
    n_slab           = length(slab),
    n_spike          = length(spike),
    tp               = sum(nz %in% truth),
    fp               = sum(!nz %in% truth),
    fn               = length(truth) - sum(nz %in% truth),
    tp_slab          = sum(slab %in% truth),
    fp_slab          = sum(!slab %in% truth),
    tp_spike         = sum(spike %in% truth),
    fp_spike         = sum(!spike %in% truth),
    slab_threshold   = .ts_slab_threshold(s0, s1, theta),
    outcome          = outcome,
    ref_n_nonzero    = length(ref_nz),
    jaccard_ref      = .ts_jaccard(nz, ref_nz),
    same_support_ref = setequal(nz, ref_nz),
    l2_ref           = sqrt(sum((beta - ref$beta)^2)),
    maxabs_ref       = max(abs(beta - ref$beta)),
    l2_truth         = sqrt(sum((beta - beta_true)^2)),
    seconds          = res$seconds,
    n_warnings       = length(res$warnings),
    warnings         = paste(res$warnings, collapse = " | "),
    error            = NA_character_,
    stringsAsFactors = FALSE)

  path <- NULL
  if (n_it >= 1L) {
    it <- seq_len(n_it)
    path <- data.frame(
      iter       = it,
      theta_used = th[it],
      theta_next = th[it + 1L],
      n_nonzero  = vapply(it, function(t) sum(bp[, t + 1L] != 0), integer(1)),
      n_slab     = vapply(it, function(t) {
        bt <- bp[, t + 1L]
        sum(bt != 0 & .ts_pip(bt, s0, s1, th[t + 1L]) >= 0.5)
      }, integer(1)),
      tp         = vapply(it, function(t) sum(which(bp[, t + 1L] != 0) %in% truth),
                          integer(1)),
      log_M      = vapply(it, function(t)
        .ts_log_M(bp[, t], s0, s1, p, a, cell$b), numeric(1)))
    path$log_ratio_obs <- log(path$theta_next) - log(path$theta_used)
    path <- cbind(id[rep(1L, n_it), , drop = FALSE], path)
    rownames(path) <- NULL
  }

  keep  <- sort(unique(c(nz, ref_nz, truth)))
  coefs <- cbind(id[rep(1L, length(keep)), , drop = FALSE],
    variable       = vars[keep],
    j              = keep,
    true_active    = keep %in% truth,
    beta_true      = beta_true[keep],
    beta_hat       = beta[keep],
    beta_ref       = ref$beta[keep],
    pip_final      = pip_final[keep],
    pip_used       = as.numeric(fit$pips)[keep],
    penalty_weight = as.numeric(fit$penalty.factor)[keep],
    origin         = ifelse(beta[keep] == 0, NA_character_,
                            ifelse(pip_final[keep] >= 0.5, "slab", "spike")),
    stringsAsFactors = FALSE)
  rownames(coefs) <- NULL

  list(fit = row, path = path, coefs = coefs)
}
