# R/cv_grid_diagnostics2.r -- curvature-aware s0 grid diagnostics for the
# Fine-Gray spike-and-slab lasso
#
# WHY THIS FILE EXISTS
#   The zero-gap helpers in cv_grid_diagnostics.r (s0_upper_range, c_plus,
#   zero_gap) are Rockova & George (2018), Section 2.1, transplanted from the
#   linear model. There the coordinate-wise curvature of the loss is
#   ||X_j||^2 = n, a constant. In the Fine-Gray pseudo-partial likelihood the
#   coordinate-wise curvature is
#
#       H_jj(beta) = sum over cause-1 events i of Var_{pi_i(beta)}(x_j | R_i),
#       pi_ik(beta) proportional to w_ik exp(eta_k),
#
#   a weighted risk-set variance that depends on the whole linear predictor
#   (including beta_j itself) and on the IPCW weights w_ik. Its infimum over
#   beta is 0, so no beta-free bound like lambda0 - lambda1 <= 2 sqrt(n)
#   exists. What does exist is H_jj evaluated at a point, and at beta = 0 it is
#   a data-only quantity. Its scale is roughly the number of cause-1 events d,
#   not n, which is why the n-based helpers misplace the convex end of the
#   grid.
#
# WHAT IT COMPUTES (all on the s scale used by fit_ssl_psdh: lambda = 1/s)
#   bhcrr_fg_curvature(x, y, beta)   score U_j and curvature H_jj at beta
#                                    (default beta = 0), replicating
#                                    fastcmprsk's risk sets, IPCW and Breslow
#                                    ties exactly.
#   bhcrr_s0_bounds(curv, s1, theta) per theta, the s0 values that bound the
#                                    informative part of the s0 axis:
#        s0_convex_all   above this every coordinate subproblem at beta is
#                        concave (lambda0 - lambda1 <= 2 sqrt(min_j H_jj)).
#                        Analog of Rockova's first-rung condition.
#        s0_convex_med   same with the median H_jj.
#        s0_convex_n     what the n-based rule s0_upper_range() gives, for
#                        comparison.
#        s0_stuck        below this, max_j |U_j| <= lambda*_theta(0): beta is
#                        a fixed point of the EM (the M-step is a convex
#                        weighted lasso, so this KKT check is exact, not an
#                        approximation). Evaluated at beta = 0 with the theta
#                        the E-step uses, this is where a null-initialized fit
#                        cannot leave zero: the analog of lambda_max.
#        s0_mode         below this, every coordinate is also at its
#                        coordinate-wise GLOBAL mode at zero, i.e.
#                        |U_j| <= Delta_j with Delta_j the Rockova threshold
#                        (2.12) computed with H_jj in place of n. Uses the
#                        local quadratic expansion of the likelihood in beta_j.
#        Between s0_mode and s0_stuck the null is an EM fixed point but not
#        the coordinate-wise global mode: collapse there is an artifact of
#        starting at zero, not something the posterior asks for.
#   bhcrr_s0_sweep(curv, s0_seq, s1, theta)
#                                    the same quantities as counts along a
#                                    given s0 grid.
#   bhcrr_fg_curvature_shift(x, y, t, beta)
#                                    exact H_jj(beta + t e_j) for every j.
#
# HOW MUCH THE CURVATURE MOVES WITH beta_j ITSELF
#   Moving beta_j by t multiplies each risk-set weight by exp(t x_kj), a ratio
#   in [exp(-|t| R_j), exp(|t| R_j)] with R_j the range of x_j. Hence
#   H_jj(beta + t e_j) >= exp(-|t| R_j) H_jj(beta). The SSL penalty's
#   nonconcavity is concentrated near the zero gap delta, so this says how far
#   the curvature can have dropped where it matters. bhcrr_s0_sweep() reports
#   the median bound as curv_factor_bound. It is worst-case and loose (it uses
#   the full range of x_j); bhcrr_fg_curvature_shift(x, y, t = delta) gives the
#   exact value. Ratios near 1 mean the quadratic-expansion quantities
#   (s0_mode, frac_convex) are trustworthy at that s0.
#
# SCALE
#   fastCrrp minimizes -(1/n) logPL + lambda * sum(pf_j |beta_j|), and
#   update_betas() passes lambda = 1/n with pf_j = lambda*_j, so the SSL
#   penalty acts on the UNnormalized log pseudo-likelihood. U and H here are
#   on that same unnormalized scale, which is the scale of Rockova's n.
#
# REFERENCES
#   Rockova & George (2018), JASA, Sections 2 and 2.1, eqs (2.5)-(2.15).
#   Bai et al. (2020b), Section 3.1 (same threshold with sigma^2).
#   fastcmprsk::setupData and src/utils.c getGradientAndHessian (risk sets,
#   IPCW, ties) as of fastcmprsk 1.24.10.


# ---- Fine-Gray risk sets ----------------------------------------------------

# Replicates fastcmprsk:::setupData for cencode = 0, failcode = 1: sort by
# decreasing time, then the IPCW G(t-) from a Kaplan-Meier fit to the
# censoring times, evaluated just before each time. Returns the pieces in
# ORIGINAL row order; the sort only matters for G.
.fg_ipcw <- function(ftime, fstatus) {
  cenind <- as.integer(fstatus == 0)
  km <- survival::survfit(survival::Surv(ftime, cenind) ~ 1)
  stats::approx(c(0, km$time, max(km$time) * (1 + 10 * .Machine$double.eps)),
                c(1, km$surv, 0),
                xout = ftime * (1 - 100 * .Machine$double.eps),
                method = "constant", f = 0, rule = 2)$y
}

# Risk-weight matrix W (one row per cause-1 event, one column per subject):
#   W[i, k] = exp(eta_k)                       if T_k >= t_i
#           = exp(eta_k) * G(t_i-) / G(T_k-)   if subject k had a competing
#                                              event before t_i
#           = 0                                otherwise.
# Tied cause-1 events share one risk set (Breslow), which is what fastcmprsk's
# tie fix produces. Written from the definition rather than as cumulative sums
# so it can be checked by eye; at d ~ 200 and n ~ 500 it is a 100k-cell matrix.
.fg_risk_weights <- function(ftime, fstatus, wt, eta) {
  ev   <- which(fstatus == 1)
  comp <- fstatus == 2
  ee   <- exp(eta - max(eta))          # common rescale; cancels in every ratio
  te   <- ftime[ev]
  at_risk <- outer(te, ftime, "<=")                      # T_k >= t_i
  comp_before <- outer(te, ftime, ">") & rep(comp, each = length(ev))
  W <- at_risk * rep(ee, each = length(ev))
  if (any(comp_before)) {
    ratio <- outer(wt[ev], wt, "/")                      # G(t_i-) / G(T_k-)
    W <- W + comp_before * ratio * rep(ee, each = length(ev))
  }
  W
}

#' Score and coordinate-wise curvature of the Fine-Gray log pseudo-likelihood
#'
#' Computes, for every predictor, the score \eqn{U_j} and the negative Hessian
#' diagonal \eqn{H_{jj}} of the Fine-Gray log pseudo-partial likelihood at a
#' given coefficient vector, on the unnormalized scale on which the
#' spike-and-slab penalty in \code{fit_ssl_psdh()} acts. Risk sets, IPCW
#' weights and the Breslow tie convention follow fastcmprsk.
#'
#' \code{U[j]} is the score at \code{beta} itself. For a coordinate-wise check
#' "would beta_j leave zero given the others", evaluate at a \code{beta} whose
#' j-th entry is 0 (the default \code{beta = 0} does this for every j).
#'
#' @param x Numeric n x p design matrix, on the scale passed to
#'   \code{fit_ssl_psdh()} (no internal standardization, matching
#'   \code{update_betas(standardize = FALSE)}).
#' @param y n x 2 matrix: column 1 time, column 2 status coded 0 = censored,
#'   1 = cause of interest, 2 = competing cause.
#' @param beta Length-p coefficient vector; default all zero.
#'
#' @returns A list with \code{U}, \code{H} and \code{range} (the range of each
#'   column of \code{x}, used by the local-stability factor), each named by
#'   column; scalars \code{n}, \code{n_events} (cause 1), \code{n_competing},
#'   \code{n_censored}; and \code{beta}.
#' @seealso \code{bhcrr_s0_bounds}, \code{bhcrr_s0_sweep}
#' @export
bhcrr_fg_curvature <- function(x, y, beta = NULL) {
  pr <- .fg_prep(x, y, beta)
  x <- pr$x; W <- pr$W; ev <- pr$ev; fstatus <- pr$fstatus
  p <- ncol(x)

  S0 <- rowSums(W)
  M1 <- (W %*% x) / S0                 # risk-set weighted means, d x p
  M2 <- (W %*% (x * x)) / S0           # risk-set weighted second moments

  U <- colSums(x[ev, , drop = FALSE]) - colSums(M1)
  H <- colSums(M2 - M1 * M1)
  H[H < 0] <- 0                        # round-off on near-constant columns
  rng <- apply(x, 2L, function(v) diff(range(v)))

  nm <- colnames(x) %||% paste0("X_", seq_len(p))
  names(U) <- names(H) <- names(rng) <- nm
  list(U = U, H = H, range = rng,
       n = nrow(x), n_events = length(ev),
       n_competing = sum(fstatus == 2L), n_censored = sum(fstatus == 0L),
       beta = pr$beta)
}

# Shared input checks and risk weights for the two curvature functions.
.fg_prep <- function(x, y, beta) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  if (nrow(y) != nrow(x) || ncol(y) < 2L)
    stop("y must be an n x 2 matrix (time, status) with nrow(x) rows.")
  ftime   <- as.numeric(y[, 1L])
  fstatus <- as.integer(y[, 2L])
  if (!all(fstatus %in% 0:2))
    stop("status must be coded 0 (censored), 1 (cause of interest), 2 (competing).")
  if (!any(fstatus == 1L)) stop("No cause-1 events.")
  p <- ncol(x)
  if (is.null(beta)) beta <- numeric(p)
  if (length(beta) != p) stop("beta must have length ncol(x).")
  eta <- drop(x %*% beta)
  wt  <- .fg_ipcw(ftime, fstatus)
  list(x = x, fstatus = fstatus, beta = beta,
       W = .fg_risk_weights(ftime, fstatus, wt, eta),
       ev = which(fstatus == 1L))
}

#' Coordinate-wise curvature after moving each coefficient by t
#'
#' Returns \eqn{H_{jj}(\beta + t_j e_j)} for every j: the curvature in
#' direction j after moving coefficient j alone by \code{t[j]}, every other
#' coefficient held at \code{beta}. Compared with
#' \code{bhcrr_fg_curvature(x, y, beta)$H} it shows how much the curvature
#' depends on beta_j itself, which is the reason the Fine-Gray model has no
#' constant analog of n. Evaluating at t = the zero gap gives the exact
#' curvature where the spike-and-slab penalty is most nonconcave.
#'
#' @inheritParams bhcrr_fg_curvature
#' @param t Shift, a scalar or a length-p vector.
#' @returns Named numeric vector of length p.
#' @export
bhcrr_fg_curvature_shift <- function(x, y, t, beta = NULL) {
  pr <- .fg_prep(x, y, beta)
  x <- pr$x; W <- pr$W
  if (!(length(t) %in% c(1L, ncol(x)))) stop("t must have length 1 or ncol(x).")
  tx <- if (length(t) == 1L) t * x else sweep(x, 2L, t, "*")
  E  <- exp(tx - rep(apply(tx, 2L, max), each = nrow(x)))  # column rescale cancels
  S0 <- W %*% E
  M1 <- (W %*% (x * E)) / S0
  M2 <- (W %*% (x * x * E)) / S0
  H  <- colSums(M2 - M1 * M1)
  H[H < 0] <- 0
  names(H) <- colnames(x) %||% paste0("X_", seq_len(ncol(x)))
  H
}


# ---- spike-and-slab pieces on the s scale -----------------------------------

# p*_theta(0) (Rockova eq 2.6 at beta = 0) and lambda*_theta(0) (eq 2.7).
.ssl_pstar0 <- function(lambda0, lambda1, theta)
  theta * lambda1 / (theta * lambda1 + (1 - theta) * lambda0)

.ssl_lambda_star0 <- function(lambda0, lambda1, theta) {
  ps <- .ssl_pstar0(lambda0, lambda1, theta)
  lambda1 * ps + lambda0 * (1 - ps)
}

# Selection threshold (Rockova eq 2.12) with curvature H in place of n:
#   Delta(H) = inf_{t > 0} [ H t / 2 - rho(t | theta) / t ],
#   rho(t)   = -lambda1 t + log[p*(0) / p*(t)].
# Writing K = (lambda0/lambda1)(1-theta)/theta and dl = lambda0 - lambda1,
#   -rho(t)/t = lambda1 + [log1p(K) - log1p(K exp(-t dl))] / t =: g(t),
# so Delta(H) = inf_t [H t / 2 + g(t)], with g(0+) = lambda*_theta(0).
# Delta is a minimum of functions affine in H, hence concave and increasing
# in H: it is evaluated on a log-spaced H grid and interpolated, and the t
# infimum is taken over a fine log grid plus the t -> 0 limit.
.ssl_threshold <- function(H, lambda0, lambda1, theta,
                           n_t = 3000L, n_h = 256L) {
  dl <- lambda0 - lambda1
  if (dl <= 0) return(rep(lambda1, length(H)))
  logK <- log(lambda0 / lambda1) + log((1 - theta) / theta)
  g <- function(t) lambda1 + (log1p(exp(logK)) - log1p(exp(logK - t * dl))) / t
  Hpos <- pmax(H, .Machine$double.eps)
  t_hi <- max(10, 4 * sqrt(2 * log1p(exp(logK)) / min(Hpos)))
  tg   <- exp(seq(log(1e-6 / dl), log(t_hi), length.out = n_t))
  gt   <- g(tg)
  lim0 <- .ssl_lambda_star0(lambda0, lambda1, theta)
  hr <- range(Hpos)
  Hg <- if (hr[2] / hr[1] < 1 + 1e-9) hr[1] else
    exp(seq(log(hr[1]), log(hr[2]), length.out = n_h))
  Dg <- pmin(lim0, apply(outer(Hg, tg) / 2 + rep(gt, each = length(Hg)), 1L, min))
  if (length(Hg) == 1L) return(rep(Dg, length(H)))
  stats::approx(log(Hg), Dg, xout = log(Hpos), rule = 2)$y
}

# Zero gap delta_{c+} (Rockova, text before Theorem 2) with H in place of n.
# NA where the coordinate problem is concave (dl^2 < 4H), as there is no gap.
.ssl_zero_gap <- function(H, lambda0, lambda1, theta) {
  dl  <- lambda0 - lambda1
  rad <- 1 - 4 * H / dl^2
  out <- rep(NA_real_, length(H))
  ok  <- is.finite(rad) & rad >= 0
  cp  <- 0.5 * (1 + sqrt(rad[ok]))
  out[ok] <- (1 / dl) * log(((1 - theta) / theta) * (lambda0 / lambda1) *
                              cp / (1 - cp))
  out
}

# Smallest lambda0 > lambda1 at which f(lambda0) <= 0, for f decreasing in
# lambda0. NA if f(lambda1) <= 0 already (no lambda0 > lambda1 makes the
# condition bind) or no root below lambda_cap.
.solve_lambda0 <- function(f, lambda1, lambda_cap = 1e8) {
  lo <- lambda1 * (1 + 1e-8)
  if (f(lo) <= 0) return(NA_real_)
  hi <- max(2 * lambda1, lambda1 + 1)
  while (f(hi) > 0) {
    if (hi > lambda_cap) return(NA_real_)
    lo <- hi; hi <- hi * 2
  }
  stats::uniroot(function(l) f(l), c(lo, hi), tol = 1e-8 * hi)$root
}


# ---- user-facing summaries -------------------------------------------------

#' Curvature-aware bounds on the informative range of s0
#'
#' For each value of \code{theta}, the s0 values that bracket the part of the
#' s0 axis where the Fine-Gray spike-and-slab lasso is neither a plain lasso
#' (every coordinate subproblem concave) nor stuck at the evaluation point
#' (by default the null model). See the header of
#' \code{R/cv_grid_diagnostics2.r} for the derivations.
#'
#' Only coordinates with \code{curv$beta == 0} enter (all of them at the
#' default beta = 0).
#'
#' Ordering, for a fixed theta: \code{s0_mode <= s0_stuck}. Grid points below
#' \code{s0_stuck} cannot move away from \code{curv$beta} under that theta;
#' grid points above \code{s0_convex_all} are in the regime where every
#' coordinate subproblem is concave, so the fit is a reweighted lasso there.
#'
#' @param curv Output of \code{bhcrr_fg_curvature()}.
#' @param s1 Slab scale (lambda1 = 1/s1).
#' @param theta Numeric vector of prior inclusion probabilities to evaluate.
#'   For a null-initialized fit the first E-step uses \code{initial_sparsity};
#'   later E-steps use the theta_update rule's value.
#'
#' @returns A data frame with one row per theta: \code{theta},
#'   \code{s0_convex_all}, \code{s0_convex_med}, \code{s0_convex_n},
#'   \code{s0_stuck}, \code{s0_mode}, and the corresponding lambda0 values
#'   (\code{lambda0_*}). NA means the condition does not bind anywhere in
#'   1e-8 < s0 < s1. \code{s0_mode} is typically orders of magnitude below any
#'   practical grid when there is real signal: the threshold Delta grows only
#'   like sqrt(log lambda0), so the null is essentially never the
#'   coordinate-wise global mode, and collapse from a null start is then the
#'   EM's doing (\code{s0_stuck}), not the posterior's.
#' @export
bhcrr_s0_bounds <- function(curv, s1, theta) {
  lambda1 <- 1 / s1
  z    <- curv$beta == 0           # zero-crossing checks apply to these only
  if (!any(z)) stop("No coordinate of curv$beta is zero; nothing to check.")
  Habs <- curv$H[z]
  absU <- abs(curv$U)[z]
  maxU <- max(absU)

  lam_convex_all <- lambda1 + 2 * sqrt(min(Habs))
  lam_convex_med <- lambda1 + 2 * sqrt(stats::median(Habs))
  lam_convex_n   <- lambda1 + 2 * sqrt(curv$n)

  rows <- lapply(theta, function(th) {
    lam_stuck <- .solve_lambda0(
      function(l0) maxU - .ssl_lambda_star0(l0, lambda1, th), lambda1)
    lam_mode <- .solve_lambda0(
      function(l0) max(absU - .ssl_threshold(Habs, l0, lambda1, th)), lambda1)
    data.frame(theta = th,
               s0_convex_all = 1 / lam_convex_all,
               s0_convex_med = 1 / lam_convex_med,
               s0_convex_n   = 1 / lam_convex_n,
               s0_stuck      = 1 / lam_stuck,
               s0_mode       = 1 / lam_mode,
               lambda0_convex_all = lam_convex_all,
               lambda0_stuck      = lam_stuck,
               lambda0_mode       = lam_mode)
  })
  do.call(rbind, rows)
}

#' Curvature-aware diagnostics along an s0 grid
#'
#' For every (s0, theta) pair, counts how many coordinates would leave the
#' evaluation point and how many coordinate subproblems are concave. Only
#' coordinates with \code{curv$beta == 0} are counted, since the zero-crossing
#' checks apply to them alone (all of them at the default beta = 0).
#'
#' @inheritParams bhcrr_s0_bounds
#' @param s0_seq Numeric vector of spike scales (each must be < s1).
#'
#' @returns A data frame with one row per (s0, theta):
#'   \describe{
#'     \item{lambda0, lambda_star0}{1/s0 and `lambda*_theta(0)`.}
#'     \item{frac_convex}{share of coordinates with
#'       lambda0 - lambda1 <= 2 sqrt(H_jj).}
#'     \item{n_enter_kkt}{coordinates with |U_j| > `lambda*_theta(0)`, i.e.
#'       KKT violators at \code{curv$beta}. Zero means \code{curv$beta} is
#'       exactly a fixed point of the M-step. When positive it says how many
#'       coefficients the next M-step will push off zero (the lasso support it
#'       returns can differ, as in any screening rule).}
#'     \item{n_enter_mode}{coordinates with |U_j| > Delta_j: those whose
#'       coordinate-wise global mode is away from zero.}
#'     \item{delta_med}{median threshold Delta_j.}
#'     \item{zero_gap_med}{zero gap `delta_{c+}` at the median H_jj (NA when the
#'       median coordinate is concave).}
#'     \item{curv_factor_bound}{median of exp(-zero_gap_j * range_j): a
#'       worst-case lower bound on the fraction of curvature left at the zero
#'       gap. Loose, because it uses the full range of each column; the exact
#'       value comes from \code{bhcrr_fg_curvature_shift()}.}
#'   }
#' @export
bhcrr_s0_sweep <- function(curv, s0_seq, s1, theta) {
  if (any(s0_seq >= s1)) stop("Every s0 must be smaller than s1.")
  lambda1 <- 1 / s1
  z    <- curv$beta == 0
  if (!any(z)) stop("No coordinate of curv$beta is zero; nothing to check.")
  absU <- abs(curv$U)[z]
  Habs <- curv$H[z]
  rng  <- curv$range[z]
  grid <- expand.grid(s0 = sort(unique(s0_seq)), theta = theta)
  rows <- lapply(seq_len(nrow(grid)), function(r) {
    s0 <- grid$s0[r]; th <- grid$theta[r]
    l0 <- 1 / s0
    lstar <- .ssl_lambda_star0(l0, lambda1, th)
    Delta <- .ssl_threshold(Habs, l0, lambda1, th)
    zg    <- .ssl_zero_gap(Habs, l0, lambda1, th)
    data.frame(
      s0 = s0, theta = th, lambda0 = l0, lambda_star0 = lstar,
      frac_convex  = mean((l0 - lambda1) <= 2 * sqrt(Habs)),
      n_enter_kkt  = sum(absU > lstar),
      n_enter_mode = sum(absU > Delta),
      delta_med    = stats::median(Delta),
      zero_gap_med = .ssl_zero_gap(stats::median(Habs), l0, lambda1, th),
      curv_factor_bound = if (all(is.na(zg))) NA_real_ else
        stats::median(exp(-zg * rng), na.rm = TRUE))
  })
  do.call(rbind, rows)
}
