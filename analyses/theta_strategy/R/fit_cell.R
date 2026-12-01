# analyses/theta_strategy/R/fit_cell.R -- one SSL fit from beta = 0, and the
#                                         reference spike lasso
#
# OWNS
#   ts_fit_cell(x, y, s0, s1, rule, b, theta0, theta_a, maxit, epsilon,
#               inner_maxit_start)
#       fit_ssl_psdh() from init = rep(0, p) on the full data. Warnings are
#       captured (not printed) and returned; an error is returned as the
#       condition object instead of stopping the dataset.
#
#   ts_ref_lasso(x, y, s0, inner_maxit_start)
#       The collapse reference: a plain LASSO with the uniform penalty weight
#       1/s0 on every coefficient, fit through the same update_betas() call
#       and lambda = 1/n that fit_ssl_psdh's M-step uses. This is the M-step
#       an SSL fit performs once every PIP is 0, i.e. the model it reduces to
#       when it has fully collapsed onto the spike. fastCrrp uses
#       penalty.factor as given (no rescaling), so the effective lasso
#       penalty is 1/(n * s0).
#
#       Note this is the theta -> 0 limit, not the first M-step from a null
#       start. At theta0 = 0.5 the first M-step uses weights
#       (1 - q)/s0 + q/s1 with q = s0/(s0 + s1), slightly below 1/s0.

ts_fit_cell <- function(x, y, s0, s1, rule, b,
                        theta0, theta_a, maxit, epsilon, inner_maxit_start) {
  warns <- character(0)
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      fit_ssl_psdh(x, y,
                   ss                = c(s0, s1),
                   initial_sparsity  = theta0,
                   theta_a           = theta_a,
                   theta_b           = b,
                   theta_update      = rule,
                   maxit             = maxit,
                   epsilon           = epsilon,
                   init              = rep(0, ncol(x)),
                   inner_maxit_start = inner_maxit_start),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  list(fit      = fit,
       seconds  = proc.time()[["elapsed"]] - t0,
       warnings = unique(warns))
}

ts_ref_lasso <- function(x, y, s0, inner_maxit_start) {
  t0 <- proc.time()[["elapsed"]]
  pen <- rep(1 / s0, ncol(x))
  inner_maxit <- inner_maxit_start
  .one <- function(mi)
    update_betas(pen, y[, 1], y[, 2], x,
                 cencode_num = 0, failcode_num = 1,
                 lambda = 1 / nrow(x),
                 getBreslowJumps = FALSE,
                 max.iter = mi)
  # Same escalation rule as fit_ssl_psdh: +200 inner iterations up to 20000.
  mod <- .one(inner_maxit)
  while (mod$converged == 0 && inner_maxit < 20000) {
    inner_maxit <- inner_maxit + 200
    mod <- .one(inner_maxit)
  }
  list(beta      = as.numeric(mod$coef),
       converged = mod$converged != 0,
       logLik    = as.numeric(mod$logLik),
       seconds   = proc.time()[["elapsed"]] - t0)
}
