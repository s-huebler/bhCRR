# sim/local/null_init_probe.R -- does a null (all-zero) initialization ever
#                                produce a non-null bhCRR fit?
#
# OWNS
#   zero_init_any(x, y, ...)         zero initializer that tolerates extra
#                                    init_args (see WHY NOT init_method = "zero")
#   null_init_control(...)           cheap bhcrr_cv_control with the zero init
#   probe_null_grid(scenario_file, p, run_id, s0_seq, s1_seq, ...)
#                                    regenerate run_one()'s dataset and fit
#                                    fit_ssl_psdh() from beta = 0 at EVERY grid
#                                    pair on the full data. No CV. Cheap, and
#                                    every pair is a true cold start from zero.
#   probe_null_run(scenario_file, p, run_id, s0_seq, s1_seq, ...)
#                                    the full run_single() pipeline with the
#                                    zero init on all three fit paths, then a
#                                    non-null summary of the initial fit, the
#                                    CV fold chains, and the final fit
#   probe_null_sweep(scenario_files, ps, run_ids, s0_seq, s1_seq, ...)
#                                    probe_null_grid() over many datasets,
#                                    stacked into one data frame
#   pip_check(fit, truth, theta_a, theta_b, pip_cut, tol, all, quiet)
#                                    slab-vs-spike origin of each nonzero
#                                    coefficient in one ssl_psdh fit
#   pip_check_run(res, which = c("final", "initial"), ...)
#                                    pip_check on a run_single() result, with
#                                    truth and the theta prior read from the run
#   pip_plot(chk)                    implied PIP curve with the fitted nonzero
#                                    coefficients drawn on it
#
# USAGE
#   source("sim/local/null_init_probe.R")
#
#   s0 <- c(0.01, 0.02, 0.04, 0.08)
#   s1 <- c(0.3, 0.6, 1, 2)
#
#   # 1. Per-pair answer, full data, no CV
#   g <- probe_null_grid("sim/scenarios/troubleshoot.01.R", p = 25, run_id = 1,
#                        s0_seq = s0, s1_seq = s1)
#   g[g$non_null, ]
#
#   # 2. Many datasets
#   sw <- probe_null_sweep("sim/scenarios/troubleshoot.01.R",
#                          ps = c(25, 50), run_ids = 1:10,
#                          s0_seq = s0, s1_seq = s1)
#   aggregate(non_null ~ s0 + s1, data = sw, FUN = mean)
#
#   # 3. Full pipeline (autotune + final refit) with the zero init everywhere
#   r <- probe_null_run("sim/scenarios/troubleshoot.01.R", p = 25, run_id = 1,
#                       s0_seq = s0, s1_seq = s1)
#   r$null_probe$summary
#   r$null_probe$cv_first_non_null
#
#   # 4. Slab or spike? Keep the grid fits and inspect one pair
#   g <- probe_null_grid("sim/scenarios/troubleshoot.01.R", p = 25, run_id = 1,
#                        s0_seq = s0, s1_seq = s1, keep_fits = TRUE)
#   chk <- pip_check(attr(g, "fits")[["s0=0.02,s1=1"]], truth = attr(g, "truth"))
#   pip_plot(chk)
#   pip_check_run(r)              # final fit at the tuned pair
#   pip_check_run(r, "initial")   # the hardcoded ss = c(0.04, 0.6) fit
#
# SLAB VS SPIKE
#   pip_final is P(gamma_j = 1 | beta_j) recomputed at the FINAL beta with the
#   same E-step the fit uses (leave-one-out prior when p < n). pip_used is the
#   stored $pips, which is one EM step behind: it set the penalty for the last
#   M-step. A nonzero coefficient with pip_final < pip_cut (default 0.5) is a
#   "spike" leak: its score beat a near-1/s0 penalty in the weighted-lasso
#   M-step even though the posterior favours the spike. pip_used and pip_final
#   disagreeing means the coefficient was not at an E/M fixed point. The fit
#   does not store theta_a/theta_b, so pip_check() defaults to 1/1 (the sim
#   pipeline's values); pip_check_run() reads them from the run.
#
# WHY NOT init_method = "zero"
#   sim/R/fit.r, on the supplied-control branch, adds
#   init_args$lambda_path whenever it is missing, regardless of init_method.
#   The built-in .zero_init(x, y) has no `...`, so
#   do.call(.zero_init, list(x, y, lambda_path = ...)) fails with
#   "unused argument" at Stage 1 of fit_bhcrr(). zero_init_any() below is the
#   same initializer with `...` added, passed as a function object, which
#   .resolve_init_method() accepts. Labels in the fits will read "custom".
#
# WHAT "FROM NULL" MEANS IN EACH PATH
#   probe_null_grid  every pair starts at beta = 0. Cleanest answer.
#   probe_null_run   initial fit  : beta = 0, but at fit.r's hardcoded
#                                   ss = c(0.04, 0.6), not your grid
#                    CV folds     : warm_start = TRUE (needed for keep_coefs;
#                                   the warm_start = FALSE path does not keep
#                                   coefs yet). Each fold chain starts at 0 and
#                                   stays at 0 until some pair leaves it, so the
#                                   FIRST non-null pair in each chain is a true
#                                   from-zero result; later pairs are warm starts
#                                   and are not counted as evidence.
#                    final fit    : beta = 0 at the tuned (s0, s1)
#
# MIRRORED HYPERPARAMETERS
#   .probe_mirror below duplicates .mirror_defaults inside fit_bhcrr() so the
#   direct fits match the pipeline. If fit.r's values change, change these.
#
# WRITES NOTHING. Returns results to the caller.
#
# DEPENDS ON
#   sim/local/single.R   run_single()
#   sim/R/load.r         load_sim()  (scenario_from_file, sim_data, .derive_seed)
#   bhCRR                fit_ssl_psdh, bhcrr_cv_control

# ---------------------------------------------------------------------------
# bootstrap
# ---------------------------------------------------------------------------

.probe_bootstrap <- function(load_mode = Sys.getenv("BHCRR_LOAD", "dev")) {
  p <- normalizePath(getwd(), mustWork = TRUE)
  repeat {
    cand <- file.path(p, "sim", "R", "load.r")
    if (file.exists(cand)) {
      source(cand)
      load_sim(load_mode, force = FALSE)
      if (!exists("run_single", mode = "function"))
        source(file.path(p, "sim", "local", "single.R"))
      return(invisible(p))
    }
    pp <- dirname(p)
    if (identical(pp, p))
      stop("Cannot locate sim/R/load.r. Run from inside the bhCRR repo.")
    p <- pp
  }
}

.probe_mirror <- list(
  initial_sparsity  = 0.05,
  theta_a           = 1,
  theta_b           = 1,
  epsilon           = 1e-04,
  inner_maxit_start = 1000
)

.nz_idx <- function(b, tol) which(abs(b) > tol)

.coef_of <- function(fit) as.numeric(fit$coefficients$Estimate)

# ---------------------------------------------------------------------------
# zero initializer and control
# ---------------------------------------------------------------------------

zero_init_any <- function(x, y, ...) {
  list(init = rep(0, ncol(x)), meta = list(method = "zero"))
}

null_init_control <- function(nfolds   = 3L,
                              ncv      = 1L,
                              fit_args = list(maxit = 20L, epsilon = 1e-3),
                              ...) {
  bhcrr_cv_control(nfolds      = nfolds,
                   ncv         = ncv,
                   init_method = zero_init_any,
                   warm_start  = TRUE,
                   keep_coefs  = TRUE,
                   fit_args    = fit_args,
                   ...)
}

# ---------------------------------------------------------------------------
# probe_null_grid -- full data, every pair from beta = 0
# ---------------------------------------------------------------------------

probe_null_grid <- function(scenario_file, p = 25L, run_id = 1L,
                            s0_seq, s1_seq,
                            seed      = TRUE,
                            maxit     = 100L,
                            fit_args  = list(),
                            tol       = 0,
                            keep_fits = FALSE,
                            load_mode = Sys.getenv("BHCRR_LOAD", "dev"),
                            quiet     = FALSE) {
  .probe_bootstrap(load_mode)

  scenario <- scenario_from_file(scenario_file)
  p        <- as.integer(p)
  run_id   <- as.integer(run_id)

  # Same data as run_one(): seed, then sim_data() as the first RNG consumer.
  used_seed <- if (isTRUE(seed)) .derive_seed(scenario$name, p, run_id)
               else if (isFALSE(seed)) NA_integer_
               else as.integer(seed)
  if (!is.na(used_seed)) set.seed(used_seed)
  dat <- sim_data(scenario, p)
  x <- dat$x; y <- dat$y
  truth <- which(dat$beta1 != 0)

  args <- modifyList(.probe_mirror, fit_args)
  grid <- expand.grid(s0 = s0_seq, s1 = s1_seq)
  grid <- grid[grid$s1 > grid$s0, , drop = FALSE]
  if (!nrow(grid)) stop("No valid (s0, s1) pairs with s1 > s0.")

  fits <- list()
  rows <- lapply(seq_len(nrow(grid)), function(j) {
    ss <- c(grid$s0[j], grid$s1[j])
    t0 <- proc.time()[["elapsed"]]
    fit <- tryCatch(
      do.call(fit_ssl_psdh,
              c(list(x = x, y = y, ss = ss, init = rep(0, p), maxit = maxit),
                args)),
      error = function(e) e)
    secs <- proc.time()[["elapsed"]] - t0

    if (inherits(fit, "error"))
      return(data.frame(scenario = scenario$name, p = p, run_id = run_id,
                        seed = used_seed, s0 = ss[1], s1 = ss[2],
                        n_nonzero = NA_integer_, non_null = NA,
                        n_slab = NA_integer_, n_spike = NA_integer_,
                        tp = NA_integer_, fp = NA_integer_,
                        conv = NA, iterations = NA_integer_,
                        selected = NA_character_, seconds = secs,
                        error = conditionMessage(fit),
                        stringsAsFactors = FALSE))

    nz <- .nz_idx(.coef_of(fit), tol)
    pc <- tryCatch(pip_check(fit, truth = truth, theta_a = args$theta_a,
                             theta_b = args$theta_b, tol = tol, quiet = TRUE),
                   error = function(e) NULL)
    if (keep_fits) fits[[sprintf("s0=%g,s1=%g", ss[1], ss[2])]] <<- fit
    data.frame(scenario = scenario$name, p = p, run_id = run_id,
               seed = used_seed, s0 = ss[1], s1 = ss[2],
               n_nonzero = length(nz), non_null = length(nz) > 0L,
               n_slab  = if (is.null(pc)) NA_integer_ else sum(pc$origin == "slab"),
               n_spike = if (is.null(pc)) NA_integer_ else sum(pc$origin == "spike"),
               tp = sum(nz %in% truth), fp = sum(!nz %in% truth),
               conv = isTRUE(fit$conv),
               iterations = as.integer(fit$iterations),
               selected = paste(colnames(x)[nz], collapse = ","),
               seconds = secs, error = NA_character_,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "truth") <- truth
  if (keep_fits) attr(out, "fits") <- fits

  if (!quiet) {
    cat(sprintf("probe_null_grid  %s  p=%d  run=%d  seed=%s  (%d true actives)\n",
                scenario$name, p, run_id, used_seed, length(truth)))
    cat(sprintf("  non-null from beta=0 at %d of %d pairs; %d errored\n",
                sum(out$non_null, na.rm = TRUE), nrow(out), sum(!is.na(out$error))))
    print(out[, c("s0", "s1", "n_nonzero", "n_slab", "n_spike",
                  "tp", "fp", "conv", "iterations")],
          row.names = FALSE)
  }
  invisible(out)
}

# ---------------------------------------------------------------------------
# probe_null_sweep -- probe_null_grid over scenarios x p x run_id
# ---------------------------------------------------------------------------

probe_null_sweep <- function(scenario_files, ps = 25L, run_ids = 1L,
                             s0_seq, s1_seq, ...) {
  combos <- expand.grid(f = scenario_files, p = ps, r = run_ids,
                        stringsAsFactors = FALSE)
  res <- lapply(seq_len(nrow(combos)), function(i) {
    cat(sprintf("[%d/%d] %s p=%d run=%d\n", i, nrow(combos),
                basename(combos$f[i]), combos$p[i], combos$r[i]))
    tryCatch(
      probe_null_grid(combos$f[i], p = combos$p[i], run_id = combos$r[i],
                      s0_seq = s0_seq, s1_seq = s1_seq, quiet = TRUE, ...),
      error = function(e) {
        message("  dataset failed: ", conditionMessage(e)); NULL
      })
  })
  out <- do.call(rbind, res)
  if (!is.null(out)) {
    cat(sprintf("\nnon-null from beta=0 in %d of %d fits (%d datasets)\n",
                sum(out$non_null, na.rm = TRUE), nrow(out),
                nrow(unique(out[, c("scenario", "p", "run_id")]))))
  }
  invisible(out)
}

# ---------------------------------------------------------------------------
# probe_null_run -- full pipeline via run_single(), zero init everywhere
# ---------------------------------------------------------------------------

probe_null_run <- function(scenario_file, p = 25L, run_id = 1L,
                           s0_seq, s1_seq,
                           control   = NULL,
                           max_widen = 0L,
                           tol       = 0,
                           load_mode = Sys.getenv("BHCRR_LOAD", "dev"),
                           ...) {
  .probe_bootstrap(load_mode)
  if (is.null(control)) control <- null_init_control()
  if (!is.function(control$init_method) &&
      !identical(control$init_label, "custom"))
    warning("control$init_method is '", control$init_method,
            "', not a zero init. Pass null_init_control() or leave NULL.")

  res <- run_single(scenario_file = scenario_file, p = p, run_id = run_id,
                    load_mode = load_mode, fit_control = control,
                    s0_seq = s0_seq, s1_seq = s1_seq,
                    max_widen = max_widen, ...)

  truth <- which(res$data$beta1 != 0)
  cn    <- colnames(res$data$x)
  path_row <- function(stage, fit) {
    nz <- .nz_idx(.coef_of(fit), tol)
    data.frame(stage = stage, s0 = fit$ss[1], s1 = fit$ss[2],
               init_label = fit$init_method,
               init_was_zero = !is.null(fit$init) && all(fit$init == 0),
               n_nonzero = length(nz), non_null = length(nz) > 0L,
               tp = sum(nz %in% truth), fp = sum(!nz %in% truth),
               conv = isTRUE(fit$conv),
               selected = paste(cn[nz], collapse = ","),
               stringsAsFactors = FALSE)
  }
  summary <- rbind(path_row("initial", res$fit$mod_initial),
                   path_row("final",   res$fit$fit))

  # CV fold chains. Reads autotune$cv, which is OUTSIDE fit.r's five-field
  # stable surface; acceptable for a diagnostic, not for anything in sim/R/.
  cv <- res$fit$autotune$cv
  first_nn <- NULL
  fold_nz  <- NULL
  if (!is.null(cv$coefs)) {
    grid <- cv$grid
    recs <- list()
    for (k in seq_along(cv$coefs)) for (i in seq_along(cv$coefs[[k]])) {
      cl <- cv$coefs[[k]][[i]]
      if (is.null(cl)) next
      nzc <- vapply(cl, function(b)
        if (is.null(b)) NA_integer_ else length(.nz_idx(b, tol)), integer(1))
      recs[[length(recs) + 1L]] <- data.frame(rep = k, fold = i,
                                              pair = grid$pair, s0 = grid$s0,
                                              s1 = grid$s1, n_nonzero = nzc)
    }
    fold_nz <- do.call(rbind, recs)
    # first pair in each chain that left zero: the only true from-zero evidence
    first_nn <- do.call(rbind, lapply(
      split(fold_nz, list(fold_nz$rep, fold_nz$fold), drop = TRUE),
      function(d) {
        d <- d[order(d$pair), ]
        hit <- which(!is.na(d$n_nonzero) & d$n_nonzero > 0L)
        if (length(hit)) d[hit[1], ]
        else transform(d[1, ], pair = NA, s0 = NA, s1 = NA, n_nonzero = 0L)
      }))
    rownames(first_nn) <- NULL
  }

  cat(strrep("-", 60), "\nNull-init probe:\n")
  print(summary[, c("stage", "s0", "s1", "init_was_zero", "n_nonzero",
                    "tp", "fp", "conv")], row.names = FALSE)
  if (!is.null(first_nn)) {
    cat(sprintf("CV chains leaving zero: %d of %d (rep, fold) chains\n",
                sum(first_nn$n_nonzero > 0L), nrow(first_nn)))
  } else {
    cat("CV fold coefficients not kept (control$keep_coefs is FALSE or warm_start is FALSE).\n")
  }

  res$null_probe <- list(summary = summary,
                         cv_fold_nonzero = fold_nz,
                         cv_first_non_null = first_nn,
                         tol = tol)
  invisible(res)
}

# ---------------------------------------------------------------------------
# slab-vs-spike diagnostics for one ssl_psdh fit
# ---------------------------------------------------------------------------

# P(gamma_j = 1 | beta_j) on the log-odds scale (stable for large |beta|/s0)
.pip_at <- function(beta, s0, s1, theta) {
  theta <- pmin(pmax(theta, 1e-12), 1 - 1e-12)
  stats::plogis(log(theta) - log1p(-theta) + log(s0 / s1) +
                abs(beta) * (1 / s0 - 1 / s1))
}

# |beta| at which slab and spike are equally likely (PIP = 0.5)
.pip_half_point <- function(s0, s1, theta) {
  theta <- min(max(theta, 1e-12), 1 - 1e-12)
  max(0, (log1p(-theta) - log(theta) + log(s1 / s0)) / (1 / s0 - 1 / s1))
}

pip_check <- function(fit, truth = NULL, theta_a = 1, theta_b = 1,
                      pip_cut = 0.5, tol = 0, all = FALSE, quiet = FALSE) {
  stopifnot(inherits(fit, "ssl_psdh"))
  s0   <- fit$ss[1]; s1 <- fit$ss[2]
  beta <- as.numeric(fit$coefficients$Estimate)
  vars <- as.character(fit$coefficients$Variable)
  p    <- length(beta); n <- nrow(fit$x)
  pips <- as.numeric(fit$pips)

  # prior slab probability exactly as the fit's next E-step would form it
  exact   <- p < n
  theta_g <- (sum(pips) + theta_a - 1) / (p + theta_a + theta_b - 2)
  theta_j <- if (exact)
    (sum(pips) - pips + theta_a - 1) / ((p - 1) + theta_a + theta_b - 2)
  else rep(theta_g, p)

  pip_final <- .pip_at(beta, s0, s1, theta_j)
  half      <- .pip_half_point(s0, s1, theta_g)
  zgap      <- tryCatch(safe_zero_gap(n, s0, s1, theta_g),
                        error = function(e) NA_real_)

  bp <- as.matrix(fit$betas_path)[, -1, drop = FALSE]   # drop "Initial"
  pp <- as.matrix(fit$pips_path)[, -1, drop = FALSE]
  nz <- abs(beta) > tol

  out <- data.frame(
    variable       = vars,
    beta           = beta,
    abs_beta       = abs(beta),
    nonzero        = nz,
    pip_used       = pips,        # set the penalty in the last M-step
    pip_final      = pip_final,   # next E-step at the final beta
    pip_path_max   = if (ncol(pp)) apply(pp, 1, max) else NA_real_,
    penalty_weight = as.numeric(fit$penalty.factor),
    iters_nonzero  = if (ncol(bp)) rowSums(abs(bp) > tol) else NA_integer_,
    origin         = ifelse(!nz, NA_character_,
                            ifelse(pip_final >= pip_cut, "slab", "spike")),
    margin         = abs(beta) - half,
    stringsAsFactors = FALSE)

  if (!is.null(truth)) {
    idx <- if (is.logical(truth)) which(truth)
           else if (is.character(truth)) match(truth, vars)
           else as.integer(truth)
    out$true_active <- seq_len(p) %in% idx
  }
  if (!all) out <- out[out$nonzero, , drop = FALSE]
  out <- out[order(-out$abs_beta), , drop = FALSE]
  rownames(out) <- NULL

  attr(out, "settings") <- list(s0 = s0, s1 = s1, theta = theta_g,
                                pip_half_point = half, zero_gap = zgap,
                                n = n, p = p, exact_prior = exact,
                                conv = isTRUE(fit$conv), pip_cut = pip_cut)

  if (!quiet) {
    k <- out[out$nonzero, , drop = FALSE]
    cat(sprintf("pip_check  s0=%g  s1=%g  theta=%.3g  conv=%s\n",
                s0, s1, theta_g, isTRUE(fit$conv)))
    cat(sprintf("  PIP = 0.5 at |beta| = %.4g   zero_gap = %.4g\n", half, zgap))
    cat(sprintf("  %d nonzero: %d slab, %d spike\n", nrow(k),
                sum(k$origin == "slab"), sum(k$origin == "spike")))
    if (!is.null(k$true_active))
      cat(sprintf("  spike leaks among true actives: %d; among nulls: %d\n",
                  sum(k$origin == "spike" & k$true_active),
                  sum(k$origin == "spike" & !k$true_active)))
    drift <- abs(k$pip_used - k$pip_final) > 0.1
    if (any(drift))
      cat(sprintf("  %d nonzero coef(s) moved >0.1 in PIP between pip_used and pip_final (not at an E/M fixed point)\n",
                  sum(drift)))
    show <- intersect(c("variable", "beta", "pip_used", "pip_final",
                        "pip_path_max", "iters_nonzero", "origin", "margin",
                        "true_active"), names(k))
    if (nrow(k)) print(k[, show], row.names = FALSE, digits = 3)
  }
  invisible(out)
}

# pip_check on a run_single()/probe_null_run() result; theta prior and truth
# are taken from the run, so they match what the pipeline actually used
pip_check_run <- function(res, which = c("final", "initial"), ...) {
  which <- match.arg(which)
  fit <- if (which == "final") res$fit$fit else res$fit$mod_initial
  fa  <- res$fit$control$fit_args
  pip_check(fit, truth = which(res$data$beta1 != 0),
            theta_a = if (is.null(fa$theta_a)) 1 else fa$theta_a,
            theta_b = if (is.null(fa$theta_b)) 1 else fa$theta_b, ...)
}

# Implied PIP curve with the fitted nonzero coefficients on it.
# Filled points are true actives (when truth was supplied). Dashed lines mark
# PIP = pip_cut and the |beta| where slab and spike are equally likely; the
# dotted line is the package zero_gap. With the leave-one-out prior (p < n)
# points sit slightly off the global-theta curve.
pip_plot <- function(chk, main = NULL) {
  st <- attr(chk, "settings")
  k  <- chk[chk$nonzero, , drop = FALSE]
  xmax <- max(c(k$abs_beta, st$pip_half_point) * 1.2, 1e-3)
  xs   <- seq(0, xmax, length.out = 400)
  plot(xs, .pip_at(xs, st$s0, st$s1, st$theta), type = "l",
       ylim = c(0, 1), xlab = "|beta|", ylab = "P(slab | beta)",
       main = if (is.null(main))
         sprintf("s0 = %g, s1 = %g, theta = %.3g", st$s0, st$s1, st$theta)
       else main)
  abline(h = st$pip_cut, v = st$pip_half_point, lty = 2, col = "grey50")
  if (is.finite(st$zero_gap)) abline(v = st$zero_gap, lty = 3, col = "grey50")
  if (nrow(k)) {
    pch <- if (!is.null(k$true_active)) ifelse(k$true_active, 19, 1) else 19
    points(k$abs_beta, k$pip_final, pch = pch)
    if (nrow(k) <= 30) text(k$abs_beta, k$pip_final, k$variable,
                            pos = 4, cex = 0.7)
  }
  invisible(NULL)
}
