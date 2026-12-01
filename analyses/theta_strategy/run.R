# analyses/theta_strategy/run.R -- theta update rule x b x s0 grid from null inits
#
# Every dataset is fit at every cell of rule x b x s0 (s1 fixed), each fit
# starting from beta = 0 on the full data with no CV, plus one reference spike
# lasso per s0. One .rds per dataset.
#
# RUN (from the bhCRR repo root)
#   Rscript analyses/theta_strategy/run.R <preset> <scenario>
#   Rscript analyses/theta_strategy/run.R test independence.02
#   Rscript analyses/theta_strategy/run.R full independence.02
# Both arguments are optional: preset defaults to "test" and scenario to
# DEFAULT_SCENARIO below. <scenario> is a file name in sim/scenarios/ without .R.
# Interactively, with the working directory at the repo root:
#   PRESET <- "test"; SCENARIO <- "independence.02"
#   source("analyses/theta_strategy/run.R")
#
# OUTPUT
#   analyses/theta_strategy/results/<scenario>/<preset>/runs/p<P>_<scenario>_run<NNN>.rds
#   Each scenario and preset has its own folder, so a run never writes into
#   another scenario's or preset's results.
#   (gitignored by the analyses/**/*.rds rule). Each file is a list:
#     $fits   one row per (rule, b, s0) cell        see R/summarise.R; plus
#             c_train / c_test, the Wolbers C-index at tau = (u_min + u_max)/2
#             on the training data and on an independent test set
#     $paths  one row per cell per EM iteration
#     $coefs  one row per cell per kept coefficient (SSL nonzero, reference
#             nonzero, or truly active)
#     $refs   one row per s0: the reference spike lasso
#     $meta   design, full config, git sha, seed, event mix, timing
#
# RESUMING
#   A run whose .rds already exists is skipped if its stored design matches the
#   current one, and is an error otherwise, so a test file can never be silently
#   reused by a run with a different grid. Each scenario x preset writes to its
#   own folder.
#
# PARALLELISM
#   Datasets run in parallel with parallel::mclapply (fork; fine on macOS from
#   Rscript or the Positron console). Fits within one dataset run one after
#   another. Set n_cores = 1 to run serially.

# ---------------------------------------------------------------------------
# preset and config
# ---------------------------------------------------------------------------

.args  <- commandArgs(trailingOnly = TRUE)
preset <- if (length(.args) >= 1L) .args[1L] else if (exists("PRESET")) PRESET else "test"

DEFAULT_SCENARIO <- "independence.02"
scenario_name <- (if (length(.args) >= 2L) .args[2L]
                  else if (exists("SCENARIO")) SCENARIO else DEFAULT_SCENARIO)

presets <- list(
  # Smoke test over a wide s0 range. With n = 500 the spike lasso penalty
  # 1/(n * s0) runs from 2 (s0 = 0.001) down to about 0.029 (s0 = 0.07).
  test = list(s0_seq = c( 0.02, 0.025, 0.031, 0.038, 0.045, 0.05, 0.055, 0.06, 0.065),#c(0.001, 0.005, 0.01, 0.02, 0.035, 0.05, 0.07),
              run_ids = 1:5),
  # Full grid. Set run_ids from the test timing (run.R prints a projection).
  full = list(s0_seq = c( 0.02,  0.031,  0.045, 0.05,  0.06), run_ids = 1:200)
)
if (!preset %in% names(presets))
  stop("Unknown preset \"", preset, "\". Use one of: ",
       paste(names(presets), collapse = ", "), ".")

cfg <- c(list(
  preset            = preset,
  scenario_file     = file.path("sim", "scenarios", paste0(scenario_name, ".R")),
  p                 = 5000L,             # was 1000 for the first smoke tests
  s1                = 0.5,
  rules             = c("count", "expected", "expected_clamp"),
  b_arms            = c("1"),            # theta ~ Beta(theta_a, b); "p" also accepted
                                         # (b = p arm dropped 2026-11-12)
  theta0            = 0.5,               # initial_sparsity; enters only the first E-step
  theta_a           = 1,
  maxit             = 200L,
  epsilon           = 1e-04,
  inner_maxit_start = 1000L,
  n_cores           = NULL,              # NULL = min(#runs, detectCores() - 2)
  out_root          = "analyses/theta_strategy/results"
), presets[[preset]])

# ---------------------------------------------------------------------------
# bootstrap
# ---------------------------------------------------------------------------

if (!file.exists("DESCRIPTION") ||
    !any(grepl("^Package:\\s*bhCRR", readLines("DESCRIPTION", warn = FALSE))))
  stop("Run from the bhCRR repo root (getwd() is ", getwd(), ").")

source("analyses/theta_strategy/R/setup.R")
source("analyses/theta_strategy/R/fit_cell.R")
source("analyses/theta_strategy/R/summarise.R")
ts_bootstrap()

scenario <- scenario_from_file(cfg$scenario_file)

# C-index horizon: the scenario-fixed value sim/R/fit.r uses (EVAL_TIME NOTE).
tau <- (scenario$u_min + scenario$u_max) / 2

# Everything that changes what a run file contains. Resume compares this.
design <- list(scenario          = scenario$name,
               p                 = cfg$p,
               s0_seq            = cfg$s0_seq,
               s1                = cfg$s1,
               rules             = cfg$rules,
               b_arms            = cfg$b_arms,
               theta0            = cfg$theta0,
               theta_a           = cfg$theta_a,
               maxit             = cfg$maxit,
               epsilon           = cfg$epsilon,
               inner_maxit_start = cfg$inner_maxit_start,
               c_index           = list(method = "wolbers", tau = tau,
                                        sets = c("train", "test")))

out_dir <- file.path(cfg$out_root, scenario$name, cfg$preset, "runs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
git_sha <- tryCatch(.git_sha(), error = function(e) "unknown")

n_cores <- cfg$n_cores %||%
  max(1L, min(length(cfg$run_ids), parallel::detectCores() - 2L))

# ---------------------------------------------------------------------------
# one dataset
# ---------------------------------------------------------------------------

run_dataset <- function(run_id) {
  out_file <- file.path(out_dir, sprintf("p%d_%s_run%03d.rds",
                                         cfg$p, scenario$name, run_id))
  if (file.exists(out_file)) {
    old <- readRDS(out_file)
    if (!identical(old$meta$design, design))
      stop("run ", run_id, ": ", out_file, " exists with a different design. ",
           "Move it or use a different preset folder.")
    return(list(run_id = run_id, status = "skipped",
                 seconds = old$meta$seconds))
  }

  t0   <- proc.time()[["elapsed"]]
  dat  <- ts_dataset(scenario, cfg$p, run_id)
  test <- ts_test_dataset(scenario, cfg$p, run_id)   # after dat: own seed
  fits <- paths <- coefs <- refs <- list()

  for (s0 in cfg$s0_seq) {
    ref <- ts_ref_lasso(dat$x, dat$y, s0, cfg$inner_maxit_start)
    ref_row <- ts_ref_row(ref, s0, list(run_id = run_id, seed = dat$seed), dat$truth)
    ref_row$c_train <- ts_cindex(ref$beta, dat$x,  dat$y,  tau)
    ref_row$c_test  <- ts_cindex(ref$beta, test$x, test$y, tau)
    refs[[length(refs) + 1L]] <- ref_row

    for (rule in cfg$rules) for (b_label in cfg$b_arms) {
      b   <- .ts_resolve_b(b_label, cfg$p)
      res <- ts_fit_cell(dat$x, dat$y, s0 = s0, s1 = cfg$s1, rule = rule,
                         b = b, theta0 = cfg$theta0, theta_a = cfg$theta_a,
                         maxit = cfg$maxit, epsilon = cfg$epsilon,
                         inner_maxit_start = cfg$inner_maxit_start)
      cell <- list(run_id = run_id, seed = dat$seed, rule = rule,
                   b_label = b_label, b = b, s0 = s0, s1 = cfg$s1,
                   theta0 = cfg$theta0, maxit = cfg$maxit)
      sm <- ts_summarise_cell(res, cell, ref, dat, a = cfg$theta_a)
      beta_hat <- if (inherits(res$fit, "error")) NULL
                  else as.numeric(res$fit$coefficients$Estimate)
      sm$fit$c_train <- ts_cindex(beta_hat, dat$x,  dat$y,  tau)
      sm$fit$c_test  <- ts_cindex(beta_hat, test$x, test$y, tau)
      fits[[length(fits) + 1L]]   <- sm$fit
      paths[[length(paths) + 1L]] <- sm$path
      coefs[[length(coefs) + 1L]] <- sm$coefs
      rm(res)
    }
  }

  secs <- proc.time()[["elapsed"]] - t0
  out <- list(
    fits  = .ts_bind(fits),
    paths = .ts_bind(paths),
    coefs = .ts_bind(coefs),
    refs  = .ts_bind(refs),
    meta  = list(design    = design,
                 config    = cfg,
                 run_id    = run_id,
                 seed      = dat$seed,
                 n         = nrow(dat$x),
                 test_seed = test$seed,
                 tau       = tau,
                 truth     = dat$truth,
                 event_mix = dat$event_mix,
                 git_sha   = git_sha,
                 seconds   = secs,
                 finished  = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                 r_version = R.version.string))

  tmp <- paste0(out_file, ".tmp")
  saveRDS(out, tmp)
  file.rename(tmp, out_file)
  message(sprintf("[run %03d] done in %.1f s", run_id, secs))
  list(run_id = run_id, status = "done", seconds = secs)
}

# ---------------------------------------------------------------------------
# run
# ---------------------------------------------------------------------------

cat(sprintf(paste0(
  "theta_strategy  preset=%s  scenario=%s  p=%d\n",
  "  s0 = {%s}  s1 = %g  rules = {%s}  b = {%s}\n",
  "  runs %d..%d (%d datasets)  %d fits + %d reference lassos per dataset  ",
  "cores = %d\n  output: %s\n"),
  cfg$preset, scenario$name, cfg$p,
  paste(cfg$s0_seq, collapse = ", "), cfg$s1,
  paste(cfg$rules, collapse = ", "), paste(cfg$b_arms, collapse = ", "),
  min(cfg$run_ids), max(cfg$run_ids), length(cfg$run_ids),
  length(cfg$s0_seq) * length(cfg$rules) * length(cfg$b_arms),
  length(cfg$s0_seq), n_cores, out_dir))

t_wall <- proc.time()[["elapsed"]]
status <- if (n_cores > 1L) {
  parallel::mclapply(cfg$run_ids, function(r)
    tryCatch(run_dataset(r),
             error = function(e) list(run_id = r, status = "error",
                                      seconds = NA_real_,
                                      message = conditionMessage(e))),
    mc.cores = n_cores, mc.preschedule = FALSE)
} else {
  lapply(cfg$run_ids, function(r)
    tryCatch(run_dataset(r),
             error = function(e) list(run_id = r, status = "error",
                                      seconds = NA_real_,
                                      message = conditionMessage(e))))
}
t_wall <- proc.time()[["elapsed"]] - t_wall

# mclapply returns a try-error (not our list) if a child dies outright
status <- lapply(seq_along(status), function(i) {
  s <- status[[i]]
  if (is.list(s) && !is.null(s$status)) s
  else list(run_id = cfg$run_ids[i], status = "error", seconds = NA_real_,
            message = paste(as.character(s), collapse = " "))
})
st <- do.call(rbind, lapply(status, function(s)
  data.frame(run_id = s$run_id, status = s$status, seconds = s$seconds,
             message = s$message %||% NA_character_, stringsAsFactors = FALSE)))

# ---------------------------------------------------------------------------
# timing report
# ---------------------------------------------------------------------------

cat(sprintf("\nWall time %.1f min on %d cores\n", t_wall / 60, n_cores))
print(table(st$status))
if (any(st$status == "error")) {
  cat("\nErrors:\n")
  print(st[st$status == "error", c("run_id", "message")], row.names = FALSE)
}

files <- list.files(out_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(files)) {
  runs <- lapply(files, readRDS)
  ft <- .ts_bind(lapply(runs, `[[`, "fits"))
  rt <- .ts_bind(lapply(runs, `[[`, "refs"))
  ds <- vapply(runs, function(r) r$meta$seconds, numeric(1))

  cat(sprintf("\nPer dataset: mean %.1f s, max %.1f s (%d files)\n",
              mean(ds), max(ds), length(ds)))
  cat("Mean seconds per fit, by rule x b x s0:\n")
  print(stats::xtabs(seconds ~ rule + b_label + s0, data = ft) /
          stats::xtabs(~ rule + b_label + s0, data = ft), digits = 3)
  cat(sprintf("Reference lasso: mean %.2f s\n", mean(rt$seconds)))
  cat("Fits hitting maxit / inner-solver failures / errors: ",
      sum(ft$hit_maxit, na.rm = TRUE), " / ",
      sum(ft$inner_fail, na.rm = TRUE), " / ",
      sum(!is.na(ft$error)), "\n", sep = "")

  # Projection for the full preset: per-s0 cost scales with the number of s0
  # values. s0 values not in this run are costed at the mean of those that are.
  per_s0 <- mean(ds) / length(cfg$s0_seq)
  full   <- presets$full
  proj   <- per_s0 * length(full$s0_seq) * length(full$run_ids) /
              max(1L, min(length(full$run_ids), parallel::detectCores() - 2L))
  cat(sprintf(paste0("\nProjected full preset (%d s0 x %d runs, %d cores): ",
                     "~%.0f min wall\n"),
              length(full$s0_seq), length(full$run_ids),
              max(1L, min(length(full$run_ids), parallel::detectCores() - 2L)),
              proj / 60))
}

invisible(st)
