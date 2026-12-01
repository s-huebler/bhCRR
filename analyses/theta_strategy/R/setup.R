# analyses/theta_strategy/R/setup.R -- load bhCRR and the sim modules; rebuild datasets
#
# OWNS
#   ts_bootstrap(load_mode)          source sim/R/load.r and call load_sim(). Must
#                                    be called with the working directory at the
#                                    bhCRR repo root (run.R checks this).
#   ts_dataset(scenario, p, run_id)  the exact dataset run_one() would build for
#                                    (scenario, p, run_id): set.seed(.derive_seed())
#                                    followed by sim_data() as the first RNG consumer.
#   ts_test_dataset(scenario, p, run_id)
#                                    an independent dataset from the same scenario
#                                    (own seed) for the held-out C-index.
#   .ts_resolve_b(b_label, p)        "1" -> 1, "p" -> p
#
# DEPENDS ON
#   sim/R/load.r  load_sim(); which brings in scenario_from_file(), sim_data(),
#                 .derive_seed(), .git_sha() and attaches bhCRR (fit_ssl_psdh,
#                 update_betas).

ts_bootstrap <- function(load_mode = Sys.getenv("BHCRR_LOAD", "dev")) {
  if (!file.exists(file.path("sim", "R", "load.r")))
    stop("ts_bootstrap(): sim/R/load.r not found. Set the working directory ",
         "to the bhCRR repo root before sourcing.")
  source(file.path("sim", "R", "load.r"), local = FALSE)
  load_sim(load_mode, force = FALSE)
  invisible(TRUE)
}

ts_dataset <- function(scenario, p, run_id) {
  seed <- .derive_seed(scenario$name, p, run_id)
  set.seed(seed)
  dat <- sim_data(scenario, p)
  list(x         = dat$x,
       y         = dat$y,
       beta1     = as.numeric(dat$beta1),
       truth     = which(dat$beta1 != 0),
       seed      = seed,
       event_mix = dat$design_settings$event_mix)
}

# Independent test set for the held-out C-index: same scenario and p (so the
# same true betas and block map, which sim_data() builds without the RNG), but
# a different seed. The seed hashes "<scenario>-test" instead of the scenario
# name, so it can never equal a training seed, and calling this after
# ts_dataset() leaves the training data untouched.
ts_test_dataset <- function(scenario, p, run_id) {
  seed <- .derive_seed(paste0(scenario$name, "-test"), p, run_id)
  set.seed(seed)
  dat <- sim_data(scenario, p)
  list(x = dat$x, y = dat$y, seed = seed)
}

.ts_resolve_b <- function(b_label, p) {
  switch(b_label,
         "1" = 1,
         "p" = as.numeric(p),
         stop("b_label must be \"1\" or \"p\"; got \"", b_label, "\"."))
}
