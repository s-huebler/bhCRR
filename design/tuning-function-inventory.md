# bhCRR tuning: function inventory

A running list of every function involved in hyperparameter tuning, R and C++,
with its purpose and status. Update this file in the same commit as any change
to a function listed here.

Architecture: `design/tuning-architecture.md`.
Last updated: 2026-12-02 (scoring front end: registry, eval times, bhcrr_score; gate = 1 accepted).

Status key

- **current**: in the package build and on the tuning path today
- **legacy**: in the build, to be superseded by the new stack (kept until the equivalence test passes)
- **grid**: grid generation / autotune; separate workstream, not used by the new stack
- **planned**: designed, not yet written
- **archive**: in `R/Archive/`, outside the build

---

## 1. Orchestration (current CV)

| Function | File | Exp | Status | Purpose | Notes |
|---|---|---|---|---|---|
| `bhcrr_cv()` | R/cv.r | yes | legacy | K-fold CV over an (s0, s1) grid; dispatches (rep, fold) or (rep, fold, pair) tasks, scores per-fold and pooled Wolbers C, picks the max pooled mean | Two dispatch paths (narrow `warm_start = TRUE`, wide `FALSE`). `keep_coefs` is silently unsupported on the wide path. Scoring uses the R `wolbers_c()` double loop: per fold per pair, plus pooled over all n per pair per rep. |
| `print.bhcrr_cv()` | R/cv.r | S3 | legacy | Print grid, folds, horizon, best pair, failure counts, elapsed | |
| `bhcrr_cv_control()` | R/cv_helpers.r | yes | legacy | Validated settings for `bhcrr_cv()` | Mixes resampling (nfolds, ncv, foldid, strata, pool) with tuning (eval_time, eval_quantile, init, warm_start, fit_args, parallel, workers, seed, keep_coefs). **Seed issue:** `seed` is documented as set before fold generation, but `bhcrr_cv()` calls `bhcrr_make_folds()` before it calls `set.seed(control$seed)`, so folds generated inside `bhcrr_cv()` are unseeded. Pass `folds =` explicitly for reproducible folds. |
| `print.bhcrr_cv_control()` | R/cv_helpers.r | S3 | legacy | Print the control object | |
| `bhcrr_make_folds()` | R/cv_helpers.r | yes | current | n x ncv fold matrix via rsample, stratified on cause 1 / status / none; per-fold cause-1 counts and warnings | Core to be factored into `.make_foldid()` and reused by `bhcrr_resample_cv()`. |
| `.cv_grid()` | R/cv_helpers.r | no | current | Cartesian (s0, s1) grid, drop s1 <= s0, order s1-major / s0 ascending (warm-start traversal) | Becomes the body of `bhcrr_grid()`. |
| `.cv_fold_init()` | R/cv_helpers.r | no | legacy | Resolve the init method and compute the init vector on one fold's training rows | |
| `.cv_fold_path()` | R/cv_helpers.r | no | legacy | Fit one (rep, fold) across the grid in order, optional warm-start chain with repair; returns test-fold CIF at tau, iterations, conv, errors | Discards PIPs and theta, so collapse cannot be assessed from `bhcrr_cv()` output. |

## 2. Initialization

| Function | File | Exp | Status | Purpose | Notes |
|---|---|---|---|---|---|
| `.resolve_init_method()` | R/init_methods.r | no | current | Map a built-in name, function, or function name to `list(fn, label)` | |
| `.validate_init()` | R/init_methods.r | no | current | Normalise init output to `list(init, meta)`; check length p, finite | |
| `.default_init_lam_path()` | R/init_methods.r | no | current | 10-point log lambda path 0.1 to 0.001 | |
| `.LASSO_cv()` | R/init_methods.r | no | current | CV-LASSO init via `cv_fastCrrp_cpp()` (k + 1 path fits) | The expensive default being replaced. |
| `.LASSO_bic()` | R/init_methods.r | no | current | One LASSO path fit, pick min BIC among non-null converged fits | `getBreslowJumps = FALSE`. |
| `.zero_init()` | R/init_methods.r | no | current | Zero vector | |
| `cv_fastCrrp_cpp()` | R/cv_fastCrrp_cpp.r | yes | current | CV over a fastCrrp LASSO path, C-index computed in C++ | Fixed internal seed 9134, saved/restored. Fits with `getBreslowJumps = TRUE` (default) though Breslow output is unused (see breslow-trap note). **Orientation issue:** `tuning = "normal"` scores `x %*% beta` with `reverse = FALSE`, the protective orientation, so higher risk counts as discordant. Not live (LASSO_cv uses "wolbers"), but wrong if used. |

## 3. Model fit (called once per split x pair)

| Function | File | Exp | Status | Purpose | Notes |
|---|---|---|---|---|---|
| `fit_ssl_psdh()` | R/fit_ssl_psdh.r | yes | current | EM for spike-and-slab lasso Fine-Gray; returns coefs, pips, theta path, conv, iterations, final fastCrrp object with Breslow jumps | `$pips` is from the last E-step (lags final beta by one iteration). Stores `betas_path` / `pips_path` (p x iterations) in every fit: memory cost inside workers. |
| `update_betas()` | R/update_betas.r | yes | current | M-step: one `fastCrrp` weighted LASSO call (lambda = 1/n, penalty.factor from E-step) | |
| `expected_inclusion_probs()` | R/expected_inclusion_probs.r | yes | current | E-step pips from Laplace spike/slab densities and theta | Will also be used by collapse diagnostics. |
| `expected_penalty_weights()` | R/expected_penalty_weights.r | yes | current | (1 - p)/s0 + p/s1 | |
| `update_mixture_prob()` | R/update_mixture_prob.r | yes | current | theta update: count / expected / expected_clamp (floor `theta_floor`) | |
| `dlaplace()` | R/utils.r | no | current | Laplace density used by the E-step | |

## 4. Prediction and scoring

| Function | File | Lang | Exp | Status | Purpose | Notes |
|---|---|---|---|---|---|---|
| `predict.ssl_psdh()` | R/predict.r | R | S3 | current | CIF at one time for new rows | |
| `.predict_cif()` | R/predict.r | R | no | current | lp = x beta; H0(t) by summing Breslow jumps <= t; CIF = 1 - exp(-H0 exp(lp)) | Scalar time only. To be refactored onto `.baseline_cumhaz()`. |
| `wolbers_c()` | R/wolbers_c.r | R | yes | current | IPCW competing-risks C-index at tau; censoring KM by `survfit` | Pure-R O(n^2) double loop; the main scoring cost in `bhcrr_cv()`. Also used by `sim/R/score.r`. |
| `km_censoring()` | src/cv_fastcrrp.cpp | C++ | static | legacy | KM of censoring, G(T_i) and G(T_i-) | O(n x unique times). Not reused; the new stack fits G in `.ipcw_fit()` and passes it in. |
| `cpp_km_censoring()` | src/cv_fastcrrp.cpp | C++ | Rcpp (internal) | current | R-callable wrapper of `km_censoring`, for verification | |
| `harrell_cindex()` | src/cv_fastcrrp.cpp | C++ | static | legacy | Cause-specific Harrell C (status 2 treated as censored), tied times skipped, `reverse` flag | Default orientation is protective (see section 2 note). Not reused: the new `pair_cindex()` is a fresh implementation with fixed orientation and survival::concordance ties. |
| `ipcw_cindex()` | src/cv_fastcrrp.cpp | C++ | static | legacy | Exact C++ translation of `wolbers_c()` given precomputed G | Not reused; `pair_cindex()` with `time_ties = "strict"` must reproduce it. |
| `cpp_predict_risk()` | src/cv_fastcrrp.cpp | C++ | Rcpp (internal) | current | x_test %*% coef for a lambda path | |
| `cpp_cv_cindex()` | src/cv_fastcrrp.cpp | C++ | Rcpp (internal) | current | C-index per lambda column, "normal" or "wolbers" | Backend of `cv_fastCrrp_cpp()`. |
| `pair_cindex()` | src/tune_scores.cpp | C++ | static | current | General pairwise C-index indexed by competing (censor/keep) x weights (none/wolbers/uno) x truncate, with survival::concordance ties or optional strict ties (eqs. 16-19). | Written from scratch; not derived from `src/cv_fastcrrp.cpp`. |
| `ipcw_brier()` | src/tune_scores.cpp | C++ | static | current | IPCW cause-1 Brier at a single time (eq:brier), gating per the "Gate rule" paragraph of sec:ipcw (def:factor). | Shares `G_Ti_minus` and `G(t)` with the C-index. |
| `G_at()`, `G_at_minus()`, `inv_factor_gated()`, `pair_weight()`, `row_cif()` | src/tune_scores.cpp | C++ | static | current | Step-function G lookups (binary search), gated single-factor / pair weights, and the row-wise CIF (eq:rowcif) used by every metric. | |
| `cpp_tune_scores()` | src/tune_scores.cpp | C++ | Rcpp | current | Scores J pairs on L metrics in one call from precomputed `lp`, `cumhaz`, G and gate; validates every dimension and range. | Metric names unknown to C++; new presets are added entirely in R. |
| `ipcw_control()`, `print.bhcrr_ipcw_control` | R/tune_ipcw.r | R | yes | current | Settings for the censoring estimator: `cens_source`, `stabilize` ("none" / numeric gate / `ess_gate()`), `eps_keep`. | |
| `ess_gate()`, `print.bhcrr_ess_gate` | R/tune_ipcw.r | R | yes | current | Marker: gate picked by the Kish ESS rule with `ess_frac`, `ess_min`. | |
| `horizon_quantile()`, `horizon_ess()`, prints | R/tune_ipcw.r | R | yes | current | Horizon strategies (quantile of cause-1 times; latest cause-1 inside ESS gate). | `horizon_ess` is non-increasing in `ess_frac` on the tested data. |
| `.ipcw_fit()` | R/tune_ipcw.r | R | no | current | Reverse KM step function, resolved gate, ESS and (for `ess_gate`) target / met flag for one evaluation set. | Caller decides whether rows are eval or training (`cens_source`). |
| `.km_censoring_fit()` | R/tune_ipcw.r | R | no | current | Reverse KM via `survival::survfit`; identical to `ref_G()`. | |
| `.G_at()`, `.G_at_minus()` | R/tune_ipcw.r | R | no | current | Vectorised `findInterval` lookups on `(G_times, G_values)`; G = 1 before the first step; `G(t-)` uses `left.open = TRUE`. | Match `ref_G_at` / `ref_G_at_minus`. |
| `.ess()` | R/tune_ipcw.r | R | no | current | Kish ESS of gated cause-1 event weights (eq:ess). | |
| `.ess_select()` | R/tune_ipcw.r | R | no | current | Smallest gate meeting the ESS target (candidates: 0 and distinct `G(T_i-)` of cause-1 events); max-ESS fallback with `ess_met = FALSE`. | |
| `.resolve_horizon()` | R/tune_ipcw.r | R | no | current | Scalar or strategy to a numeric horizon on given rows (quantile / ESS). | Errors clearly when no cause-1 event is observed. |
| `.baseline_cumhaz()` | R/predict.r | R | no | current | Vectorised \eqn{\hat\Lambda_0(u_k)} from the stored Breslow jumps (eq:breslow), per time via `sum(jumps[uftime <= t])`. | Bit-identical to the old scalar-time `.predict_cif()` sum. |
| `.predict_cif()` | R/predict.r | R | no | current | Per-subject CIF at one time (eq:rowcif) via `.baseline_cumhaz()`. | Scalar `prediction_time` only. |
| `.tune_metrics()` | R/tune_metrics.r | R | no | current | Metric registry: `type`, `competing`, `weights`, `truncate`, `time_ties`, `direction`, `needs`. | Add a metric preset in one entry; `uno_cr` left unregistered on purpose. |
| `.resolve_metrics()` | R/tune_metrics.r | R | no | current | Expands metric names to the parallel vectors the kernel accepts; honours a scalar `time_ties` override on C-index entries only. | |
| `.tune_eval_times()` | R/tune_metrics.r | R | no | current | Returns the horizon alone unless an IBS-like metric needs a grid; otherwise `eval_times` (validated, horizon appended) or `eval_n` equally spaced points on `(0, horizon]`. | |
| `.score_lp()` | R/tune_metrics.r | R | no | current | R driver that normalises `lp` and `cumhaz` shapes and calls `cpp_tune_scores()`. | Accepts `lp` vector / matrix; `cumhaz` K-vector / K x J matrix / K x J x M array. |
| `bhcrr_score()` | R/tune_metrics.r | R | yes | current | Front end: resolve horizon, fit IPCW on `fit$y` or `newy`, build `eval_times`, compute `lp` and `cumhaz`, call `.score_lp()`; returns a named vector with `horizon`, `gate`, `ess`, `ess_met` attributes. | Single fit; pooled-CV scoring is done elsewhere. |

## 5. Utilities

| Function | File | Exp | Status | Purpose | Notes |
|---|---|---|---|---|---|
| `%||%` | R/utils.r | yes | current | NULL default | |
| `.dedupe_warnings()` | R/utils.r | no | current | Collapse repeated warnings (wraps `fit_ssl_psdh` body, rsample calls) | |
| `leave_one_out_mean()` | R/utils.r | no | probably dead | Leave-one-out theta helper | The LOO theta was dropped 2026-11-12; no callers found in R/, sim/R, tests. |
| `permute_rows()`, `plot_score_heatmap()` | R/helpers.r | partly | scratch | Rough-draft helpers | Not on the tuning path. |

## 6. Grid generation and autotune (separate workstream; not used by the new stack)

| Function | File | Exp | Purpose |
|---|---|---|---|
| `bhcrr_autotune()`, `print.bhcrr_autotune()` | R/autotune.r | yes | Preflight, then `bhcrr_cv()`, then validate; widen grid on boundary max. **Widen loop not carried into the new stack.** |
| `bhcrr_tune_preflight()`, `print.bhcrr_preflight()` | R/autotune.r | yes | Derive theta, s1 band, s0 solve points; recommend a grid |
| `bhcrr_tune_validate()` | R/autotune.r | yes | Check a tuning frame for boundary maxima, flat surfaces |
| `.widen_seq()`, `.seq_unchanged()`, `.safe_zero_gap()` | R/autotune.r | no | Widening helpers |
| `s0_upper_range()`, `s1_range()`, `c_plus()`, `zero_gap()`, `safe_zero_gap()`, `solve_for_s0()`, `.safe_solve_s0()`, `.check_fix_s1()`, `.chk()` | R/cv_grid_diagnostics.r | mixed | Linear-model zero-gap helpers (Rockova and George 2018, sec. 2.1) |
| `bhcrr_check_grid()` | R/cv_grid_diagnostics.r | yes | Grid feasibility checks |
| `bhcrr_fg_curvature()`, `bhcrr_fg_curvature_shift()`, `.fg_ipcw()`, `.fg_risk_weights()`, `.fg_prep()` | R/cv_grid_diagnostics2.r | mixed | Fine-Gray coordinate-wise curvature H_jj at a beta |
| `bhcrr_s0_bounds()`, `bhcrr_s0_sweep()`, `.ssl_pstar0()`, `.ssl_lambda_star0()`, `.ssl_threshold()`, `.ssl_zero_gap()`, `.solve_lambda0()` | R/cv_grid_diagnostics2.r | mixed | Curvature-aware s0 bounds |

## 7. Archive (`R/Archive/`, outside the build)

`tune_ssl_psdh.r`, `cv_ssl_psdh.r`, `tuning_diagnostics.r`, `cv_fastCrrp.R`
(pure-R predecessor of `cv_fastCrrp_cpp`), `generate_foldid.r`. Superseded by
`bhcrr_cv()`; still referenced by legacy scripts under `sim/_legacy/`.

## 8. Planned (new tuning stack)

| Function | File | Lang | Exp | Purpose |
|---|---|---|---|---|
| `bhcrr_tune()` | R/tune.r | R | yes | Orchestrator: grid x splits x init, scoring, aggregation, collapse summary, selection |
| `print.bhcrr_tune()`, `summary.bhcrr_tune()` | R/tune.r | R | S3 | Display |
| `bhcrr_grid()` | R/tune.r | R | yes | Canonical grid from s0_seq, s1_seq |
| `.tune_grid()` | R/tune.r | R | no | Validate a user grid, add `pair` |
| `.tune_eval_spec()` | R/tune.r | R | no | Resolve horizon (global or per split) and eval_times |
| `bhcrr_tune_control()`, print | R/tune_control.r | R | yes | Tuning-only settings |
| `.tune_select()` | R/tune_control.r | R | no | Apply select_policy (preset or function) and pick the best eligible pair |
| `.validate_fit_args()` | R/cv_helpers.r | R | no | Shared fit_args validation (lifted from `bhcrr_cv_control`) |
| `bhcrr_tune_init()`, print | R/tune_init.r | R | yes | Init strategy (type + chain) |
| `.tune_split_init()` | R/tune_init.r | R | no | Compute one split's init |
| `.LASSO_fixed()` | R/tune_init.r | R | no | One fastCrrp fit at a fixed lambda |
| `bhcrr_resample_cv()`, `bhcrr_resample_boot()`, print | R/tune_resample.r | R | yes | Resampling specs |
| `bhcrr_splits()`, print | R/tune_resample.r | R | yes | Materialise splits |
| `.make_foldid()` | R/cv_helpers.r | R | no | Shared rsample fold logic |
| `bhcrr_collapse()` | R/tune_collapse.r | R | yes | Collapse diagnostics for one fit, optional lasso-equivalence check |
| `.collapse_stats()` | R/tune_collapse.r | R | no | null / collapsed / adaptive and counts from beta, theta, s0, s1 |
| `.tune_task()` | R/tune_worker.r | R | no | One parallel unit (split, or split x pair) |
| `.tune_fit_summary()` | R/tune_worker.r | R | no | Reduce a fit to lp, H0(times), conv, collapse fields |

---

## Changelog

- 2026-12-02: initial inventory of the pre-rewrite stack; planned functions listed.
- 2026-12-02: design revised (Harrell classic, survival::concordance ties, fresh C++ in src/tune_scores.cpp, IPCW stabilization and ESS, horizon strategies and scope, collapse = not null and at most one PIP > 0.5, flexible select_policy). Planned list updated; src/cv_fastcrrp.cpp helpers marked legacy, not reused.
- 2026-12-02: C++ scoring kernel implemented in `src/tune_scores.cpp` (`pair_cindex`, `ipcw_brier`, `cpp_tune_scores`, G lookups, `row_cif`). Moved from section 8 "Planned" to section 4 "Prediction and scoring" with status `current`; tests in `tests/testthat/test-tune-scores-cpp.R` and slow R references in `tests/testthat/helper-tune-scores-ref.R`.
- 2026-12-02: `pair_weight()` (C++ and R reference) now gates on ANY factor, not just `G(T_i-)`: the Wolbers type-A weight is bounded by `gate^-2` even when a censoring time ties with `T_i`. Kernel `time_ties` becomes a parallel per-metric vector so a single call can score "wolbers" under both tie conventions; `.call_kernel` recycles a scalar to length L for back-compat. Added a tie-case regression test and J > 1 batching tests (all metrics in one call, gate binding and not).
- 2026-12-02: R-level IPCW layer in `R/tune_ipcw.r`: `ipcw_control()`, `ess_gate()`, `horizon_quantile()`, `horizon_ess()` with validation and print methods; internal `.km_censoring_fit()`, `.G_at()`, `.G_at_minus()`, `.ess()`, `.ess_select()`, `.ipcw_fit()`, `.resolve_horizon()`. All outcome-only; identical to `ref_G` and the ref lookups the kernel tests pin against. Moved from section 8 "Planned" into section 4 "Prediction and scoring" with status `current`. Tests in `tests/testthat/test-tune-ipcw.R` include hand-worked ESS gate selection, a monotonicity check for `horizon_ess` vs `ess_frac`, and integration that feeds `.ipcw_fit()` output into `cpp_tune_scores()` and compares to `ref_cindex` / `ref_brier`.
- 2026-12-02: Scoring front end in `R/tune_metrics.r` (`.tune_metrics()` registry, `.resolve_metrics()`, `.tune_eval_times()`, `.score_lp()`, exported `bhcrr_score()`); `R/predict.r` gains `.baseline_cumhaz()` and refactors `.predict_cif()` onto it (bit-identical). Kernel validation now accepts `gate = 1` (the upper endpoint `.ess_select()` can return); test in `test-tune-scores-cpp.R` passes the `.ess_fixture` through `.ipcw_fit()` and `cpp_tune_scores()` and matches the references at that gate. Equation references in `src/tune_scores.cpp`, `tests/testthat/helper-tune-scores-ref.R` and this file switched from counted numbers to tex labels (eq:rkm, eq:ess, eq:pairw, eq:cindex, eq:brier, eq:ibs, eq:rowcif, def:factor); the previous "eq. 21" for the row-wise CIF corrected to eq:rowcif.
