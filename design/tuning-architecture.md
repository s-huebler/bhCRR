# bhCRR tuning rewrite: architecture

Status: draft, revised 2026-12-02 (decisions 1 to 3 closed; Uno-vignette
review folded in; gate applies to every weight factor). Branch: `tune_rewrite` (off `october_updates`).
This file is the source of truth for the Claude Code prompts that build the new
tuning stack. Companion file: `design/tuning-function-inventory.md`.

---

## 1. Goals and non-goals

Goals

1. Separate **resampling** (how train/test splits are made) from **tuning**
   (how a grid is scored and a pair selected). Today `bhcrr_cv_control()` mixes
   the two.
2. Metrics: Wolbers IPCW C-index (existing), classic Harrell C-index, Brier
   score at the horizon, integrated Brier score (IBS). Later: competing-risks
   Uno C-index (randomForestSRC vignette "uno"), added as a preset of the
   general pairwise kernel with no new C++.
3. Resampling: repeated K-fold CV (existing) and bootstrap with out-of-bag
   (OOB) evaluation.
4. Replace the `warm_start` flag with an **init strategy** with cheap per-split
   options.
5. **Collapse diagnostics** per (split, pair), summarised per pair.
6. All scoring in a freshly written C++ layer: one general pairwise C-index
   kernel, one IPCW Brier kernel, censoring weights computed once per
   evaluation set and shared by every pair and metric.
7. Optional IPCW weight **stabilization** (gating) and **ESS**-based choices
   of the gate and of the horizon.

Non-goals

- Grid generation. The new stack takes a grid and never widens it.
  `bhcrr_autotune()` and its widen loop are not called and not ported.
- Changes to `fit_ssl_psdh()`.
- Deleting `bhcrr_cv()`, `bhcrr_cv_control()`, `cv_fastCrrp_cpp()` or
  `src/cv_fastcrrp.cpp`. They stay untouched (legacy) until the equivalence
  test passes; retirement is a separate decision.
- Not now: O(n log n) Fenwick-tree concordance; Efron .632 / .632+ bootstrap
  estimators.

---

## 2. Data flow

```
grid (data.frame s0, s1)    resample spec                 control
        |                        |                           |
  .tune_grid()          bhcrr_splits(y, resample)    bhcrr_tune_control()
        |                        |              (init, metrics, horizon, ipcw,
        |                        |               collapse, selection, execution)
        +-----------> bhcrr_tune(x, y, grid, resample | splits, control) <---+
                                 |
         .tune_eval_spec(): resolve the horizon (global, or per split) and
                            the evaluation time grid
                                 |
         Phase 1  per split      .tune_split_init()            parallel over splits
         Phase 2  per task       .tune_task()                  parallel over tasks
                                   fit_ssl_psdh() per pair
                                   .tune_fit_summary(): lp_test, H0(eval_times),
                                     conv, iterations, elapsed, collapse stats
                                   .ipcw_fit() once per split (eval or train rows)
                                   .score_lp() -> C++ kernels    (per split)
         Phase 3  parent         pooled scores (CV only), aggregation,
                                 collapse table, selection
                                 |
                                 v
                        object of class "bhcrr_tune"
```

---

## 3. Objects

### 3.1 Grid

- Input `grid`: a data.frame with numeric columns `s0`, `s1` (other columns
  ignored). Rows with `s1 <= s0` are dropped with a message; zero valid rows is
  an error. A `pair` integer id (1..J) is added.
- Row order is the chain order when `init$chain = TRUE`. No reordering, no
  widening.
- `bhcrr_grid(s0_seq, s1_seq)`: exported convenience returning the canonical
  traversal order (identical to `.cv_grid()`).

### 3.2 Resampling spec and splits

Specs (no data):

- `bhcrr_resample_cv(nfolds = 10, ncv = 2, strata = c("cause1","status","none"), pool = 0.01, foldid = NULL)`
- `bhcrr_resample_boot(B = 50, strata = c("cause1","status","none"))`

Materializer `bhcrr_splits(y, resample, seed = NULL)` returns class
`"bhcrr_splits"`:

- `$splits`: list of length S; each `list(id, group, train, test)`. `train`
  may contain repeats (bootstrap); `test` is unique row indices.
- `$method` (`"cv"` / `"boot"`), `$n`, `$S`, `$n_groups`.
- `$poolable`: TRUE for CV (the test sets within a group partition 1..n).
- `$foldid`: n x ncv matrix (CV only).
- `$summary`: data.frame(split, group, n_train, n_train_unique, n_test,
  test_cause1, train_cause1).

CV reuses the rsample logic of `bhcrr_make_folds()` via an internal
`.make_foldid()`; same RNG state in, same foldid out. Bootstrap samples n rows
with replacement, within strata when stratified; OOB =
`setdiff(1:n, unique(train))`; one warning lists splits whose OOB set has no
cause-1 event. `bhcrr_tune()` accepts a spec or a ready splits object.

Bootstrap training sets have n rows (about 0.632 n unique); anything that
depends on the number of rows a fit sees should use n for bootstrap and
n(K-1)/K for CV.

### 3.3 Init strategy (replaces `warm_start`)

`bhcrr_tune_init(type = "zero", chain = FALSE, lambda = NULL, args = list(), init = NULL)`

| type | cost per split | notes |
|---|---|---|
| `"zero"` | none | Cheapest; null start is where collapse to the null model is most likely. |
| `"lasso_bic"` | 1 fastCrrp path fit | Existing `.LASSO_bic`. |
| `"lasso_fixed"` | 1 fastCrrp fit at one lambda | New `.LASSO_fixed`; `lambda` required; `getBreslowJumps = FALSE`. |
| `"lasso_cv"` | k + 1 path fits | Existing `.LASSO_cv`; back-compat and the equivalence test. |
| `"supplied"` | none | `init` is a length-p vector (shared across splits: warns once, `$init_shared = TRUE`) or a list of length S. |
| a function | user | Contract of `init_methods.r`. |

`chain = FALSE` (default): every (split, pair) fit starts from the split's
init; parallel width S x J. `chain = TRUE`: pair j starts from pair j-1's
converged coefficients within a split (today's `warm_start = TRUE`), with
chain repair on failure; parallel width S. Inits are always computed on the
split's own training rows; returned as `$inits[[s]]`, accepted back via
`inits =`.

### 3.4 Control (tuning only, nothing about folds)

```r
bhcrr_tune_control(
  metrics        = c("wolbers", "harrell", "ibs"),
  select         = "wolbers",
  aggregate      = c("auto", "pooled", "mean"),  # auto: pooled for CV, mean for boot
  horizon        = horizon_quantile(0.5),        # numeric scalar, or a horizon strategy
  horizon_scope  = c("global", "split"),
  eval_n         = 50L,         # points on (0, horizon] for IBS
  eval_times     = NULL,        # or an explicit grid (global scope only)
  ipcw           = ipcw_control(),
  time_ties      = c("survival", "strict"),  # strict only to reproduce wolbers_c()
  init           = bhcrr_tune_init(),
  fit_args       = list(),      # same validation as bhcrr_cv_control (shared helper)
  collapse       = list(pip_threshold = 0.5, max_slab = 1L),
  select_policy  = "all",       # see 3.7
  parallel       = FALSE,
  workers        = NULL,
  seed           = NULL,
  keep_coefs     = FALSE,
  keep_predictions = FALSE
)
```

**Horizon.** `horizon` is either a positive scalar (a-priori, preferred for
the manuscript) or a strategy object:

- `horizon_quantile(q = 0.5)`: the q quantile of cause-1 event times.
- `horizon_ess(ess_frac = 0.2, ess_min = 20)`: the latest cause-1 event time
  whose IPC weight survives the ESS gate (section 3.5). Note that the ESS
  rule was designed to stabilise weights, not to pick a clinically
  meaningful time; with a loose target it can land late in the tail.

`horizon_scope`:

- `"global"` (default): the strategy is applied once to the full data. It is
  model-free, so this uses outcomes only, never a fitted model. Required for
  pooled aggregation (section 3.5, pooling).
- `"split"`: the strategy is applied to each split's training rows, and that
  split is scored at its own horizon. Allowed only with `aggregate = "mean"`.
  The aggregate is then a mean of estimates at different but identically
  chosen horizons.

Validation: `select` must be in `metrics`; metrics must be in the registry;
`aggregate = "pooled"` with `horizon_scope = "split"` is an error here;
pooled with a non-poolable splits object is an error in `bhcrr_tune`.

### 3.5 Scoring

#### Censoring weights: `ipcw_control()` and `.ipcw_fit()`

```r
ipcw_control(
  cens_source = c("eval", "train"),
  stabilize   = "none",   # "none" | numeric gate g in (0, 1) | ess_gate(ess_frac = 0.2, ess_min = 20)
  eps_keep    = .Machine$double.eps
)
```

- G is the reverse Kaplan-Meier of the censoring distribution: censoring
  (status 0) is the event, any observed event (status 1 or 2) is censored.
- `cens_source = "eval"` (default) fits G on the evaluation rows, as
  `wolbers_c()` does; for pooled CV the evaluation rows are all n rows of the
  group. `"train"` fits G on the split's training rows and evaluates it at
  the test times (vignette convention); allowed only with mean aggregation.
- `.ipcw_fit(time, status, ipcw)` returns the step function (unique times,
  G values) plus the resolved gate and the ESS. It is computed once per
  evaluation set and passed into the C++ kernels, which never estimate G
  themselves.
- **Factor.** A factor of a weight is a value of G whose reciprocal enters
  it. Pair weights have two: G(T_i-) and G(T_i) for a Wolbers type-A pair;
  G(T_i-) and G(T_j-) for a type-B pair; G(T_i-) twice for an Uno type-A pair.
  The Brier weight has one: G(T_i-) for a row with an event by t, G(t) for a
  row still at risk.
- **Gate.** With gate g > 0, a weight becomes `eps_keep` when ANY of its
  factors is below g: the term stays in with negligible weight rather than
  being dropped. Without a gate, a zero factor gives weight 0 and the term is
  skipped. Every weight not replaced is then at most g^-2 (pairs) or g^-1
  (Brier) on any data. Gating only the index case's G(T_i-) would not give
  this bound: a censoring time tied with T_i can make G(T_i) < g <= G(T_i-).
- **ESS.** Over cause-1 events, w_i = G(T_i-)^-2 restricted to
  G(T_i-) >= g; ESS(g) = (sum w)^2 / sum w^2 (Kish). Target =
  max(ess_min, ceiling(ess_frac * d1)). `ess_gate()` picks the smallest g
  with ESS(g) >= target; when no candidate meets it (always when
  d1 < ess_min) it uses the smallest maximiser of ESS and sets
  `ess_met = FALSE`. A resolved gate can equal 1, so gates lie in [0, 1]; `horizon_ess()` reuses the same computation and
  returns the latest cause-1 event time with G(T-) >= g.
- ESS is reported for every evaluation set (in `$fits` and `$eval`) whatever
  `stabilize` is, so weight instability is visible even when no gate is used.

#### General pairwise C-index kernel

One C++ function, three factors:

| factor | values |
|---|---|
| `competing` | `"censor"`: status 2 treated as censored. `"keep"`: a subject with a competing event stays comparable to a cause-1 case at or after its time, as if it never fails from cause 1. |
| `weights` | `"none"`; `"wolbers"`: 1/(G(T_i-) G(T_i)) for pairs with T_i < T_j, 1/(G(T_i-) G(T_j-)) for competing-event pairs; `"uno"`: G(T_i-)^-2 and 1/(G(T_i-) G(T_j-)) respectively (future preset). |
| `truncate` | index cases restricted to T_i <= horizon, or not. |

Ties follow `survival::concordance`, implemented directly (not by skipping):

- Tied times, both cause-1 events: not comparable.
- Tied times, cause-1 event and a censored subject (or, under
  `competing = "censor"`, a status-2 subject): comparable, the event is
  taken to occur first.
- Tied times, cause-1 event and a competing event under `competing = "keep"`:
  comparable (the competing-event subject is removed from cause-1 risk).
- Tied risk scores in a comparable pair: half credit.
- `time_ties = "strict"` reproduces `wolbers_c()`, which compares
  event-versus-censored pairs only when T_i < T_j strictly. Used only by the
  equivalence test; default `"survival"`.

Orientation is fixed: higher predicted risk for the earlier cause-1 case is
concordant. There is no `reverse` argument.

Metric presets in the registry:

| name | competing | weights | truncate | score | direction |
|---|---|---|---|---|---|
| `harrell` | censor | none | no | CIF(horizon) | max |
| `wolbers` | keep | wolbers | yes | CIF(horizon) | max |
| `uno_cr` (later) | keep | uno | yes | CIF(horizon) | max |

#### Brier and IBS

- Brier at t, cause 1: indicator I(T_i <= t, D_i = 1) against CIF(t | x_i),
  weights 1/G(T_i-) for T_i <= t with D_i in {1, 2}, 1/G(t) for T_i > t, 0
  for T_i <= t with D_i = 0; gate as above.
- IBS = (1 / horizon) * integral over [0, horizon] of BS(t), trapezoid rule
  with BS(0) = 0 over `eval_times`.

#### Why CIF, and why one horizon when pooling

- The scorer receives, per pair, the test-row linear predictors and H0 at the
  evaluation times, and forms CIF(t | x) = 1 - exp(-H0(t) exp(lp)).
- Within one fitted model, ranking by CIF(horizon) is the same as ranking by
  lp (when H0(horizon) > 0), so C-indices for a single split could use either.
- Pooled CV compares rows predicted by different fold models. Their lp values
  are on different scales (different coefficients, different baselines), so
  cross-fold pairs must be ranked on a quantity with a common meaning: the
  absolute risk CIF at a common time.
- Pooled C-index needs **one** horizon: a cross-fold pair (i in fold a, j in
  fold b) would otherwise compare F_a(tau_a | x_i) with F_b(tau_b | x_j),
  and since CIF increases in t, the row from the fold with the later horizon
  is mechanically ranked riskier. The index-case restriction T_i <= tau is
  also undefined for such a pair. Hence pooled aggregation requires
  `horizon_scope = "global"`.
- Mean aggregation (each split scored at its own horizon, then averaged) has
  no cross-split pairs, so split-specific horizons chosen by the same rule are
  fine there.

#### Kernel interface

```
.ipcw_fit(time, status, ipcw)      -> list(times, G, gate, ess, ess_target)

cpp_tune_scores(time, status,
                lp        [n x J],
                cumhaz    [K x J x M],   # H0 at eval_times, per pair, per model
                row_model [n],           # 0-based model index per row
                eval_times[K],           # horizon is the last element
                G_times, G_values, gate, eps_keep,
                metrics,                 # resolved presets (factors per metric)
                time_ties)
  -> J x length(metrics) matrix (NA where undefined)
```

M = 1 for per-split scoring, M = nfolds for pooled CV. lp is computed in R
(`x_test %*% beta`, as `.predict_cif()` does). R side:
`.baseline_cumhaz(object, times)` in `R/predict.r`; exported
`bhcrr_score(fit, newx, newy, horizon, metrics, ipcw, eval_times, eval_n)`.

### 3.6 Collapse diagnostics

Computed for every fit from the final beta and final theta. PIPs are
recomputed as `expected_inclusion_probs(s0, s1, beta, theta)`, because
`fit$pips` lags the final M-step by one iteration.

| field | definition |
|---|---|
| `n_nonzero` | number of nonzero beta |
| `n_slab` | number of j with pip_j > `pip_threshold` |
| `n_spike_nonzero` | number of j with beta_j != 0 and pip_j <= `pip_threshold` |
| `max_pip`, `sum_pip` | max and sum of pips |
| `theta` | final theta |
| `collapse_type` | `"null"` if n_nonzero = 0; `"collapsed"` if n_nonzero > 0 and n_slab <= `max_slab`; else `"adaptive"` |

Definition (decided): a fit is **collapsed** when it is not null and at most
one coefficient has PIP above 0.5 (`max_slab = 1`, `pip_threshold = 0.5`).
A null fit is not collapsed; it is reported separately.

Why a collapsed fit is a single lasso: the M-step uses lambda = 1/n with
penalty.factor_j = (1 - p_j)/s0 + p_j/s1, and fastCrrp applies
lambda * penalty.factor without rescaling (checked in the fastCrrp R source).
If every p_j is near 0, every effective penalty is near 1/(n s0).

Exported `bhcrr_collapse(fit, pip_threshold = 0.5, max_slab = 1L, check_lasso = FALSE)`;
`check_lasso = TRUE` refits one uniform LASSO at lambda = 1/(n s0) and reports
support Jaccard and max |delta beta|. Never called inside the tuning loop.

Per-pair summary in `$tuning`: `prop_collapsed` (collapsed only), `prop_null`,
`prop_adaptive`, `mean_n_slab`, `mean_n_nonzero`, `mean_theta`.

### 3.7 Selection policy (flexible; final default undecided)

`select_policy` is one of:

- `"all"`: every pair eligible (default for now).
- `"exclude_collapsed"`: eligible when `prop_collapsed <= max_prop` (default
  `max_prop = 0`, settable via `select_policy_args`).
- `"exclude_degenerate"`: same rule on `prop_collapsed + prop_null`.
- a function `function(tuning) -> logical(nrow(tuning))` returning
  eligibility, for anything else.

The best pair is the eligible row optimising `select` in the registry
direction. `$best_unrestricted` is stored whenever the policy removed the
unrestricted winner; `print()` always reports the selected pair's
`collapse` summary. No eligible pair is an error with a clear message.

---

## 4. Execution

- Phase 1 (inits): one task per split; skipped for `"zero"` and `"supplied"`.
- Phase 2: `chain = TRUE` gives one task per split over every pair;
  `chain = FALSE` one task per (split, pair).
- Workers return compact results (no fit objects): per pair `lp_test`,
  `cumhaz` at eval_times, `conv`, `iterations`, `elapsed`, collapse fields,
  per-split scores, coefs if `keep_coefs`. The split's `.ipcw_fit` is computed
  once and shared across its pairs.
- Parent: for pooled aggregation, one `.ipcw_fit` on the group's n rows and
  one kernel call per group for all pairs.
- `parallel::mclapply`, `L'Ecuyer-CMRG`, same worker-death checks, `$errors`,
  warning summary and all-failed `stop()` as `bhcrr_cv()`.

---

## 5. Output: class `"bhcrr_tune"`

- `$tuning`, one row per pair: `pair, s0, s1`; for each metric m: `m`,
  `m_sd`, and for pooled CV `m_split_sd`; then `n_fits`, `n_failed`,
  `n_not_converged`, `mean_iterations`, `prop_collapsed`, `prop_null`,
  `prop_adaptive`, `mean_n_slab`, `mean_n_nonzero`, `mean_theta`, `eligible`.
  - Pooled CV: `m` = mean over reps of the pooled score; `m_sd` = sd over reps;
    `m_split_sd` = mean within-rep sd of per-fold scores.
  - Mean aggregation: `m` = mean of split scores; `m_sd` = sd of split scores.
- `$best`, `$best_unrestricted` (when the policy changed the winner).
- `$split_scores`: long df (split, group, pair, s0, s1, metric, value).
- `$fits`: long df (split, group, pair, s0, s1, conv, iterations, elapsed,
  n_nonzero, n_slab, n_spike_nonzero, max_pip, sum_pip, theta, collapse_type,
  horizon, ess, gate).
- `$pooled`: long df (group, pair, metric, value), pooled CV only.
- `$eval`: horizon value(s), horizon source/strategy, scope, eval_times, and
  per evaluation set: ess, ess_target, gate.
- `$inits`, `$splits`, `$grid`, `$control`, `$errors`, `$timing`;
  `$coefs`, `$predictions` optional.
- Methods: `print`, `summary` (top-k table with collapse columns).

---

## 6. Files

New

- `R/tune.r`: `bhcrr_tune()`, print/summary, `.tune_grid()`, `bhcrr_grid()`, `.tune_eval_spec()`
- `R/tune_control.r`: `bhcrr_tune_control()`, print; `.tune_select()`
- `R/tune_init.r`: `bhcrr_tune_init()`, `.tune_split_init()`, `.LASSO_fixed()`
- `R/tune_resample.r`: `bhcrr_resample_cv()`, `bhcrr_resample_boot()`, `bhcrr_splits()`, prints
- `R/tune_ipcw.r`: `ipcw_control()`, `ess_gate()`, `horizon_quantile()`, `horizon_ess()`, `.ipcw_fit()`, `.ess()`, `.resolve_horizon()`
- `R/tune_metrics.r`: metric registry, `.score_lp()`, `bhcrr_score()`
- `R/tune_collapse.r`: `bhcrr_collapse()`, `.collapse_stats()`
- `R/tune_worker.r`: `.tune_task()`, `.tune_fit_summary()`
- `src/tune_scores.cpp`: fresh implementation, independent of
  `src/cv_fastcrrp.cpp`: internal `pair_cindex()`, `ipcw_brier()`,
  G step-function lookup with gating, and the exported `cpp_tune_scores()`

Modified, no behavior change

- `R/predict.r`: add `.baseline_cumhaz()`; `.predict_cif()` calls it
- `R/cv_helpers.r`: extract `.make_foldid()` and `.validate_fit_args()`

Untouched (legacy): `src/cv_fastcrrp.cpp`, `R/cv_fastCrrp_cpp.r`, `R/cv.r`,
`R/wolbers_c.r`.

---

## 7. Decisions

Closed

1. Harrell's C: classic (competing events censored, unweighted, no
   truncation), implemented as a preset of the general kernel; ties as
   `survival::concordance`. Competing-risks Uno and other alternatives later,
   as presets.
2. Bootstrap estimator: plain OOB mean. No .632 / .632+ for now.
3. Collapse: not null and at most one PIP above 0.5.
4. The C++ scoring layer is rewritten from scratch, with fixed orientation;
   the old `src/cv_fastcrrp.cpp` is left alone.
5. No Fenwick-tree speedup for now.

Open (current default in brackets)

6. Selection policy default. [`"all"`; options in 3.7.]
7. CV aggregation default. [Pooled within repetition, then mean across
   repetitions.]
8. Default metrics and selection. [wolbers, harrell, ibs; select on wolbers.]
9. Evaluation time grid for IBS. [50 equally spaced points on (0, horizon].]
10. Default horizon. [`horizon_quantile(0.5)`, global; an a-priori scalar for
    manuscript runs.]
11. Default stabilization. [`"none"`, so `bhcrr_cv` can be reproduced; ESS
    always reported.]

---

## 8. Validation plan

1. Kernel tests (small data with tied times and all status codes):
   - `harrell` equals `survival::concordance(Surv(time, status == 1) ~ risk, reverse = TRUE)`
     concordance, including tied times and tied scores.
   - `wolbers` with `time_ties = "strict"` equals `wolbers_c()` to 1e-12, for
     M = 1 and for M > 1 with a random `row_model`.
   - `wolbers` with `time_ties = "survival"` equals a slow R reference written
     from section 3.5; Brier and IBS equal slow R references; Brier(t) matches
     `riskRegression::Score` when installed.
   - Gating: gate below min G gives the ungated result; eps_keep terms are
     present but negligible; ESS and the selected gate match a hand
     computation; `horizon_ess` is non-increasing in `ess_frac` and
     `ess_min` (proved in `tuning-functions.tex`, Proposition "Monotonicity";
     checked in `test-tune-ipcw.R`).
2. Equivalence: `bhcrr_tune()` with `bhcrr_cv()`'s `foldid`,
   `bhcrr_tune_init("lasso_cv", chain = TRUE)`, `metrics = "wolbers"`,
   `time_ties = "strict"`, the same scalar horizon, `stabilize = "none"`,
   pooled aggregation reproduces `bhcrr_cv()`'s `score_mean`, `score_sd`,
   `score_fold_sd` and `$pooled` to 1e-10. New behavior is layered on after
   this passes.
3. Timing on the `Tuning_Strategies.qmd` data, old vs new, same settings.
