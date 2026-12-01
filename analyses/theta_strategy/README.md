# analyses/theta_strategy

How the three `theta_update` rules in `fit_ssl_psdh()` behave from a null
initialization, and when the spike-and-slab lasso collapses into a plain lasso
(every nonzero coefficient estimated from the spike). Formalizes the exploration
in `sim/local/null_init_probe.R` and `analyses/null_inits.qmd`. Background is in
`collapse.tex`.

## Design

| | |
|---|---|
| Scenario | `independence.02` (current): the `equalblocks.01` signal (n = 500, 30 actives, \|beta1\| in [0.25, 0.75], beta2 = -beta1) with every predictor independent, `cens_rate = 1.8` (about 33% censored). `independence.01` is the same with `cens_rate = 0.05`, which turned out to censor only about 2% (the rate is an exponential censoring rate, not a proportion) |
| p | 5000 (the first smoke tests used p = 1000; archived under `results/_archive/`) |
| Start | `init = rep(0, p)`, full data, no CV |
| Fixed | s1 = 0.5, theta0 = 0.5, theta ~ Beta(1, 1) (a = b = 1), maxit = 200, epsilon = 1e-4 |
| Crossed | `theta_update` in {count, expected, expected_clamp} x s0 |
| s0 | test: {0.001, 0.005, 0.01, 0.02, 0.035, 0.05, 0.07}; full: {0.01, 0.02, 0.04, 0.08} |
| Runs | test: 1-5; full: 1-200 |
| Reference | one plain lasso per (dataset, s0) with weight 1/s0 on every coefficient |

Datasets are seeded with `.derive_seed(scenario, p, run_id)` and built by
`sim_data()`, so they are the datasets `run_one()` would build. All cells
within a dataset share the data, so comparisons across rules are paired. A b = p
arm was in the first test run and was dropped (2026-11-12); `run.R` still accepts
`b_arms = c("1", "p")`.

Each replicate also gets an independent test set from the same scenario, seeded
with `.derive_seed("<scenario>-test", p, run_id)`, used only for the held-out
C-index.

## What to expect

From beta = 0 every PIP equals the same value, so the first M-step is a lasso
with penalty close to 1/(n s0): 0.2, 0.1, 0.05 and 0.025 for s0 = 0.01, 0.02,
0.04 and 0.08 at n = 500. The reference lasso is the theta -> 0 limit of that
M-step.

* **expected** The first update ignores the data:
  theta1 = (p q + a - 1)/(p + a + b - 2), with q = theta0 (s0/s1) / (theta0 s0/s1 + 1 - theta0).
  For s0 = 0.02 that is 0.039. After that theta contracts by the multiplier M
  of collapse.tex whenever M < 1.
* **expected_clamp** Same path, floored at 0.001.
* **count** theta = (a + nonzero count)/(a + b + p) tracks the support of the
  spike lasso. It cannot reach 0, and it rises when many coefficients survive,
  which lowers the slab threshold. The risk is at large s0, where a dense spike
  lasso can let false positives into the slab.
* At p = 5000 and b = 1 the count floor is 1/5002 = 0.0002, five times below
  the clamp (0.001, fixed in `update_mixture_prob()`), so the clamp now holds
  theta well above the count rule's floor. The true sparsity is
  30/5000 = 0.006; with exactly the 30 true actives nonzero the count rule
  gives 31/5002 = 0.0062.

Slab threshold |beta|\* (P(slab | beta) = 0.5) at s1 = 0.5, p = 5000, n = 500:

| s0 | spike lasso penalty 1/(n s0) | theta = 0.5 | theta = 0.006 (true) | theta = 0.001 (clamp) | theta = 0.0002 (count floor) |
|---|---|---|---|---|---|
| 0.001 | 2.000 | 0.006 | 0.011 | 0.013 | 0.015 |
| 0.005 | 0.400 | 0.023 | 0.049 | 0.058 | 0.066 |
| 0.01 | 0.200 | 0.040 | 0.092 | 0.110 | 0.127 |
| 0.02 | 0.100 | 0.067 | 0.174 | 0.211 | 0.245 |
| 0.035 | 0.057 | 0.100 | 0.292 | 0.360 | 0.421 |
| 0.05 | 0.040 | 0.128 | 0.412 | 0.512 | 0.601 |
| 0.07 | 0.029 | 0.160 | 0.576 | 0.722 | 0.853 |

True |beta1| runs from 0.29 to 0.72. At s0 = 0.07 even the true theta puts the
threshold above most true effects, and at the clamp floor no true effect can
reach the slab. `report.qmd` recomputes this table for the grid that was run.

## Outcomes

Per fit (`$fits`):
* theta (final, minimum), convergence, iterations, maxit or inner-solver failure
* nonzero / slab / spike counts, split into true and false positives
* slab threshold at the final theta
* outcome class:
  * null: no nonzero coefficients
  * collapsed: nonzero coefficients, all on the spike side
  * escaped: at least one slab coefficient
* distance to the reference lasso: support Jaccard, same support, L2 and max-abs difference
* L2 distance to the truth
* Wolbers IPCW C-index of the linear predictor at tau = (u_min + u_max)/2, on
  the training data (`c_train`, as in the main simulation) and on the
  independent test set (`c_test`)
* seconds and captured warnings

Slab or spike is decided at the final beta and `fit$theta` (the theta the next
E-step would use), with P(slab | beta) >= 0.5 meaning slab. The same definition
is used for every rule.

Per EM iteration (`$paths`):
* theta used and produced
* nonzero, slab and true-positive counts
* log M at the beta the E-step saw, and the observed log(theta_next / theta_used)

Per coefficient (`$coefs`), only for coefficients that are SSL-nonzero,
reference-nonzero or truly active:
* true beta, estimate, reference estimate
* PIP (final and used), penalty weight, origin

## Running

From the repo root:

```
Rscript analyses/theta_strategy/run.R test independence.02   # smoke test
Rscript analyses/theta_strategy/run.R full independence.02   # full run
```

Datasets run in parallel (`parallel::mclapply`, default
min(#runs, cores - 2)). The script ends with a timing table and a projection
for the full preset. Edit `presets$full$run_ids` in `run.R` once the test
timing is known. Runs are resumable: an existing `.rds` with the same design is
skipped, and one with a different design stops the run.

Then render `report.qmd` (params `preset`, default `"test"`, and `scenario`,
default `"independence.02"`), for example
`quarto render analyses/theta_strategy/report.qmd -P preset:full -P scenario:independence.02`, or
`report_test.qmd`, a copy fixed to the test results.

## Files

| File | Role |
|---|---|
| `run.R` | config, presets, parallel loop over datasets, timing report |
| `R/setup.R` | `ts_bootstrap()` (sources `sim/R/load.r`), `ts_dataset()`, `ts_test_dataset()` |
| `R/fit_cell.R` | `ts_fit_cell()` (one SSL fit from zero), `ts_ref_lasso()` |
| `R/summarise.R` | fit, path and coefficient tables; PIP, threshold, M and C-index helpers |
| `report.qmd` | figures and tables |
| `report_test.qmd` | `report.qmd` fixed to one scenario's test results (`scenario_name` at the top of the load chunk) |
| `results/<scenario>/<preset>/runs/*.rds` | output, gitignored by `analyses/**/*.rds`; earlier `independence.01` smoke tests are in `results/independence.01/_archive/` |
