// src/tune_scores.cpp
//
// Fresh scoring kernel for the bhCRR tuning stack. Implements the
// general pairwise C-index (Section "Concordance" of
// design/tuning-functions.tex, eqs. eq:Aij / eq:Bij / eq:pairw /
// eq:cindex), the IPCW cause-1 Brier score (eq:brier) and the
// integrated Brier score (eq:ibs), and the row-wise CIF (eq:rowcif).
//
// Independent of src/cv_fastcrrp.cpp, which remains the legacy
// cv_fastCrrp_cpp()/wolbers_c() backend and is not referenced here.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Censoring step function
//
// G_times is strictly increasing; G_values is the right-continuous value
// of G on each step: G(t) = G_values[k] for G_times[k] <= t < G_times[k+1],
// and G(t) = 1 for t < G_times[0]. G(t-) uses the largest G_times strictly
// less than t.
// ---------------------------------------------------------------------------

static inline double G_at(const Rcpp::NumericVector& Gt,
                          const Rcpp::NumericVector& Gv,
                          double t) {
  if (Gt.size() == 0) return 1.0;
  Rcpp::NumericVector::const_iterator it =
    std::upper_bound(Gt.begin(), Gt.end(), t);
  if (it == Gt.begin()) return 1.0;
  return Gv[std::distance(Gt.begin(), it) - 1];
}

static inline double G_at_minus(const Rcpp::NumericVector& Gt,
                                const Rcpp::NumericVector& Gv,
                                double t) {
  if (Gt.size() == 0) return 1.0;
  Rcpp::NumericVector::const_iterator it =
    std::lower_bound(Gt.begin(), Gt.end(), t);
  if (it == Gt.begin()) return 1.0;
  return Gv[std::distance(Gt.begin(), it) - 1];
}

// Single-factor inverse with gate: 1/factor, collapsed to eps_keep when
// factor < gate (gate > 0), 0 when ungated and factor <= 0. Used by the
// Brier weights, which have one factor per row.
static inline double inv_factor_gated(double factor,
                                      double gate,
                                      double eps_keep) {
  if (gate > 0.0 && factor < gate) return eps_keep;
  if (factor <= 0.0) return 0.0;
  return 1.0 / factor;
}

// Pair-weight rule per equation (eq:pairw). A pair weight has two
// factors (as defined in the tex "Weight factor" definition): for
// wolbers type-A, G(T_i-) and G(T_i); for wolbers type-B and uno
// type-B, G(T_i-) and G(T_j-); for uno type-A, G(T_i-) twice. With
// gate > 0, the whole weight is replaced by eps_keep when ANY factor
// is below gate; this bounds the kept weight by gate^-2 even when a
// censoring time ties with T_i. Without a gate, a zero factor gives
// weight 0 and the pair is skipped (matching wolbers_c()).
static inline double pair_weight(const std::string& weights,
                                 bool is_A,
                                 double G_Ti_minus,
                                 double G_Ti,
                                 double G_Tj_minus,
                                 double gate,
                                 double eps_keep) {
  if (weights == "none") return 1.0;
  double a = G_Ti_minus;
  double b;
  if (weights == "wolbers") {
    b = is_A ? G_Ti : G_Tj_minus;
  } else { // uno
    b = is_A ? G_Ti_minus : G_Tj_minus;
  }
  if (gate > 0.0 && (a < gate || b < gate)) return eps_keep;
  if (a <= 0.0 || b <= 0.0) return 0.0;
  return 1.0 / (a * b);
}

// ---------------------------------------------------------------------------
// Pair-based C-index (eqs. eq:Aij, eq:Bij, eq:pairw, eq:cindex). Risk
// is the per-row CIF at the horizon; higher risk for the earlier
// cause-1 case is concordant.
// ---------------------------------------------------------------------------

static double pair_cindex(const Rcpp::NumericVector& time,
                          const Rcpp::IntegerVector& status,
                          const std::vector<double>& risk,
                          const Rcpp::NumericVector& G_Ti,
                          const Rcpp::NumericVector& G_Ti_minus,
                          double horizon,
                          const std::string& competing,
                          const std::string& weights,
                          bool truncate,
                          const std::string& time_ties,
                          double gate,
                          double eps_keep) {
  const int n = time.size();
  const bool strict = (time_ties == "strict");
  const bool keep   = (competing == "keep");
  double num = 0.0, den = 0.0;

  for (int i = 0; i < n; ++i) {
    if (status[i] != 1) continue;
    if (truncate && time[i] > horizon) continue;
    if (!R_finite(risk[i])) continue;
    const double Ti = time[i];

    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      if (!R_finite(risk[j])) continue;
      const double Tj = time[j];
      const int    Dj = status[j];

      // Comparable indicators. A_ij and B_ij are mutually exclusive by
      // construction (eqs. eq:Aij / eq:Bij): A is "i's event precedes
      // j's time"; B is "j's competing event precedes or ties i's
      // time" (keep only).
      bool is_A = false, is_B = false;
      if (Tj > Ti) {
        is_A = true;
      } else if (Tj == Ti) {
        if (!strict) {
          if (Dj == 0 || (Dj == 2 && !keep)) is_A = true;
        }
        if (keep && Dj == 2) is_B = true;
      } else { // Tj < Ti
        if (keep && Dj == 2) is_B = true;
      }
      if (!is_A && !is_B) continue;

      const double w = pair_weight(weights, is_A,
                                   G_Ti_minus[i], G_Ti[i], G_Ti_minus[j],
                                   gate, eps_keep);
      if (w <= 0.0) continue;

      double q;
      if (risk[i] > risk[j])      q = 1.0;
      else if (risk[i] < risk[j]) q = 0.0;
      else                        q = 0.5;

      num += w * q;
      den += w;
    }
  }
  if (den <= 0.0) return NA_REAL;
  return num / den;
}

// ---------------------------------------------------------------------------
// IPCW cause-1 Brier at a single time t (eq:brier). risk_t[i] is the
// per-row CIF F_hat(t | x_i); rows with NA predictions are excluded
// from n_E (and from the sum).
// ---------------------------------------------------------------------------

static double ipcw_brier(const Rcpp::NumericVector& time,
                         const Rcpp::IntegerVector& status,
                         const std::vector<double>& risk_t,
                         double t,
                         const Rcpp::NumericVector& Gt,
                         const Rcpp::NumericVector& Gv,
                         const Rcpp::NumericVector& G_Ti_minus,
                         double gate,
                         double eps_keep) {
  const int n = time.size();
  const double G_t = G_at(Gt, Gv, t);

  double total = 0.0;
  int n_E = 0;
  for (int i = 0; i < n; ++i) {
    if (!R_finite(risk_t[i])) continue;
    n_E++;
    // Rows censored before t have weight 0 by construction and
    // contribute nothing to the sum (eq:brier, second indicator
    // vanishes and the first requires D_i != 0).
    if (time[i] <= t && status[i] == 0) continue;
    const double factor = (time[i] <= t) ? G_Ti_minus[i] : G_t;
    const double w = inv_factor_gated(factor, gate, eps_keep);
    if (w <= 0.0) continue;
    const double N1 = (time[i] <= t && status[i] == 1) ? 1.0 : 0.0;
    const double diff = N1 - risk_t[i];
    total += w * diff * diff;
  }
  if (n_E == 0) return NA_REAL;
  return total / static_cast<double>(n_E);
}

// ---------------------------------------------------------------------------
// Row-wise CIF (eq:rowcif): F(t | x) = 1 - exp(-H0(t) * exp(lp)).
// Same operation order as R/predict.r:.predict_cif(). NA propagates.
// ---------------------------------------------------------------------------

static inline double row_cif(double H0, double lp) {
  if (!R_finite(lp) || !R_finite(H0)) return NA_REAL;
  return 1.0 - std::exp(-H0 * std::exp(lp));
}

// ---------------------------------------------------------------------------
// Exported scoring kernel.
// ---------------------------------------------------------------------------

//' Scoring kernel for the bhCRR tuning stack
//'
//' Evaluates one or more concordance, Brier and integrated Brier metrics
//' for every hyperparameter pair \code{j = 1, ..., J} with a single
//' shared censoring estimate. The kernel knows nothing about metric
//' names: new presets can be added entirely in R by extending the metric
//' registry that supplies \code{metric_type}, \code{competing},
//' \code{weights} and \code{truncate}.
//'
//' @param time Numeric vector of length n, observed times.
//' @param status Integer vector of length n with codes 0 (censored),
//'   1 (cause-1 event) and 2 (competing event).
//' @param lp Numeric matrix (n x J) of linear predictors, one column per
//'   grid pair.
//' @param cumhaz Numeric 3D array of baseline cumulative hazards with
//'   \code{dim = c(K, J, M)}: \eqn{\Lambda_0(u_k)} at the K evaluation
//'   times, per pair j, per fitted model m. For per-split scoring
//'   \code{M = 1}; for pooled CV \code{M} equals the number of folds and
//'   \code{row_model[i]} indexes the model that predicted row i.
//' @param row_model Integer vector of length n, 0-based model index per
//'   row (values in \code{0:(M-1)}).
//' @param eval_times Strictly increasing positive numeric vector of
//'   length K. The horizon \eqn{\tau} is \code{eval_times[K]}; it is
//'   also the evaluation time used by the \code{"cindex"} and
//'   \code{"brier"} metrics.
//' @param G_times,G_values Censoring step function:
//'   \eqn{\hat G(t) = } \code{G_values[k]} for
//'   \code{G_times[k] <= t < G_times[k+1]}, and \eqn{\hat G(t) = 1} for
//'   \code{t < G_times[1]}. Computed outside the kernel by
//'   \code{.ipcw_fit()} and shared by every pair and metric.
//' @param gate Numeric scalar in \eqn{[0, 1]}. A weight factor
//'   \eqn{1/\hat G(v)} with \eqn{\hat G(v) <} \code{gate} collapses the
//'   entire weight to \code{eps_keep}. \code{gate = 0} disables gating;
//'   any zero factor then skips the pair/row (matches \code{wolbers_c}).
//'   \code{gate = 1} keeps only events observed before the first
//'   censoring time (the upper endpoint used by \code{.ess_select}).
//' @param eps_keep Non-negative residual weight assigned to gated
//'   factors.
//' @param metric_names Character vector of length L; used only as the
//'   column names of the returned matrix.
//' @param metric_type Character vector of length L, each entry one of
//'   \code{"cindex"}, \code{"brier"}, \code{"ibs"}.
//' @param competing,weights,truncate Parallel character vectors of
//'   length L describing each concordance metric (ignored for
//'   \code{"brier"} and \code{"ibs"}): \code{competing} is
//'   \code{"censor"} or \code{"keep"}; \code{weights} is \code{"none"},
//'   \code{"wolbers"} or \code{"uno"}; \code{truncate} is \code{"yes"}
//'   or \code{"no"}.
//' @param time_ties Character vector of length L, parallel to the other
//'   metric vectors; each entry is \code{"survival"} (implementing the
//'   \code{survival::concordance} tie rules) or \code{"strict"} (drops
//'   the tie terms of \eqn{A_{ij}} to reproduce \code{wolbers_c()}).
//'   Ignored for \code{"brier"} and \code{"ibs"} entries.
//' @return Numeric matrix with \code{J} rows and \code{L} columns, with
//'   column names \code{metric_names}; entries are \code{NA} where the
//'   metric is undefined (zero denominator for a C-index, or an empty
//'   evaluation set for Brier/IBS).
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_tune_scores(const Rcpp::NumericVector& time,
                                    const Rcpp::IntegerVector& status,
                                    const Rcpp::NumericMatrix& lp,
                                    const Rcpp::NumericVector& cumhaz,
                                    const Rcpp::IntegerVector& row_model,
                                    const Rcpp::NumericVector& eval_times,
                                    const Rcpp::NumericVector& G_times,
                                    const Rcpp::NumericVector& G_values,
                                    double gate,
                                    double eps_keep,
                                    const Rcpp::CharacterVector& metric_names,
                                    const Rcpp::CharacterVector& metric_type,
                                    const Rcpp::CharacterVector& competing,
                                    const Rcpp::CharacterVector& weights,
                                    const Rcpp::CharacterVector& truncate,
                                    const Rcpp::CharacterVector& time_ties) {
  const int n = time.size();
  const int J = lp.ncol();
  const int L = metric_names.size();
  const int K = eval_times.size();

  // ----- Shape and range checks -----
  if (status.size() != n)
    Rcpp::stop("length(status) (%d) must equal length(time) (%d).",
               status.size(), n);
  if (lp.nrow() != n)
    Rcpp::stop("nrow(lp) (%d) must equal length(time) (%d).",
               lp.nrow(), n);
  if (row_model.size() != n)
    Rcpp::stop("length(row_model) (%d) must equal length(time) (%d).",
               row_model.size(), n);
  if (K < 1)
    Rcpp::stop("eval_times must have length >= 1.");
  if (eval_times[0] <= 0.0)
    Rcpp::stop("eval_times must be strictly positive.");
  for (int k = 1; k < K; ++k) {
    if (eval_times[k] <= eval_times[k - 1])
      Rcpp::stop("eval_times must be strictly increasing.");
  }

  Rcpp::RObject dim_attr = cumhaz.attr("dim");
  if (dim_attr.isNULL())
    Rcpp::stop("cumhaz must be an array with a 'dim' attribute of length 3.");
  Rcpp::IntegerVector dim = Rcpp::as<Rcpp::IntegerVector>(dim_attr);
  if (dim.size() != 3)
    Rcpp::stop("cumhaz must be a 3D array; got dim of length %d.", dim.size());
  if (dim[0] != K)
    Rcpp::stop("dim(cumhaz)[1] (%d) must equal length(eval_times) (%d).",
               dim[0], K);
  if (dim[1] != J)
    Rcpp::stop("dim(cumhaz)[2] (%d) must equal ncol(lp) (%d).", dim[1], J);
  const int M = dim[2];
  if (M < 1)
    Rcpp::stop("dim(cumhaz)[3] (%d) must be >= 1.", M);
  if (cumhaz.size() != K * J * M)
    Rcpp::stop("length(cumhaz) (%d) does not match prod(dim) (%d).",
               cumhaz.size(), K * J * M);

  for (int i = 0; i < n; ++i) {
    if (row_model[i] < 0 || row_model[i] >= M)
      Rcpp::stop("row_model must have values in 0..(M-1); row %d is %d (M = %d).",
                 i + 1, row_model[i], M);
  }

  if (G_times.size() != G_values.size())
    Rcpp::stop("length(G_times) (%d) must equal length(G_values) (%d).",
               G_times.size(), G_values.size());
  for (int k = 1; k < G_times.size(); ++k) {
    if (G_times[k] <= G_times[k - 1])
      Rcpp::stop("G_times must be strictly increasing.");
  }
  for (int k = 0; k < G_values.size(); ++k) {
    if (!R_finite(G_values[k]) || G_values[k] < 0.0 || G_values[k] > 1.0)
      Rcpp::stop("G_values must lie in [0, 1]; offending element at index %d.",
                 k + 1);
  }

  if (!R_finite(gate) || gate < 0.0 || gate > 1.0)
    Rcpp::stop("gate must lie in [0, 1].");
  if (!R_finite(eps_keep) || eps_keep < 0.0)
    Rcpp::stop("eps_keep must be non-negative and finite.");

  if (metric_type.size() != L || competing.size() != L ||
      weights.size() != L || truncate.size() != L ||
      time_ties.size() != L)
    Rcpp::stop("metric_type, competing, weights, truncate and time_ties must all have length %d (= length(metric_names)).",
               L);

  // Validate per-metric strings up front so we fail before the j-loop.
  for (int l = 0; l < L; ++l) {
    const std::string mt = Rcpp::as<std::string>(metric_type[l]);
    if (mt != "cindex" && mt != "brier" && mt != "ibs")
      Rcpp::stop("metric_type[%d] must be \"cindex\", \"brier\" or \"ibs\".",
                 l + 1);
    if (mt == "cindex") {
      const std::string c = Rcpp::as<std::string>(competing[l]);
      const std::string w = Rcpp::as<std::string>(weights[l]);
      const std::string t = Rcpp::as<std::string>(truncate[l]);
      const std::string tt = Rcpp::as<std::string>(time_ties[l]);
      if (c != "censor" && c != "keep")
        Rcpp::stop("competing[%d] must be \"censor\" or \"keep\".", l + 1);
      if (w != "none" && w != "wolbers" && w != "uno")
        Rcpp::stop("weights[%d] must be \"none\", \"wolbers\" or \"uno\".",
                   l + 1);
      if (t != "yes" && t != "no")
        Rcpp::stop("truncate[%d] must be \"yes\" or \"no\".", l + 1);
      if (tt != "survival" && tt != "strict")
        Rcpp::stop("time_ties[%d] must be \"survival\" or \"strict\".",
                   l + 1);
    }
  }

  // ----- Per-row G(T_i), G(T_i-), shared across pairs and metrics -----
  Rcpp::NumericVector G_Ti(n), G_Ti_minus(n);
  for (int i = 0; i < n; ++i) {
    G_Ti[i]       = G_at(G_times, G_values, time[i]);
    G_Ti_minus[i] = G_at_minus(G_times, G_values, time[i]);
  }

  const double horizon = eval_times[K - 1];
  const int KJ = K * J;

  Rcpp::NumericMatrix out(J, L);
  Rcpp::colnames(out) = metric_names;

  // Buffer reused across pairs. risk_eval[k][i] = F_hat(u_k | x_i).
  std::vector< std::vector<double> > risk_eval(K, std::vector<double>(n));
  std::vector<double> risk_horizon(n);

  for (int j = 0; j < J; ++j) {
    for (int k = 0; k < K; ++k) {
      for (int i = 0; i < n; ++i) {
        const double H = cumhaz[k + j * K + row_model[i] * KJ];
        risk_eval[k][i] = row_cif(H, lp(i, j));
      }
    }
    for (int i = 0; i < n; ++i) risk_horizon[i] = risk_eval[K - 1][i];

    for (int l = 0; l < L; ++l) {
      const std::string mt = Rcpp::as<std::string>(metric_type[l]);
      if (mt == "cindex") {
        const std::string c = Rcpp::as<std::string>(competing[l]);
        const std::string w = Rcpp::as<std::string>(weights[l]);
        const std::string t = Rcpp::as<std::string>(truncate[l]);
        const std::string tt = Rcpp::as<std::string>(time_ties[l]);
        out(j, l) = pair_cindex(time, status, risk_horizon,
                                G_Ti, G_Ti_minus, horizon,
                                c, w, t == "yes",
                                tt, gate, eps_keep);
      } else if (mt == "brier") {
        out(j, l) = ipcw_brier(time, status, risk_horizon, horizon,
                               G_times, G_values, G_Ti_minus,
                               gate, eps_keep);
      } else { // "ibs"
        // Trapezoid over (u_0 = 0, u_1, ..., u_K = tau) with BS(0) = 0.
        double ibs = 0.0;
        double prev_t = 0.0;
        double prev_bs = 0.0;
        bool defined = true;
        for (int k = 0; k < K; ++k) {
          const double t = eval_times[k];
          const double bs = ipcw_brier(time, status, risk_eval[k], t,
                                       G_times, G_values, G_Ti_minus,
                                       gate, eps_keep);
          if (!R_finite(bs)) { defined = false; break; }
          ibs += 0.5 * (t - prev_t) * (bs + prev_bs);
          prev_t = t;
          prev_bs = bs;
        }
        out(j, l) = defined ? (ibs / horizon) : NA_REAL;
      }
    }
  }

  return out;
}
