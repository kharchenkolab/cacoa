// The R side of the cacoa core: Rcpp wrappers that turn R objects into the core's views and the core's outputs into R objects,
// plus the host hooks (interrupt checks, progress text). Entry points keep the names the R code calls.
// [[Rcpp::depends(RcppArmadillo, RcppEigen)]]
#include <RcppArmadillo.h>
#include <Rcpp.h>
#include <R_ext/Utils.h>

#include <algorithm>
#include <numeric>
#include <vector>

#include "cacoa/types.hpp"
#include "cacoa/utils.hpp"
#include "cacoa/neighbourhoods.hpp"
#include "cacoa/smooth.hpp"
#include "cacoa/pooled_stats.hpp"
#include "cacoa/cluster_free.hpp"
#include "cacoa/expression_shifts.hpp"
#include "cacoa/perm_stats.hpp"
#include "cacoa/lm_fit.hpp"
#include "cacoa/shift_kernel.hpp"
#include "cacoa/random_intercept.hpp"
#include "cacoa/pseudobulk.hpp"
#include "cacoa/sample_distances.hpp"
#include "cacoa/permutations.hpp"
#include "cf_accum_rcpp.h"
#include <RcppEigen.h>
#include "cacoa/local_fit.hpp"
#include "cf_common.h"
#include "parallel.h"

using namespace Rcpp;

namespace {

// ---- host hooks ----
void checkInterruptFn(void *) { R_CheckUserInterrupt(); }
// True when the user interrupted R; R_ToplevelExec keeps the longjmp of the interrupt away from the C++ frames.
bool rInterrupted() { return R_ToplevelExec(checkInterruptFn, nullptr) == FALSE; }
void rMessage(const char *text) { Rcpp::Rcout << text << std::flush; }
struct HookInstaller {
  HookInstaller() { cacoa::setHostHooks(cacoa::HostHooks{&rInterrupted, &rMessage, &Rcpp::Rcout, &Rcpp::Rcerr}); }
} hook_installer;

// ---- conversions ----
// A dgCMatrix as a column-compressed view over its slots (no copy; valid while the R object is protected by the call).
cacoa::CscView cscView(SEXP s) {
  if (!Rf_inherits(s, "dgCMatrix")) stop("a dgCMatrix is required");
  S4 m(s);
  IntegerVector dim = m.slot("Dim"), p = m.slot("p"), i = m.slot("i");
  NumericVector x = m.slot("x");
  cacoa::CscView v; v.nrow = dim[0]; v.ncol = dim[1]; v.indptr = p.begin(); v.indices = i.begin(); v.values = x.begin();
  return v;
}
cacoa::DenseView denseView(const NumericMatrix &m) { return cacoa::DenseView{m.nrow(), m.ncol(), m.begin()}; }

// A list of integer vectors as index lists; indices are shifted to 0-based when one_based and checked against n (if n >= 0).
cacoa::IndexLists indexLists(List lists, bool one_based, int n, const char *what) {
  cacoa::IndexLists out; out.offsets.reserve(lists.size() + 1);
  for (int k = 0; k < lists.size(); ++k) {
    IntegerVector ids = lists[k];
    for (int t = 0; t < ids.size(); ++t) {
      if (IntegerVector::is_na(ids[t])) continue;
      const int v = one_based ? ids[t] - 1 : ids[t];
      if (n >= 0 && (v < 0 || v >= n)) stop("%s %d has an index outside the cells", what, k + 1);
      out.indices.push_back(v);
    }
    out.offsets.push_back((int)out.indices.size());
  }
  return out;
}
List indexListsToR(const cacoa::IndexLists &lists) {
  List res(lists.size());
  for (int k = 0; k < lists.size(); ++k) res[k] = IntegerVector(lists.begin(k), lists.end(k));
  return res;
}
// A 1-based factor (NA allowed) as 0-based codes with -1 for NA.
std::vector<int> factorCodes(IntegerVector f) {
  std::vector<int> out(f.size());
  for (int i = 0; i < f.size(); ++i) out[i] = IntegerVector::is_na(f[i]) ? -1 : f[i] - 1;
  return out;
}

} // namespace

// ---- utils ----
// [[Rcpp::export]]
NumericMatrix colwiseBinaryDistance(IntegerMatrix mat) {
  NumericMatrix res(mat.cols(), mat.cols());
  cacoa::colwiseBinaryDistance(mat.begin(), mat.rows(), mat.cols(), NA_INTEGER, res.begin());
  rownames(res) = colnames(res) = colnames(mat);
  return res;
}

// ---- neighbourhoods ----
// [[Rcpp::export]]
List knn_neighbourhoods(SEXP adj, int k, int n_cores = 1) {
  return indexListsToR(cacoa::knnNeighbourhoods(cscView(adj), k, n_cores));
}

// [[Rcpp::export]]
NumericMatrix neighbourhood_counts(List nn_ids, IntegerVector sample_of_cell, int n_samples, bool one_based = false) {
  const int n_cells = sample_of_cell.size();
  const cacoa::IndexLists units = indexLists(nn_ids, one_based, -1, "neighbourhood");
  const std::vector<int> soc = factorCodes(sample_of_cell);
  NumericMatrix cnt(units.size(), n_samples);
  cacoa::neighbourhoodCounts(units, soc.data(), n_cells, n_samples, cnt.begin());
  return cnt;
}

// ---- smoothing ----
// [[Rcpp::export]]
NumericMatrix chebyshev_smooth_cpp(SEXP lap, NumericMatrix X, double l_max, NumericVector coeffs, int n_steps, int n_cores) {
  NumericMatrix out(X.nrow(), X.ncol());
  cacoa::chebyshevSmooth(cscView(lap), denseView(X), l_max, coeffs.begin(), coeffs.size(), n_steps, n_cores, out.begin());
  return out;
}

// ---- pooled permutation summaries ----
// [[Rcpp::export]]
IntegerVector scan_call_counts_cpp(const NumericMatrix& S, double alpha, int n_cores) {
  return wrap(cacoa::scanCallCounts(S.begin(), S.nrow(), S.ncol(), alpha, n_cores));
}

// [[Rcpp::export]]
List pooled_scan_step_cpp(const NumericVector& s_obs, const NumericMatrix& sp, int tail, int n_cores) {
  NumericMatrix pp(sp.nrow(), sp.ncol()); NumericVector p(s_obs.size()), ge(s_obs.size());
  cacoa::pooledScanStep(s_obs.begin(), sp.begin(), sp.nrow(), sp.ncol(), tail, n_cores, pp.begin(), p.begin(), ge.begin());
  return List::create(Named("p") = p, Named("pp") = pp, Named("ge") = ge);
}

// [[Rcpp::export]]
IntegerVector scan_call_counts_raw_cpp(const NumericVector& s_obs, const NumericMatrix& sp, int tail, double alpha, int n_cores) {
  return wrap(cacoa::scanCallCountsRaw(s_obs.begin(), sp.begin(), sp.nrow(), sp.ncol(), tail, alpha, n_cores));
}

// [[Rcpp::export]]
List pooled_min_counts_cpp(const NumericVector& m_obs, const NumericVector& m_perm, int n_cores) {
  NumericVector cnt(m_obs.size()), R(m_obs.size());
  const double Nn = cacoa::pooledMinCounts(m_obs.begin(), m_obs.size(), m_perm.begin(), m_perm.size(), n_cores, cnt.begin(), R.begin());
  return List::create(Named("cnt") = cnt, Named("R") = R, Named("Nn") = Nn);
}

// [[Rcpp::export]]
IntegerVector scan_call_counts_std_cpp(const NumericVector& s_obs, const NumericMatrix& sp, double alpha, int n_cores) {
  return wrap(cacoa::scanCallCountsStd(s_obs.begin(), sp.begin(), sp.nrow(), sp.ncol(), alpha, n_cores));
}

// ---- cluster-free DE helpers ----
// [[Rcpp::export]]
std::vector<std::vector<int>> mapIds(std::vector<std::vector<int>> ids_vec, std::vector<int> id_map) {
  return cacoa::mapIds(ids_vec, id_map);
}

// [[Rcpp::export]]
NumericMatrix clusterFreeGeneMat(SEXP count_mat, IntegerVector sample_per_cell, List nn_ids, int min_n_obs_per_samp, int gi) {
  const cacoa::CscView cm = cscView(count_mat);
  std::vector<int> samp(sample_per_cell.begin(), sample_per_cell.end());     // 0-based sample per cell
  const cacoa::IndexLists nn = indexLists(nn_ids, false, -1, "nn_ids");
  const int n_samples = samp.empty() ? 0 : *std::max_element(samp.begin(), samp.end()) + 1;
  NumericMatrix Y(n_samples, cm.nrow);
  cacoa::clusterFreeGeneMat(cm, samp, nn, min_n_obs_per_samp, gi, NA_REAL, Y.begin());
  return Y;
}

// ---- expression shifts ----
// [[Rcpp::export]]
arma::mat estimateExpressionShiftsPairsLM(SEXP cm, IntegerVector sample_per_cell, List nn_ids, const arma::imat& pairs_mat,
                                          int min_n_obs_per_samp = 1, std::string dist = "cor", bool log_vecs = true,
                                          bool nn_one_based = false, bool pairs_one_based = true) {
  std::vector<int> soc(sample_per_cell.size());
  for (int i = 0; i < sample_per_cell.size(); ++i) {
    if (IntegerVector::is_na(sample_per_cell[i])) stop("sample_per_cell contains NA at position %d", i + 1);
    soc[i] = sample_per_cell[i] - 1;
  }
  const cacoa::IndexLists units = indexLists(nn_ids, nn_one_based, -1, "nn_ids");
  arma::imat pairs = pairs_mat; if (pairs.n_rows > 0 && pairs_one_based) pairs -= 1;
  return cacoa::expressionShiftsPairs(cscView(cm), soc, units, pairs, min_n_obs_per_samp, dist, log_vecs);
}

namespace {
// neighbour lists for the median filter: 0-based, in range, never empty (a value without neighbours keeps itself)
std::vector<std::vector<int>> filterLists(List nn_ids, size_t m, bool one_based) {
  std::vector<std::vector<int>> nn(m);
  for (size_t i = 0; i < m && i < (size_t)nn_ids.size(); ++i) {
    IntegerVector v = nn_ids[i]; nn[i].reserve(v.size());
    for (int a : v) { if (a == NA_INTEGER) continue; const int idx = one_based ? a - 1 : a; if (idx >= 0 && idx < (int)m) nn[i].push_back(idx); }
  }
  for (size_t i = 0; i < m; ++i) if (nn[i].empty()) nn[i].push_back((int)i);
  return nn;
}
std::vector<size_t> filterPositions(Nullable<IntegerVector> ids, size_t m, bool one_based) {
  std::vector<size_t> nz;
  if (ids.isNotNull()) { IntegerVector iv(ids.get()); for (int a : iv) { if (a == NA_INTEGER) continue; const int idx = one_based ? a - 1 : a; if (idx >= 0 && idx < (int)m) nz.push_back((size_t)idx); } }
  if (nz.empty()) { nz.resize(m); std::iota(nz.begin(), nz.end(), 0); }
  return nz;
}
}

// [[Rcpp::export]]
std::vector<double> applyMedianFilterES(const std::vector<double>& x, List nn_ids, Nullable<IntegerVector> non_zero_ids = R_NilValue, bool one_based = false) {
  const size_t m = x.size();
  if ((size_t)nn_ids.size() != m) stop("nn_ids length (%d) must equal length(x) (%d).", (int)nn_ids.size(), (int)m);
  return cacoa::medianFilter(x, filterLists(nn_ids, m, one_based), filterPositions(non_zero_ids, m, one_based));
}

// [[Rcpp::export]]
std::vector<double> adjustedZScoresMaxStat(const std::vector<double>& z_obs, int alt, const NumericVector& max_vals_in, const NumericVector& min_vals_in,
                                           double wins = 0.0, bool smooth = false, Nullable<List> nn_ids = R_NilValue, Nullable<IntegerVector> non_zero_ids = R_NilValue) {
  const size_t m = z_obs.size();
  std::vector<std::vector<int>> nn; std::vector<size_t> nz;
  if (smooth) { nn = nn_ids.isNotNull() ? filterLists(List(nn_ids.get()), m, false) : filterLists(List(0), m, false); nz = filterPositions(non_zero_ids, m, false); }
  return cacoa::adjustedZScoresMaxStat(z_obs, alt, std::vector<double>(max_vals_in.begin(), max_vals_in.end()),
                                       std::vector<double>(min_vals_in.begin(), min_vals_in.end()), wins, smooth, nn, nz);
}

// [[Rcpp::export]]
double estimateCorrelationDistance(const Eigen::VectorXd &v1, const Eigen::VectorXd &v2, bool centered) {
  return correlationDistance(v1, v2, centered);
}

// ---- permutation statistics of the pairwise-effects engine ----
// [[Rcpp::export]]
arma::vec permuted_contrast_F(const arma::mat& G, const arma::vec& a, const arma::mat& H, double cXc, int q, const arma::imat& P) { return cacoa::permuted_contrast_F(G, a, H, cXc, q, P); }

// [[Rcpp::export]]
arma::vec permuted_contrast_F_fl(const arma::mat& K1, const arma::mat& K2, const arma::mat& K3, const arma::mat& K4, const arma::vec& a, const arma::mat& H, double cXc, int q, const arma::imat& P) { return cacoa::permuted_contrast_F_fl(K1, K2, K3, K4, a, H, cXc, q, P); }

// [[Rcpp::export]]
arma::mat permuted_contrast_stats(const arma::mat& G, const arma::mat& X, const arma::mat& Z, const arma::mat& A, const arma::mat& H, const arma::vec& a, const arma::vec& cvec, double cXc, int q, const arma::vec& znum, const arma::vec& zden, const arma::imat& P, const arma::uvec& z_fixed, bool bias_correct = true, bool need_var = true) { return cacoa::permuted_contrast_stats(G, X, Z, A, H, a, cvec, cXc, q, znum, zden, P, z_fixed, bias_correct, need_var); }

// [[Rcpp::export]]
arma::mat permuted_contrast_stats_fl(const arma::mat& K1, const arma::mat& K2, const arma::mat& K3, const arma::mat& K4, const arma::mat& X, const arma::mat& Z, const arma::mat& A, const arma::mat& H, const arma::vec& a, const arma::vec& cvec, double cXc, int q, const arma::vec& znum, const arma::vec& zden, const arma::imat& P, bool bias_correct = true, bool need_var = true) { return cacoa::permuted_contrast_stats_fl(K1, K2, K3, K4, X, Z, A, H, a, cvec, cXc, q, znum, zden, P, bias_correct, need_var); }

// [[Rcpp::export]]
arma::mat permuted_term_stats(const arma::mat& G, const arma::mat& Hf, const arma::mat& Hr, const arma::mat& Zf, const arma::mat& Zr, double df, double nu, int qZf, int qZr, const arma::imat& P, bool need_disp = true) { return cacoa::permuted_term_stats(G, Hf, Hr, Zf, Zr, df, nu, qZf, qZr, P, need_disp); }

// [[Rcpp::export]]
arma::mat permuted_term_stats_fl(const arma::mat& K1, const arma::mat& K2, const arma::mat& K3, const arma::mat& K4, const arma::mat& Hf, const arma::mat& Hr, const arma::mat& Zf, const arma::mat& Zr, double df, double nu, int qZf, int qZr, const arma::imat& P, bool need_disp = true) { return cacoa::permuted_term_stats_fl(K1, K2, K3, K4, Hf, Hr, Zf, Zr, df, nu, qZf, qZr, P, need_disp); }

// [[Rcpp::export]]
arma::mat permuted_contrast_stats_w(const arma::mat& G, const arma::mat& X, const arma::mat& Z, const arma::vec& w, const arma::vec& cvec, const arma::vec& znum, const arma::vec& zden, const arma::imat& P, bool freedman_lane, const arma::vec& w_fl, const arma::uvec& z_fixed, bool bias_correct = true, bool need_var = true, int robust = 0, double k = 1.345, int maxit = 5) { return cacoa::permuted_contrast_stats_w(G, X, Z, w, cvec, znum, zden, P, freedman_lane, w_fl, z_fixed, bias_correct, need_var, robust, k, maxit); }

// [[Rcpp::export]]
arma::mat permuted_term_stats_w(const arma::mat& G, const arma::mat& Xf, const arma::mat& Xr, const arma::mat& Zf, const arma::mat& Zr, const arma::vec& w, const arma::imat& P, bool freedman_lane, const arma::vec& w_fl, bool need_disp = true, int robust = 0, double k = 1.345, int maxit = 5) { return cacoa::permuted_term_stats_w(G, Xf, Xr, Zf, Zr, w, P, freedman_lane, w_fl, need_disp, robust, k, maxit); }

// [[Rcpp::export]]
Rcpp::List weighted_contrast_fit(const arma::mat& G, const arma::mat& X, const arma::mat& Z, const arma::vec& base, const arma::vec& cvec, const arma::vec& znum, const arma::vec& zden, bool bias_correct = true, int robust = 0, double k = 1.345, int maxit = 5) {
  const cacoa::WeightedContrastFit f = cacoa::weighted_contrast_fit(G, X, Z, base, cvec, znum, zden, bias_correct, robust, k, maxit);
  return Rcpp::List::create(Rcpp::_["stats"] = f.stats, Rcpp::_["w"] = f.w, Rcpp::_["score"] = f.score);
}

// ---- the linear-model fitter ----
// [[Rcpp::export]]
Rcpp::List fit_and_randomize(const arma::mat& X, const arma::mat& Y, const arma::vec& contrast,
                             Rcpp::Nullable<Rcpp::NumericMatrix> Z = R_NilValue,
                             Rcpp::Nullable<Rcpp::List> perm_groups = R_NilValue,
                             int n_randomizations = 100,
                             std::string alternative = "two-sided",
                             bool return_residuals = true, bool return_sampled_fits = false, bool return_sampled_stats = false,
                             std::string robust = "none", double huber_k = 1.345, int huber_maxit = 8, double huber_tol = 1e-6,
                             std::string na_mode = "drop", double na_weight = 1e-4, std::string na_center = "mean",
                             double illcond_rcond = 1e-12, double pinv_tol = 0.0, int n_cores = 1,
                             Rcpp::Nullable<Rcpp::IntegerMatrix> perm_matrix = R_NilValue,
                             std::string statistic = "t",
                             bool pooled = false, Rcpp::NumericVector z_grid = Rcpp::NumericVector::create(), bool use_abs = true,
                             Rcpp::IntegerVector group = Rcpp::IntegerVector::create(), bool average = false,
                             Rcpp::Nullable<Rcpp::List> nn_graph = R_NilValue, bool closed_form = true, bool pooled_standardize = false,
                             Rcpp::NumericVector prior_var = Rcpp::NumericVector::create(), double prior_df = 0,
                             Rcpp::IntegerVector perm_units = Rcpp::IntegerVector::create(), Rcpp::IntegerVector perm_slots = Rcpp::IntegerVector::create()) {
  cacoa::FitOptions o;
  o.n_randomizations = n_randomizations; o.alternative = alternative; o.return_residuals = return_residuals; o.return_sampled_fits = return_sampled_fits;
  o.return_sampled_stats = return_sampled_stats; o.robust = robust; o.huber_k = huber_k; o.huber_maxit = huber_maxit; o.huber_tol = huber_tol;
  o.na_mode = na_mode; o.na_weight = na_weight; o.na_center = na_center; o.illcond_rcond = illcond_rcond; o.pinv_tol = pinv_tol; o.n_cores = n_cores;
  o.statistic = statistic; o.pooled = pooled; o.z_grid = arma::vec(z_grid.begin(), z_grid.size()); o.use_abs = use_abs;
  o.group = arma::ivec(group.begin(), group.size()); o.average = average; o.closed_form = closed_form; o.pooled_standardize = pooled_standardize;
  o.prior_var = arma::vec(prior_var.begin(), prior_var.size()); o.prior_df = prior_df;
  o.perm_units.assign(perm_units.begin(), perm_units.end()); o.perm_slots.assign(perm_slots.begin(), perm_slots.end());
  const arma::uword n = X.n_rows;
  // nuisance design
  arma::mat Zm; bool has_Z = false;
  if (Z.isNotNull()) { Rcpp::NumericMatrix zz(Z.get()); if (zz.ncol() > 0) { Zm = Rcpp::as<arma::mat>(zz); has_Z = true; } }
  // permutation cells (1-based row index vectors from R)
  std::vector<arma::uvec> blocks; bool has_blocks = false;
  if (perm_groups.isNotNull()) {
    has_blocks = true; Rcpp::List pg(perm_groups.get());
    for (int i = 0; i < pg.size(); ++i) { IntegerVector g = pg[i]; arma::uvec ug = as<arma::uvec>(g); if (ug.n_elem && ug.max() > 0) ug -= 1; blocks.push_back(std::move(ug)); }
  }
  // permutations: n x B, 1-based
  arma::umat Pm; bool has_P = false;
  if (perm_matrix.isNotNull()) {
    has_P = true; Rcpp::IntegerMatrix pm(perm_matrix.get());
    if ((arma::uword)pm.nrow() != n) stop("perm_matrix must have %d rows (one per unit), got %d", (int)n, pm.nrow());
    Pm.set_size(pm.nrow(), pm.ncol());
    for (int b = 0; b < pm.ncol(); ++b) for (int i = 0; i < pm.nrow(); ++i) {
      const int v = pm(i, b) - 1;
      if (v < 0 || v >= (int)n) stop("perm_matrix has an index outside 1..%d", (int)n);
      Pm(i, b) = (arma::uword)v;
    }
  }
  std::vector<std::vector<int>> nn; bool has_nn = false;
  if (nn_graph.isNotNull()) { has_nn = true; nn = cacoa_cf::neighbour_lists(Rcpp::List(nn_graph.get()), false, (int)Y.n_cols, true); }
  const cacoa::FitResult r = cacoa::fitAndRandomize(X, Y, contrast, has_Z ? &Zm : nullptr, has_blocks ? &blocks : nullptr, has_P ? &Pm : nullptr,
                                                    has_nn ? &nn : nullptr, o);
  Rcpp::List out = Rcpp::List::create(_["coef"] = r.coef, _["effect"] = r.effect, _["se"] = r.se, _["df"] = r.df, _["stat"] = r.stat, _["p_value"] = r.p_value,
                                      _["effect_perm_mean"] = r.effect_perm_mean, _["closed_form"] = r.closed_form);
  if (r.has_residuals) out["residuals"] = r.residuals;
  if (r.has_sampled_stats) { out["sampled_stats"] = r.sampled_stats; if (r.has_sampled_effects) out["sampled_effects"] = r.sampled_effects; }
  if (r.has_pooled) out["pooled"] = cacoa_cf::accumResult(r.pooled);
  if (r.has_sampled_fits) { Rcpp::List L(r.sampled_fits.size()); for (size_t j = 0; j < r.sampled_fits.size(); ++j) L[j] = Rcpp::wrap(r.sampled_fits[j]); out["sampled_fits"] = L; }
  return out;
}

// ---- the cluster-free shift kernel ----
namespace {
cacoa_prof::ProfOpts parseProfOpts(const Rcpp::List& opt) {
  cacoa_prof::ProfOpts o;
  o.scale = Rcpp::as<double>(opt["scale"]); o.dist = Rcpp::as<int>(opt["dist"]); o.noise = Rcpp::as<bool>(opt["noise"]);
  o.tau = Rcpp::as<bool>(opt["tau"]); o.correct = Rcpp::as<bool>(opt["correct"]);
  if (opt.containsElementNamed("disatt_floor")) o.disatt_floor = Rcpp::as<double>(opt["disatt_floor"]);
  if (opt.containsElementNamed("unit_detection")) o.unit_detection = Rcpp::as<double>(opt["unit_detection"]);
  if (o.noise) {   // the noise model: curves and the Poisson table
    o.mu_grid = Rcpp::as<std::vector<double>>(opt["mu_grid"]); o.phi = Rcpp::as<std::vector<double>>(opt["phi"]); o.tau2 = Rcpp::as<std::vector<double>>(opt["tau2"]);
    o.lam_grid = Rcpp::as<std::vector<double>>(opt["lam_grid"]); o.s_grid = Rcpp::as<std::vector<double>>(opt["s_grid"]); o.V1 = Rcpp::as<arma::mat>(opt["V1"]);
  }
  return o;
}
cacoa_gsd::GsdOpts parseGsdOpts(const Rcpp::List& opt) {
  cacoa_gsd::GsdOpts o;
  if (opt.containsElementNamed("mode")) o.mode = Rcpp::as<int>(opt["mode"]);
  if (opt.containsElementNamed("keep_genes")) o.keep_genes = Rcpp::as<int>(opt["keep_genes"]);
  if (opt.containsElementNamed("gamma")) o.gamma = Rcpp::as<double>(opt["gamma"]);
  if (opt.containsElementNamed("d0")) o.d0 = Rcpp::as<double>(opt["d0"]);
  if (opt.containsElementNamed("winsor_k")) o.winsor_k = Rcpp::as<double>(opt["winsor_k"]);
  if (opt.containsElementNamed("force_lm")) o.force_lm = Rcpp::as<int>(opt["force_lm"]);
  if (opt.containsElementNamed("fl_norm")) o.fl_norm = Rcpp::as<int>(opt["fl_norm"]);
  if (opt.containsElementNamed("symmetric")) o.sym = Rcpp::as<int>(opt["symmetric"]) != 0;
  return o;
}
// 1-based factor with the range check of the kernels
std::vector<int> sampleCodes(IntegerVector sample_per_cell, int n_samples) {
  std::vector<int> soc(sample_per_cell.size());
  for (int i = 0; i < sample_per_cell.size(); ++i) { const int v = sample_per_cell[i]; if (IntegerVector::is_na(v) || v < 1 || v > n_samples) stop("sample_per_cell must be a 1-based factor"); soc[i] = v - 1; }
  return soc;
}
cacoa::ShiftOptions shiftOptions(bool freedman_lane, bool bias_correct, int n_cores, int robust, double robust_k, NumericVector z_grid, IntegerVector group,
                                 bool keep_perm, bool average, const std::vector<std::vector<int>>* avg_nn, bool vectorize, bool standardize) {
  cacoa::ShiftOptions o; o.freedman_lane = freedman_lane; o.bias_correct = bias_correct; o.n_cores = n_cores; o.robust = robust; o.robust_k = robust_k;
  o.z_grid = arma::vec(z_grid.begin(), z_grid.size()); o.group = arma::ivec(group.begin(), group.size()); o.keep_perm = keep_perm; o.average = average;
  o.avg_nn = avg_nn; o.vectorize = vectorize; o.standardize = standardize; return o;
}
Rcpp::List shiftResult(const cacoa::ShiftResult& r) {
  Rcpp::List out = cacoa_cf::accumResult(r.pooled); out["shift"] = r.shift; out["n"] = r.n;
  if (!r.genes.empty()) {   // the per-unit gene vectors as a triplet table (1-based unit and gene indices)
    size_t nnz = 0; for (const arma::vec& v : r.gene_beta) nnz += v.n_elem;
    Rcpp::IntegerVector unit(nnz), gene(nnz); Rcpp::NumericVector beta(nnz), se(nnz); size_t t = 0;
    for (size_t k = 0; k < r.genes.size(); ++k) for (arma::uword g = 0; g < r.gene_beta[k].n_elem; ++g) { unit[t] = (int)k + 1; gene[t] = (int)r.genes[k][g] + 1; beta[t] = r.gene_beta[k][g]; se[t] = r.gene_se[k][g]; ++t; }
    out["genes"] = Rcpp::List::create(Rcpp::Named("unit") = unit, Rcpp::Named("gene") = gene, Rcpp::Named("beta") = beta, Rcpp::Named("se") = se);
  }
  return out;
}
}

// [[Rcpp::export]]
Rcpp::List cluster_free_shift_batch(const arma::mat& Y, const arma::imat& pairs, int n_samples, const arma::mat& X, const arma::vec& cvec,
                                    const arma::ivec& level_code, int min_samp_per_level, const arma::ivec& stratum, const arma::uvec& inset,
                                    const arma::imat& P, bool freedman_lane, bool bias_correct, int n_cores, int robust = 0, double robust_k = 1.345,
                                    Rcpp::NumericVector z_grid = Rcpp::NumericVector::create(), Rcpp::IntegerVector group = Rcpp::IntegerVector::create(), bool keep_perm = false,
                                    bool average = false, Rcpp::Nullable<Rcpp::List> avg_nn = R_NilValue, bool vectorize = true, bool standardize = true) {
  std::vector<std::vector<int>> nn_avg; if (average) { if (avg_nn.isNull()) stop("average needs avg_nn"); nn_avg = cacoa_cf::neighbour_lists(Rcpp::List(avg_nn.get()), false, (int)Y.n_cols, true); }
  const cacoa::ShiftOptions o = shiftOptions(freedman_lane, bias_correct, n_cores, robust, robust_k, z_grid, group, keep_perm, average, average ? &nn_avg : nullptr, vectorize, standardize);
  return shiftResult(cacoa::clusterFreeShiftBatch(Y, pairs, n_samples, X, cvec, level_code, min_samp_per_level, stratum, inset, P, o));
}

// [[Rcpp::export]]
Rcpp::List cf_unit_profiles(SEXP cm, Rcpp::IntegerVector sample_per_cell, Rcpp::List units, Rcpp::NumericVector lib,
                            int n_samples, int min_n_obs_per_samp, const arma::imat& pairs, Rcpp::List opts) {
  const cacoa::CscView v = cscView(cm);
  if (v.ncol != sample_per_cell.size() || v.ncol != lib.size()) stop("cm, sample_per_cell and lib must cover the same cells");
  const std::vector<int> soc = sampleCodes(sample_per_cell, n_samples);
  const cacoa::IndexLists ul = indexLists(units, false, -1, "unit");
  const std::vector<double> lb(lib.begin(), lib.end());
  const std::vector<cacoa::UnitProfileResult> res = cacoa::cfUnitProfiles(v, soc, ul, lb, n_samples, min_n_obs_per_samp, pairs, parseProfOpts(opts));
  Rcpp::List out(res.size());
  for (size_t k = 0; k < res.size(); ++k) {
    const cacoa_prof::Unit& u = res[k].unit;
    out[k] = Rcpp::List::create(Rcpp::Named("genes") = u.genes, Rcpp::Named("present") = u.present, Rcpp::Named("x") = u.x, Rcpp::Named("v") = u.v,
                                Rcpp::Named("w") = u.w, Rcpp::Named("mu") = u.mu, Rcpp::Named("c") = u.c, Rcpp::Named("nobs") = u.nobs, Rcpp::Named("y") = res[k].y,
                                Rcpp::Named("tau2") = u.t2);
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::List cf_phi_moments(SEXP cm, Rcpp::IntegerVector sample_per_cell, Rcpp::List units, Rcpp::NumericVector lib, int n_samples, int min_n_obs_per_samp) {
  const cacoa::CscView v = cscView(cm);
  if (v.ncol != sample_per_cell.size() || v.ncol != lib.size()) stop("cm, sample_per_cell and lib must cover the same cells");
  const std::vector<int> soc = sampleCodes(sample_per_cell, n_samples);
  const cacoa::IndexLists ul = indexLists(units, false, -1, "unit");
  const std::vector<double> lb(lib.begin(), lib.end());
  const cacoa::PhiMoments r = cacoa::cfPhiMoments(v, soc, ul, lb, n_samples, min_n_obs_per_samp);
  return Rcpp::List::create(Rcpp::Named("mu") = r.mu, Rcpp::Named("v") = r.v, Rcpp::Named("n_units") = r.n_units);
}

// [[Rcpp::export]]
Rcpp::List cluster_free_shift_stream(SEXP cm, Rcpp::IntegerVector sample_per_cell, Rcpp::List nn_ids, bool nn_one_based,
                                     int min_n_obs_per_samp, std::string dist, bool log_vecs,
                                     const arma::imat& pairs, int n_samples, const arma::mat& X, const arma::vec& cvec,
                                     const arma::ivec& level_code, int min_samp_per_level, const arma::ivec& stratum, const arma::uvec& inset,
                                     const arma::imat& P, bool freedman_lane, bool bias_correct, int n_cores, int robust = 0, double robust_k = 1.345,
                                     Rcpp::NumericVector z_grid = Rcpp::NumericVector::create(), Rcpp::IntegerVector group = Rcpp::IntegerVector::create(), bool keep_perm = false,
                                     bool average = false, Rcpp::Nullable<Rcpp::List> avg_nn = R_NilValue, bool vectorize = true, bool standardize = true,
                                     Rcpp::Nullable<Rcpp::List> prof_opts = R_NilValue, Rcpp::NumericVector lib = Rcpp::NumericVector::create(),
                                     Rcpp::Nullable<Rcpp::List> gsd_opts = R_NilValue, bool avg_count = false) {
  const cacoa::CscView v = cscView(cm);
  if (v.ncol != sample_per_cell.size()) stop("cm must have one column per cell");
  const std::vector<int> soc = sampleCodes(sample_per_cell, n_samples);
  const int m_cells = nn_ids.size();
  std::vector<std::vector<int>> nn(m_cells);
  for (int k = 0; k < m_cells; ++k) {
    IntegerVector ids = nn_ids[k]; nn[k].reserve(ids.size());
    for (int t = 0; t < ids.size(); ++t) { if (IntegerVector::is_na(ids[t])) continue; const int w = nn_one_based ? ids[t] - 1 : ids[t];
      if (w < 0 || w >= v.ncol) stop("nn_ids[[%d]] has an index outside the cells", k + 1); nn[k].push_back(w); }
  }
  std::vector<std::vector<int>> nn_avg; if (average) { if (avg_nn.isNull()) stop("average needs avg_nn"); nn_avg = cacoa_cf::neighbour_lists(Rcpp::List(avg_nn.get()), false, m_cells, true); }
  const cacoa::ShiftOptions o = shiftOptions(freedman_lane, bias_correct, n_cores, robust, robust_k, z_grid, group, keep_perm, average, average ? &nn_avg : nullptr, vectorize, standardize);
  cacoa_prof::ProfOpts po; const bool normalized = prof_opts.isNotNull(); if (normalized) po = parseProfOpts(Rcpp::List(prof_opts.get()));
  cacoa_gsd::GsdOpts go; const bool gsd = gsd_opts.isNotNull(); if (gsd) go = parseGsdOpts(Rcpp::List(gsd_opts.get()));
  const std::vector<double> lb(lib.begin(), lib.end());
  return shiftResult(cacoa::clusterFreeShiftStream(v, soc, nn, min_n_obs_per_samp, dist, log_vecs, pairs, n_samples, X, cvec, level_code, min_samp_per_level,
                                                   stratum, inset, P, o, normalized ? &po : nullptr, lb, gsd ? &go : nullptr, avg_count));
}

// ---- composition with a random intercept ----
// [[Rcpp::export]]
Rcpp::List random_intercept_contrast(const arma::mat& Y, const arma::mat& Fm, const arma::vec& cvec, IntegerVector g, const arma::imat& P,
                                     const arma::vec& grid, int n_cores = 1) {
  std::vector<int> group(g.size());
  for (int i = 0; i < g.size(); ++i) { if (IntegerVector::is_na(g[i]) || g[i] < 1) stop("g must be a factor without missing values"); group[i] = g[i] - 1; }
  arma::umat Pm(P.n_rows, P.n_cols);
  for (arma::uword b = 0; b < P.n_cols; ++b) for (arma::uword i = 0; i < P.n_rows; ++i) { const int v = P(i, b) - 1; if (v < 0 || (arma::uword)v >= P.n_rows) stop("P has an index outside the samples"); Pm(i, b) = (arma::uword)v; }
  const cacoa::RandomInterceptResult r = cacoa::randomInterceptContrast(Y, Fm, cvec, group, Pm, grid, n_cores);
  return List::create(_["est"] = r.est, _["se"] = r.se, _["theta"] = r.theta, _["est.perm"] = r.est_perm, _["t.perm"] = r.t_perm, _["df"] = r.df);
}

// ---- sample distances ----
// [[Rcpp::export]]
NumericMatrix sample_distances_cpp(NumericMatrix M, int dist, bool center, int n_cores) {
  if (dist < 0 || dist > 2) stop("dist: 0 (cor), 1 (l2) or 2 (l1)");
  const arma::mat D = cacoa::sampleDistances(denseView(M), static_cast<cacoa::SampleDist>(dist), center, std::max(1, n_cores));
  return Rcpp::wrap(D);
}

// ---- pseudobulk sums ----
// [[Rcpp::export]]
Rcpp::List pseudobulk_sums(SEXP cm, bool cells_are_rows, IntegerVector sample_of_cell, IntegerVector type_of_cell, int n_samples, int n_types) {
  std::vector<int> soc(sample_of_cell.size()), toc(type_of_cell.size());   // 0-based; NA or 0 -> -1 (R passes 1-based codes)
  for (int i = 0; i < sample_of_cell.size(); ++i) soc[i] = IntegerVector::is_na(sample_of_cell[i]) ? -1 : sample_of_cell[i] - 1;
  for (int i = 0; i < type_of_cell.size(); ++i) toc[i] = IntegerVector::is_na(type_of_cell[i]) ? -1 : type_of_cell[i] - 1;
  const cacoa::PseudobulkSums r = cacoa::pseudobulkSums(cscView(cm), cells_are_rows, soc, toc, n_samples, n_types);
  return List::create(_["sums"] = r.sums, _["det_sample"] = r.det_sample, _["det_type"] = r.det_type, _["lib"] = r.lib, _["ncells"] = r.ncells, _["N"] = r.N, _["n_sample"] = r.n_sample);
}

// [[Rcpp::export]]
Rcpp::List sparse_transpose_subset(SEXP cm, IntegerVector cells, IntegerVector genes) {
  std::vector<int> ci(cells.size()), gi(genes.size());   // 1-based from R; NA gene -> absent
  for (int i = 0; i < cells.size(); ++i) { if (IntegerVector::is_na(cells[i])) stop("cells must be indices"); ci[i] = cells[i] - 1; }
  for (int i = 0; i < genes.size(); ++i) gi[i] = IntegerVector::is_na(genes[i]) ? -1 : genes[i] - 1;
  const cacoa::SparseTransposed t = cacoa::transposeSubset(cscView(cm), ci, gi);
  return List::create(_["p"] = IntegerVector(t.indptr.begin(), t.indptr.end()), _["i"] = IntegerVector(t.indices.begin(), t.indices.end()),
                      _["x"] = NumericVector(t.values.begin(), t.values.end()), _["nrow"] = t.nrow, _["ncol"] = t.ncol, _["lib"] = NumericVector(t.lib.begin(), t.lib.end()));
}

// ---- relabelings from a plan's integer codes, drawn by the core's portable generator (not yet used by the analyses: see D2) ----
namespace {
cacoa::PlanCodes planCodes(IntegerVector in_set, IntegerVector stratum, IntegerVector label, IntegerVector unit, IntegerVector slot, IntegerVector unit_key) {
  cacoa::PlanCodes p; p.in_set.assign(in_set.begin(), in_set.end()); p.stratum.assign(stratum.begin(), stratum.end()); p.label.assign(label.begin(), label.end());
  p.unit.assign(unit.begin(), unit.end()); p.slot.assign(slot.begin(), slot.end()); p.unit_key.assign(unit_key.begin(), unit_key.end()); return p;
}
}
// [[Rcpp::export]]
Rcpp::IntegerMatrix draw_permutations_core(IntegerVector in_set, IntegerVector stratum, IntegerVector label, IntegerVector unit, IntegerVector slot, IntegerVector unit_key, int B, double seed) {
  const arma::umat P = cacoa::drawPermutations(planCodes(in_set, stratum, label, unit, slot, unit_key), B, (uint64_t)seed);
  Rcpp::IntegerMatrix out(P.n_rows, P.n_cols); for (arma::uword b = 0; b < P.n_cols; ++b) for (arma::uword i = 0; i < P.n_rows; ++i) out(i, b) = (int)P(i, b) + 1;   // 1-based, as drawPermutations()
  return out;
}
// [[Rcpp::export]]
Rcpp::IntegerMatrix enumerate_permutations_core(IntegerVector in_set, IntegerVector stratum, IntegerVector label, IntegerVector unit, IntegerVector slot, IntegerVector unit_key) {
  const arma::umat P = cacoa::enumeratePermutations(planCodes(in_set, stratum, label, unit, slot, unit_key));
  Rcpp::IntegerMatrix out(P.n_rows, P.n_cols); for (arma::uword b = 0; b < P.n_cols; ++b) for (arma::uword i = 0; i < P.n_rows; ++i) out(i, b) = (int)P(i, b) + 1;
  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector local_quadratic_fit(Rcpp::NumericVector x, Rcpp::NumericVector y, Rcpp::NumericVector w, double span, Rcpp::NumericVector xout) {
  const std::vector<double> r = cacoa::localQuadraticFit(std::vector<double>(x.begin(), x.end()), std::vector<double>(y.begin(), y.end()),
                                                         std::vector<double>(w.begin(), w.end()), span, std::vector<double>(xout.begin(), xout.end()));
  return Rcpp::NumericVector(r.begin(), r.end());
}

// [[Rcpp::export]]
Rcpp::IntegerVector random_order_core(int n, double seed) { const std::vector<int> v = cacoa::randomOrder(n, (uint64_t)seed); Rcpp::IntegerVector out(v.size()); for (size_t i = 0; i < v.size(); ++i) out[i] = v[i] + 1; return out; }

// [[Rcpp::export]]
Rcpp::IntegerVector random_signs_core(int n, double seed) { const std::vector<int> v = cacoa::randomSigns(n, (uint64_t)seed); return Rcpp::IntegerVector(v.begin(), v.end()); }
