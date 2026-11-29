// The Python side of the cacoa core (nanobind): numpy arrays are read as Armadillo views without copying (Fortran order,
// float64), scipy CSC matrices through their data/indices/indptr arrays, results come back as numpy arrays.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "cacoa/arma.hpp"
#include "cacoa/lm_fit.hpp"
#include "cacoa/local_fit.hpp"
#include "cacoa/lowess.hpp"
#include "cacoa/pseudobulk.hpp"
#include "cacoa/sample_distances.hpp"
#include "cacoa/random_intercept.hpp"
#include "cacoa/types.hpp"
#include "cacoa/perm_stats.hpp"
#include "cacoa/permutations.hpp"
#include "cacoa/pooled_stats.hpp"
#include "cacoa/neighbourhoods.hpp"
#include "cacoa/smooth.hpp"
#include "cacoa/shift_kernel.hpp"
#include "qnorm.h"
#include <nanobind/stl/map.h>

namespace nb = nanobind;
using namespace nb::literals;

namespace {
using FMat = nb::ndarray<const double, nb::ndim<2>, nb::f_contig, nb::device::cpu>;
using Vec = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using IVec = nb::ndarray<const int, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using IMat = nb::ndarray<const int, nb::ndim<2>, nb::f_contig, nb::device::cpu>;

// Armadillo views over numpy memory (no copy; the arrays stay alive for the call)
arma::mat matView(const FMat& a) { return arma::mat(const_cast<double*>(a.data()), a.shape(0), a.shape(1), false, true); }
arma::vec vecView(const Vec& a) { return arma::vec(const_cast<double*>(a.data()), a.shape(0), false, true); }
std::vector<int> ivec(const IVec& a) { return std::vector<int>(a.data(), a.data() + a.shape(0)); }

// numpy arrays owning a copy of an Armadillo object (Fortran order for matrices)
nb::ndarray<nb::numpy, double> toNumpy(const arma::vec& v) {
  double* p = new double[v.n_elem]; std::copy(v.begin(), v.end(), p);
  nb::capsule owner(p, [](void* q) noexcept { delete[] (double*)q; });
  return nb::ndarray<nb::numpy, double>(p, {v.n_elem}, owner);
}
nb::ndarray<nb::numpy, double> toNumpy(const arma::mat& m) {
  double* p = new double[m.n_elem]; std::copy(m.begin(), m.end(), p);
  nb::capsule owner(p, [](void* q) noexcept { delete[] (double*)q; });
  return nb::ndarray<nb::numpy, double>(p, {m.n_rows, m.n_cols}, owner, {1, (int64_t)m.n_rows});   // Fortran order
}
nb::ndarray<nb::numpy, int> toNumpy(const arma::ivec& v) {
  int* p = new int[v.n_elem]; std::copy(v.begin(), v.end(), p);
  nb::capsule owner(p, [](void* q) noexcept { delete[] (int*)q; });
  return nb::ndarray<nb::numpy, int>(p, {v.n_elem}, owner);
}

arma::imat imatView(const IMat& a) { return arma::imat(const_cast<int*>(a.data()), a.shape(0), a.shape(1), false, true); }
arma::ivec ivecView(const IVec& a) { return arma::ivec(const_cast<int*>(a.data()), a.shape(0), false, true); }
arma::uvec uvecOf(const IVec& a) { arma::uvec u(a.shape(0)); for (size_t i = 0; i < a.shape(0); ++i) { if (a(i) < 0) throw std::invalid_argument("negative index"); u[i] = (arma::uword)a(i); } return u; }
nb::ndarray<nb::numpy, int> toNumpy(const arma::imat& m) {
  int* p = new int[m.n_elem]; std::copy(m.begin(), m.end(), p);
  nb::capsule owner(p, [](void* q) noexcept { delete[] (int*)q; });
  return nb::ndarray<nb::numpy, int>(p, {m.n_rows, m.n_cols}, owner, {1, (int64_t)m.n_rows});
}
nb::ndarray<nb::numpy, int> toNumpy(const std::vector<int>& v) {
  int* p = new int[v.size()]; std::copy(v.begin(), v.end(), p);
  nb::capsule owner(p, [](void* q) noexcept { delete[] (int*)q; });
  return nb::ndarray<nb::numpy, int>(p, {v.size()}, owner);
}
nb::ndarray<nb::numpy, double> toNumpy(const std::vector<double>& v) {
  double* p = new double[v.size()]; std::copy(v.begin(), v.end(), p);
  nb::capsule owner(p, [](void* q) noexcept { delete[] (double*)q; });
  return nb::ndarray<nb::numpy, double>(p, {v.size()}, owner);
}
std::vector<std::vector<int>> intLists(nb::list lists) {
  std::vector<std::vector<int>> out; out.reserve(nb::len(lists));
  for (nb::handle h : lists) { IVec a = nb::cast<IVec>(h); out.emplace_back(a.data(), a.data() + a.shape(0)); }
  return out;
}
cacoa::IndexLists indexLists(nb::list lists) { cacoa::IndexLists out; for (auto& v : intLists(lists)) out.push_back(v); return out; }
nb::dict pooledDict(const cacoa::PooledResult& a) {
  nb::dict d; d["stat"] = toNumpy(a.stat); d["p"] = toNumpy(a.pval); d["z"] = toNumpy(a.z); d["n_perm"] = toNumpy(a.nperm); d["max"] = toNumpy(a.mx); d["min"] = toNumpy(a.mn);
  d["hist"] = toNumpy(a.hist); d["grid"] = toNumpy(a.grid); d["group_sum"] = toNumpy(a.gsum); d["group_count"] = toNumpy(a.gcount); d["group_obs"] = toNumpy(a.gobs); d["group_n"] = toNumpy(a.gn);
  if (a.perm.n_elem) d["perm"] = toNumpy(a.perm);
  d["averaged"] = a.average; return d;
}
template <class T> T getOr(const nb::dict& d, const char* key, T def) { return d.contains(key) ? nb::cast<T>(d[key]) : def; }
cacoa::ShiftOptions shiftOptions(const nb::dict& o, const std::vector<std::vector<int>>* avg_nn) {
  cacoa::ShiftOptions s; s.freedman_lane = getOr(o, "freedman_lane", true); s.bias_correct = getOr(o, "bias_correct", true); s.n_cores = getOr(o, "n_cores", 1);
  s.robust = getOr(o, "robust", 0); s.robust_k = getOr(o, "robust_k", 1.345); s.keep_perm = getOr(o, "keep_perm", false); s.average = getOr(o, "average", false);
  s.vectorize = getOr(o, "vectorize", true); s.standardize = getOr(o, "standardize", true); s.avg_nn = avg_nn;
  if (o.contains("z_grid")) { Vec g = nb::cast<Vec>(o["z_grid"]); s.z_grid = arma::vec(g.data(), g.shape(0)); }
  if (o.contains("group")) { IVec g = nb::cast<IVec>(o["group"]); s.group = arma::ivec(g.data(), g.shape(0)); }
  return s;
}
cacoa_prof::ProfOpts profOpts(const nb::dict& o) {
  cacoa_prof::ProfOpts p; p.scale = getOr(o, "scale", 1e3); p.dist = getOr(o, "dist", 1); p.noise = getOr(o, "noise", false); p.tau = getOr(o, "tau", false); p.correct = getOr(o, "correct", false);
  p.disatt_floor = getOr(o, "disatt_floor", p.disatt_floor); p.unit_detection = getOr(o, "unit_detection", p.unit_detection);
  if (p.noise) {
    auto vec = [&](const char* k) { Vec v = nb::cast<Vec>(o[k]); return std::vector<double>(v.data(), v.data() + v.shape(0)); };
    p.mu_grid = vec("mu_grid"); p.phi = vec("phi"); p.tau2 = vec("tau2"); p.lam_grid = vec("lam_grid"); p.s_grid = vec("s_grid");
    FMat V1 = nb::cast<FMat>(o["V1"]); p.V1 = arma::mat(V1.data(), V1.shape(0), V1.shape(1));
  }
  return p;
}
cacoa_gsd::GsdOpts gsdOpts(const nb::dict& o) {
  cacoa_gsd::GsdOpts g; g.mode = getOr(o, "mode", g.mode); g.gamma = getOr(o, "gamma", g.gamma); g.d0 = getOr(o, "d0", g.d0); g.winsor_k = getOr(o, "winsor_k", g.winsor_k);
  g.force_lm = getOr(o, "force_lm", g.force_lm); g.fl_norm = getOr(o, "fl_norm", g.fl_norm); g.sym = getOr(o, "symmetric", g.sym); g.keep_genes = getOr(o, "keep_genes", g.keep_genes); return g;
}

cacoa::CscView cscView(const Vec& data, const IVec& indices, const IVec& indptr, int nrow, int ncol) {
  if ((int)indptr.shape(0) != ncol + 1) throw std::invalid_argument("indptr must have ncol + 1 entries");
  cacoa::CscView v; v.nrow = nrow; v.ncol = ncol; v.indptr = indptr.data(); v.indices = indices.data(); v.values = data.data(); return v;
}
} // namespace

NB_MODULE(_core, m) {
  m.doc() = "cacoa core";

  m.def("qnorm", [](const Vec& p) {
    arma::vec out(p.shape(0)); for (size_t i = 0; i < p.shape(0); ++i) out[i] = cacoa::qnorm(p(i)); return toNumpy(out);
  }, "p"_a, "Quantiles of the standard normal distribution (AS 241, as R's qnorm).");

  m.def("sample_distances", [](const FMat& M, int dist, bool center, int n_cores) {
    if (dist < 0 || dist > 2) throw std::invalid_argument("dist: 0 (cor), 1 (l2) or 2 (l1)");
    cacoa::DenseView v{(int)M.shape(0), (int)M.shape(1), M.data()};
    return toNumpy(cacoa::sampleDistances(v, static_cast<cacoa::SampleDist>(dist), center, std::max(1, n_cores)));
  }, "Sample x sample distances of a samples x genes profile matrix (Fortran order): dist 0 cor, 1 l2, 2 l1.");
  m.def("pseudobulk_sums", [](const Vec& data, const IVec& indices, const IVec& indptr, int nrow, int ncol, bool cells_are_rows,
                              const IVec& sample_of_cell, const IVec& type_of_cell, int n_samples, int n_types) {
    const cacoa::CscView cm = cscView(data, indices, indptr, nrow, ncol);
    cacoa::PseudobulkSums r;
    { nb::gil_scoped_release release; r = cacoa::pseudobulkSums(cm, cells_are_rows, ivec(sample_of_cell), ivec(type_of_cell), n_samples, n_types); }
    nb::dict out;
    out["sums"] = toNumpy(r.sums); out["det_sample"] = toNumpy(r.det_sample); out["det_type"] = toNumpy(r.det_type); out["lib"] = toNumpy(r.lib);
    out["ncells"] = toNumpy(r.ncells); out["N"] = toNumpy(r.N); out["n_sample"] = toNumpy(r.n_sample);
    return out;
  }, "data"_a, "indices"_a, "indptr"_a, "nrow"_a, "ncol"_a, "cells_are_rows"_a, "sample_of_cell"_a, "type_of_cell"_a, "n_samples"_a, "n_types"_a,
  "Pseudobulk sums over a CSC count matrix: per (type, sample, gene) counts, detection counts, library sizes, cell counts (0-based codes; -1 skips).");

  m.def("fit_and_randomize", [](const FMat& X, const FMat& Y, const Vec& contrast, nb::object Z, nb::object perm_matrix, int n_randomizations, const std::string& alternative,
                                bool return_residuals, bool return_sampled_stats, const std::string& robust, const std::string& na_mode, const std::string& statistic, int n_cores, bool closed_form,
                                bool pooled, nb::object z_grid, bool use_abs, nb::object group, bool average, nb::object nn_graph, bool pooled_standardize, nb::object prior_var, double prior_df,
                                nb::object perm_units, nb::object perm_slots, nb::object perm_groups, double huber_k, int huber_maxit, double huber_tol, double na_weight, const std::string& na_center,
                                double illcond_rcond, double pinv_tol) {
    cacoa::FitOptions o;
    o.n_randomizations = n_randomizations; o.alternative = alternative; o.return_residuals = return_residuals; o.return_sampled_stats = return_sampled_stats;
    o.robust = robust; o.na_mode = na_mode; o.statistic = statistic; o.n_cores = n_cores; o.closed_form = closed_form;
    o.pooled = pooled; o.use_abs = use_abs; o.average = average; o.pooled_standardize = pooled_standardize; o.prior_df = prior_df;
    o.huber_k = huber_k; o.huber_maxit = huber_maxit; o.huber_tol = huber_tol; o.na_weight = na_weight; o.na_center = na_center; o.illcond_rcond = illcond_rcond; o.pinv_tol = pinv_tol;
    if (!z_grid.is_none()) { Vec g = nb::cast<Vec>(z_grid); o.z_grid = arma::vec(g.data(), g.shape(0)); }
    if (!group.is_none()) { IVec g = nb::cast<IVec>(group); o.group = arma::ivec(g.data(), g.shape(0)); }
    if (!prior_var.is_none()) { Vec g = nb::cast<Vec>(prior_var); o.prior_var = arma::vec(g.data(), g.shape(0)); }
    if (!perm_units.is_none()) o.perm_units = ivec(nb::cast<IVec>(perm_units));
    if (!perm_slots.is_none()) o.perm_slots = ivec(nb::cast<IVec>(perm_slots));
    std::vector<std::vector<int>> nn; if (!nn_graph.is_none()) nn = intLists(nb::cast<nb::list>(nn_graph));
    std::vector<arma::uvec> groups; if (!perm_groups.is_none()) for (auto& v : intLists(nb::cast<nb::list>(perm_groups))) { arma::uvec u(v.size()); for (size_t k = 0; k < v.size(); ++k) u[k] = (arma::uword)v[k]; groups.push_back(u); }
    const arma::mat Xm = matView(X), Ym = matView(Y); const arma::vec c = vecView(contrast);
    arma::mat Zm; bool has_Z = false;
    if (!Z.is_none()) { FMat z = nb::cast<FMat>(Z); Zm = matView(z); has_Z = Zm.n_cols > 0; }
    arma::umat P; bool has_P = false;
    if (!perm_matrix.is_none()) {
      IMat pm = nb::cast<IMat>(perm_matrix); P.set_size(pm.shape(0), pm.shape(1)); has_P = true;
      for (size_t b = 0; b < pm.shape(1); ++b) for (size_t i = 0; i < pm.shape(0); ++i) { const int v = pm(i, b); if (v < 0 || (size_t)v >= pm.shape(0)) throw std::invalid_argument("perm_matrix has an index outside the rows"); P(i, b) = (arma::uword)v; }
    }
    cacoa::FitResult r;
    { nb::gil_scoped_release release; r = cacoa::fitAndRandomize(Xm, Ym, c, has_Z ? &Zm : nullptr, groups.empty() ? nullptr : &groups, has_P ? &P : nullptr, nn.empty() ? nullptr : &nn, o); }
    nb::dict out;
    out["coef"] = toNumpy(r.coef); out["effect"] = toNumpy(r.effect); out["se"] = toNumpy(r.se); out["df"] = toNumpy(r.df); out["stat"] = toNumpy(r.stat);
    out["p_value"] = toNumpy(r.p_value); out["effect_perm_mean"] = toNumpy(r.effect_perm_mean); out["closed_form"] = r.closed_form;
    if (r.has_residuals) out["residuals"] = toNumpy(r.residuals);
    if (r.has_sampled_stats) out["sampled_stats"] = toNumpy(r.sampled_stats);
    if (r.has_sampled_effects) out["sampled_effects"] = toNumpy(r.sampled_effects);
    if (r.has_pooled) out["pooled"] = pooledDict(r.pooled);
    return out;
  }, "X"_a, "Y"_a, "contrast"_a, "Z"_a = nb::none(), "perm_matrix"_a = nb::none(), "n_randomizations"_a = 0, "alternative"_a = "two-sided",
  "return_residuals"_a = true, "return_sampled_stats"_a = false, "robust"_a = "none", "na_mode"_a = "drop", "statistic"_a = "t", "n_cores"_a = 1, "closed_form"_a = true,
  "pooled"_a = false, "z_grid"_a = nb::none(), "use_abs"_a = true, "group"_a = nb::none(), "average"_a = false, "nn_graph"_a = nb::none(), "pooled_standardize"_a = false,
  "prior_var"_a = nb::none(), "prior_df"_a = 0.0, "perm_units"_a = nb::none(), "perm_slots"_a = nb::none(), "perm_groups"_a = nb::none(), "huber_k"_a = 1.345, "huber_maxit"_a = 8,
  "huber_tol"_a = 1e-6, "na_weight"_a = 1e-4, "na_center"_a = "mean", "illcond_rcond"_a = 1e-12, "pinv_tol"_a = 0.0,
  "Per-column linear-model fit of Y on X with a contrast, tested against the relabelings in perm_matrix (0-based row permutations as columns); with pooled, the accumulator's histograms, standardized statistics, group sums and neighbour averaging.");

  m.def("random_intercept_contrast", [](const FMat& Y, const FMat& F, const Vec& cvec, const IVec& group, const IMat& P, const Vec& grid, int n_cores) {
    const arma::mat Ym = matView(Y), Fm = matView(F); const arma::vec c = vecView(cvec), g = vecView(grid);
    arma::umat Pm(P.shape(0), P.shape(1));
    for (size_t b = 0; b < P.shape(1); ++b) for (size_t i = 0; i < P.shape(0); ++i) { const int v = P(i, b); if (v < 0 || (size_t)v >= P.shape(0)) throw std::invalid_argument("P has an index outside the rows"); Pm(i, b) = (arma::uword)v; }
    cacoa::RandomInterceptResult r;
    { nb::gil_scoped_release release; r = cacoa::randomInterceptContrast(Ym, Fm, c, ivec(group), Pm, g, n_cores); }
    nb::dict out;
    out["est"] = toNumpy(r.est); out["se"] = toNumpy(r.se); out["theta"] = toNumpy(r.theta); out["est_perm"] = toNumpy(r.est_perm); out["t_perm"] = toNumpy(r.t_perm); out["df"] = r.df;
    return out;
  }, "Y"_a, "F"_a, "cvec"_a, "group"_a, "P"_a, "grid"_a, "n_cores"_a = 1,
  "Contrast test with a random intercept per group by relabeling (0-based group codes and permutations).");

  // ---- permutation statistics of the pairwise-effects engine (P: 1-based sample permutations, as in R) ----
  m.def("permuted_contrast_F", [](const FMat& G, const Vec& a, const FMat& H, double cXc, int q, const IMat& P) {
    arma::vec r; { nb::gil_scoped_release rel; r = cacoa::permuted_contrast_F(matView(G), vecView(a), matView(H), cXc, q, imatView(P)); } return toNumpy(r); },
    "G"_a, "a"_a, "H"_a, "cXc"_a, "q"_a, "P"_a);
  m.def("permuted_contrast_stats", [](const FMat& G, const FMat& X, const FMat& Z, const FMat& A, const FMat& H, const Vec& a, const Vec& cvec, double cXc, int q,
                                      const Vec& znum, const Vec& zden, const IMat& P, const IVec& z_fixed, bool bias_correct, bool need_var) {
    arma::mat r; { nb::gil_scoped_release rel; r = cacoa::permuted_contrast_stats(matView(G), matView(X), matView(Z), matView(A), matView(H), vecView(a), vecView(cvec), cXc, q, vecView(znum), vecView(zden), imatView(P), uvecOf(z_fixed), bias_correct, need_var); }
    return toNumpy(r); }, "G"_a, "X"_a, "Z"_a, "A"_a, "H"_a, "a"_a, "cvec"_a, "cXc"_a, "q"_a, "znum"_a, "zden"_a, "P"_a, "z_fixed"_a, "bias_correct"_a = true, "need_var"_a = true);
  m.def("permuted_contrast_stats_fl", [](const FMat& K1, const FMat& K2, const FMat& K3, const FMat& K4, const FMat& X, const FMat& Z, const FMat& A, const FMat& H, const Vec& a,
                                         const Vec& cvec, double cXc, int q, const Vec& znum, const Vec& zden, const IMat& P, bool bias_correct, bool need_var) {
    arma::mat r; { nb::gil_scoped_release rel; r = cacoa::permuted_contrast_stats_fl(matView(K1), matView(K2), matView(K3), matView(K4), matView(X), matView(Z), matView(A), matView(H), vecView(a), vecView(cvec), cXc, q, vecView(znum), vecView(zden), imatView(P), bias_correct, need_var); }
    return toNumpy(r); }, "K1"_a, "K2"_a, "K3"_a, "K4"_a, "X"_a, "Z"_a, "A"_a, "H"_a, "a"_a, "cvec"_a, "cXc"_a, "q"_a, "znum"_a, "zden"_a, "P"_a, "bias_correct"_a = true, "need_var"_a = true);
  m.def("permuted_term_stats", [](const FMat& G, const FMat& Hf, const FMat& Hr, const FMat& Zf, const FMat& Zr, double df, double nu, int qZf, int qZr, const IMat& P, bool need_disp) {
    arma::mat r; { nb::gil_scoped_release rel; r = cacoa::permuted_term_stats(matView(G), matView(Hf), matView(Hr), matView(Zf), matView(Zr), df, nu, qZf, qZr, imatView(P), need_disp); } return toNumpy(r); },
    "G"_a, "Hf"_a, "Hr"_a, "Zf"_a, "Zr"_a, "df"_a, "nu"_a, "qZf"_a, "qZr"_a, "P"_a, "need_disp"_a = true);
  m.def("permuted_term_stats_fl", [](const FMat& K1, const FMat& K2, const FMat& K3, const FMat& K4, const FMat& Hf, const FMat& Hr, const FMat& Zf, const FMat& Zr,
                                     double df, double nu, int qZf, int qZr, const IMat& P, bool need_disp) {
    arma::mat r; { nb::gil_scoped_release rel; r = cacoa::permuted_term_stats_fl(matView(K1), matView(K2), matView(K3), matView(K4), matView(Hf), matView(Hr), matView(Zf), matView(Zr), df, nu, qZf, qZr, imatView(P), need_disp); }
    return toNumpy(r); }, "K1"_a, "K2"_a, "K3"_a, "K4"_a, "Hf"_a, "Hr"_a, "Zf"_a, "Zr"_a, "df"_a, "nu"_a, "qZf"_a, "qZr"_a, "P"_a, "need_disp"_a = true,
    "Location F and dispersion F of a term test under Freedman-Lane relabelings (P: 1-based permutations as columns).");
  m.def("permuted_contrast_stats_w", [](const FMat& G, const FMat& X, const FMat& Z, const Vec& w, const Vec& cvec, const Vec& znum, const Vec& zden, const IMat& P, bool freedman_lane,
                                        const Vec& w_fl, const IVec& z_fixed, bool bias_correct, bool need_var, int robust, double k, int maxit) {
    arma::mat r; { nb::gil_scoped_release rel; r = cacoa::permuted_contrast_stats_w(matView(G), matView(X), matView(Z), vecView(w), vecView(cvec), vecView(znum), vecView(zden), imatView(P), freedman_lane, vecView(w_fl), uvecOf(z_fixed), bias_correct, need_var, robust, k, maxit); }
    return toNumpy(r); }, "G"_a, "X"_a, "Z"_a, "w"_a, "cvec"_a, "znum"_a, "zden"_a, "P"_a, "freedman_lane"_a, "w_fl"_a, "z_fixed"_a, "bias_correct"_a = true, "need_var"_a = true, "robust"_a = 0, "k"_a = 1.345, "maxit"_a = 5);
  m.def("weighted_contrast_fit", [](const FMat& G, const FMat& X, const FMat& Z, const Vec& base, const Vec& cvec, const Vec& znum, const Vec& zden, bool bias_correct, int robust, double k, int maxit) {
    cacoa::WeightedContrastFit f; { nb::gil_scoped_release rel; f = cacoa::weighted_contrast_fit(matView(G), matView(X), matView(Z), vecView(base), vecView(cvec), vecView(znum), vecView(zden), bias_correct, robust, k, maxit); }
    nb::dict d; d["stats"] = toNumpy(arma::vec(f.stats.t())); d["w"] = toNumpy(f.w); d["score"] = toNumpy(f.score); return d; },
    "G"_a, "X"_a, "Z"_a, "base"_a, "cvec"_a, "znum"_a, "zden"_a, "bias_correct"_a = true, "robust"_a = 0, "k"_a = 1.345, "maxit"_a = 5);

  // ---- pooled permutation summaries (matrices (B + 1) x N or B x N, Fortran order) ----
  m.def("scan_call_counts", [](const FMat& S, double alpha, int n_cores) { std::vector<int> r; { nb::gil_scoped_release rel; r = cacoa::scanCallCounts(S.data(), S.shape(0), S.shape(1), alpha, n_cores); } return toNumpy(r); }, "S"_a, "alpha"_a, "n_cores"_a = 1);
  m.def("scan_call_counts_raw", [](const Vec& s_obs, const FMat& sp, int tail, double alpha, int n_cores) { std::vector<int> r; { nb::gil_scoped_release rel; r = cacoa::scanCallCountsRaw(s_obs.data(), sp.data(), sp.shape(0), sp.shape(1), tail, alpha, n_cores); } return toNumpy(r); }, "s_obs"_a, "sp"_a, "tail"_a, "alpha"_a, "n_cores"_a = 1);
  m.def("scan_call_counts_std", [](const Vec& s_obs, const FMat& sp, double alpha, int n_cores) { std::vector<int> r; { nb::gil_scoped_release rel; r = cacoa::scanCallCountsStd(s_obs.data(), sp.data(), sp.shape(0), sp.shape(1), alpha, n_cores); } return toNumpy(r); }, "s_obs"_a, "sp"_a, "alpha"_a, "n_cores"_a = 1);
  m.def("pooled_scan_step", [](const Vec& s_obs, const FMat& sp, int tail, int n_cores) {
    const int B = sp.shape(0), N = sp.shape(1); arma::mat pp(B, N); arma::vec p(N), ge(N);
    { nb::gil_scoped_release rel; cacoa::pooledScanStep(s_obs.data(), sp.data(), B, N, tail, n_cores, pp.memptr(), p.memptr(), ge.memptr()); }
    nb::dict d; d["p"] = toNumpy(p); d["pp"] = toNumpy(pp); d["ge"] = toNumpy(ge); return d; }, "s_obs"_a, "sp"_a, "tail"_a, "n_cores"_a = 1);
  m.def("pooled_min_counts", [](const Vec& m_obs, const Vec& m_perm, int n_cores) {
    arma::vec cnt(m_obs.shape(0)), R(m_obs.shape(0)); double Nn;
    { nb::gil_scoped_release rel; Nn = cacoa::pooledMinCounts(m_obs.data(), m_obs.shape(0), m_perm.data(), (long)m_perm.shape(0), n_cores, cnt.memptr(), R.memptr()); }
    nb::dict d; d["cnt"] = toNumpy(cnt); d["R"] = toNumpy(R); d["Nn"] = Nn; return d; }, "m_obs"_a, "m_perm"_a, "n_cores"_a = 1);

  // ---- neighbourhoods, smoothing, transposed subsets (sparse matrices as CSC arrays) ----
  m.def("knn_neighbourhoods", [](const Vec& data, const IVec& indices, const IVec& indptr, int n, int k, int n_cores) {
    cacoa::IndexLists u; { nb::gil_scoped_release rel; u = cacoa::knnNeighbourhoods(cscView(data, indices, indptr, n, n), k, n_cores); }
    nb::list out; for (int i = 0; i < u.size(); ++i) out.append(toNumpy(std::vector<int>(u.begin(i), u.end(i)))); return out; },
    "data"_a, "indices"_a, "indptr"_a, "n"_a, "k"_a, "n_cores"_a = 1);
  m.def("neighbourhood_counts", [](nb::list units, const IVec& sample_of_cell, int n_samples) {
    const cacoa::IndexLists u = indexLists(units); arma::mat cnt(u.size(), n_samples);
    cacoa::neighbourhoodCounts(u, sample_of_cell.data(), sample_of_cell.shape(0), n_samples, cnt.memptr()); return toNumpy(cnt); }, "units"_a, "sample_of_cell"_a, "n_samples"_a);
  m.def("chebyshev_smooth", [](const Vec& data, const IVec& indices, const IVec& indptr, int n, const FMat& X, double l_max, const Vec& coeffs, int n_steps, int n_cores) {
    arma::mat out(X.shape(0), X.shape(1));
    { nb::gil_scoped_release rel; cacoa::chebyshevSmooth(cscView(data, indices, indptr, n, n), cacoa::DenseView{(int)X.shape(0), (int)X.shape(1), X.data()}, l_max, coeffs.data(), coeffs.shape(0), n_steps, n_cores, out.memptr()); }
    return toNumpy(out); }, "data"_a, "indices"_a, "indptr"_a, "n"_a, "X"_a, "l_max"_a, "coeffs"_a, "n_steps"_a, "n_cores"_a = 1);
  m.def("transpose_subset", [](const Vec& data, const IVec& indices, const IVec& indptr, int nrow, int ncol, const IVec& cells, const IVec& genes) {
    cacoa::SparseTransposed t; { nb::gil_scoped_release rel; t = cacoa::transposeSubset(cscView(data, indices, indptr, nrow, ncol), std::vector<int>(cells.data(), cells.data() + cells.shape(0)), std::vector<int>(genes.data(), genes.data() + genes.shape(0))); }
    nb::dict d; d["indptr"] = toNumpy(t.indptr); d["indices"] = toNumpy(t.indices); d["data"] = toNumpy(t.values); d["lib"] = toNumpy(t.lib); d["shape"] = nb::make_tuple(t.nrow, t.ncol); return d; },
    "data"_a, "indices"_a, "indptr"_a, "nrow"_a, "ncol"_a, "cells"_a, "genes"_a);

  // ---- the cluster-free shift kernel ----
  m.def("cluster_free_shift_batch", [](const FMat& Y, const IMat& pairs, int n_samples, const FMat& X, const Vec& cvec, const IVec& level_code, int min_samp_per_level,
                                       const IVec& stratum, const IVec& inset, const IMat& P, nb::dict options, nb::object avg_nn) {
    std::vector<std::vector<int>> nn; if (!avg_nn.is_none()) nn = intLists(nb::cast<nb::list>(avg_nn));
    const cacoa::ShiftOptions o = shiftOptions(options, avg_nn.is_none() ? nullptr : &nn);
    cacoa::ShiftResult r; { nb::gil_scoped_release rel; r = cacoa::clusterFreeShiftBatch(matView(Y), imatView(pairs), n_samples, matView(X), vecView(cvec), ivecView(level_code), min_samp_per_level, ivecView(stratum), uvecOf(inset), imatView(P), o); }
    nb::dict d = pooledDict(r.pooled); d["shift"] = toNumpy(r.shift); d["n"] = toNumpy(r.n); return d; },
    "Y"_a, "pairs"_a, "n_samples"_a, "X"_a, "cvec"_a, "level_code"_a, "min_samp_per_level"_a, "stratum"_a, "inset"_a, "P"_a, "options"_a = nb::dict(), "avg_nn"_a = nb::none());
  m.def("cluster_free_shift_stream", [](const Vec& data, const IVec& indices, const IVec& indptr, int n_genes, int n_cells, const IVec& sample_of_cell, nb::list nn, int min_n_obs_per_samp,
                                        const std::string& dist, bool log_vecs, const IMat& pairs, int n_samples, const FMat& X, const Vec& cvec, const IVec& level_code, int min_samp_per_level,
                                        const IVec& stratum, const IVec& inset, const IMat& P, nb::dict options, nb::object avg_nn, nb::object prof_opts, const Vec& lib, nb::object gsd_opts, bool avg_count) {
    std::vector<std::vector<int>> nn_avg; if (!avg_nn.is_none()) nn_avg = intLists(nb::cast<nb::list>(avg_nn));
    const cacoa::ShiftOptions o = shiftOptions(options, avg_nn.is_none() ? nullptr : &nn_avg);
    cacoa_prof::ProfOpts po; const bool normalized = !prof_opts.is_none(); if (normalized) po = profOpts(nb::cast<nb::dict>(prof_opts));
    cacoa_gsd::GsdOpts go; const bool gsd = !gsd_opts.is_none(); if (gsd) go = gsdOpts(nb::cast<nb::dict>(gsd_opts));
    const std::vector<std::vector<int>> lists = intLists(nn); const std::vector<int> soc(sample_of_cell.data(), sample_of_cell.data() + sample_of_cell.shape(0));
    const std::vector<double> lb(lib.data(), lib.data() + lib.shape(0));
    cacoa::ShiftResult r;
    { nb::gil_scoped_release rel; r = cacoa::clusterFreeShiftStream(cscView(data, indices, indptr, n_genes, n_cells), soc, lists, min_n_obs_per_samp, dist, log_vecs, imatView(pairs), n_samples, matView(X), vecView(cvec), ivecView(level_code), min_samp_per_level, ivecView(stratum), uvecOf(inset), imatView(P), o, normalized ? &po : nullptr, lb, gsd ? &go : nullptr, avg_count); }
    nb::dict d = pooledDict(r.pooled); d["shift"] = toNumpy(r.shift); d["n"] = toNumpy(r.n);
    if (!r.genes.empty()) {   // the per-unit gene vectors as a triplet table (0-based unit and gene indices)
      size_t nnz = 0; for (const arma::vec& v : r.gene_beta) nnz += v.n_elem;
      std::vector<int> unit(nnz), gene(nnz); std::vector<double> beta(nnz), se(nnz); size_t t = 0;
      for (size_t k = 0; k < r.genes.size(); ++k) for (arma::uword g = 0; g < r.gene_beta[k].n_elem; ++g) { unit[t] = (int)k; gene[t] = (int)r.genes[k][g]; beta[t] = r.gene_beta[k][g]; se[t] = r.gene_se[k][g]; ++t; }
      d["gene_unit"] = toNumpy(unit); d["gene_index"] = toNumpy(gene); d["gene_beta"] = toNumpy(beta); d["gene_se"] = toNumpy(se);
    }
    return d; },
    "data"_a, "indices"_a, "indptr"_a, "n_genes"_a, "n_cells"_a, "sample_of_cell"_a, "nn"_a, "min_n_obs_per_samp"_a, "dist"_a, "log_vecs"_a, "pairs"_a, "n_samples"_a, "X"_a, "cvec"_a,
    "level_code"_a, "min_samp_per_level"_a, "stratum"_a, "inset"_a, "P"_a, "options"_a = nb::dict(), "avg_nn"_a = nb::none(), "prof_opts"_a = nb::none(), "lib"_a = Vec(), "gsd_opts"_a = nb::none(), "avg_count"_a = false);

  m.def("lowess", [](const Vec& x, const Vec& y, double f, int iter, double delta) {
    std::vector<double> r; { nb::gil_scoped_release rel; r = cacoa::lowess(std::vector<double>(x.data(), x.data() + x.shape(0)), std::vector<double>(y.data(), y.data() + y.shape(0)), f, iter, delta); }
    return toNumpy(r); }, "x"_a, "y"_a, "f"_a = 2.0 / 3.0, "iter"_a = 3, "delta"_a = -1.0, "Cleveland's lowess as R's stats::lowess(), fitted values in the order of x (delta < 0: 0.01 * range).");
  // ---- noise curves: the exact local quadratic smoother, the profile moments and the unit profiles (R: fitShiftNoiseCurves()) ----
  m.def("local_quadratic_fit", [](const Vec& x, const Vec& y, const Vec& w, double span, const Vec& xout) {
    std::vector<double> r; { nb::gil_scoped_release rel; r = cacoa::localQuadraticFit(std::vector<double>(x.data(), x.data() + x.shape(0)), std::vector<double>(y.data(), y.data() + y.shape(0)),
                                                                                        std::vector<double>(w.data(), w.data() + w.shape(0)), span, std::vector<double>(xout.data(), xout.data() + xout.shape(0))); }
    return toNumpy(r); }, "x"_a, "y"_a, "w"_a, "span"_a = 0.5, "xout"_a,
    "Local quadratic regression with tricube weights (R: loess(degree = 2, surface = 'direct')), evaluated at xout.");
  m.def("cf_phi_moments", [](const Vec& data, const IVec& indices, const IVec& indptr, int n_genes, int n_cells, const IVec& sample_of_cell, nb::list units, const Vec& lib, int n_samples, int min_n_obs_per_samp) {
    const std::vector<int> soc(sample_of_cell.data(), sample_of_cell.data() + sample_of_cell.shape(0)); const std::vector<double> lb(lib.data(), lib.data() + lib.shape(0));
    const cacoa::IndexLists ul = indexLists(units);
    cacoa::PhiMoments r; { nb::gil_scoped_release rel; r = cacoa::cfPhiMoments(cscView(data, indices, indptr, n_genes, n_cells), soc, ul, lb, n_samples, min_n_obs_per_samp); }
    nb::dict d; d["mu"] = toNumpy(r.mu); d["v"] = toNumpy(r.v); d["n_units"] = r.n_units; return d; },
    "data"_a, "indices"_a, "indptr"_a, "n_genes"_a, "n_cells"_a, "sample_of_cell"_a, "units"_a, "lib"_a, "n_samples"_a, "min_n_obs_per_samp"_a = 3);
  m.def("cf_unit_profiles", [](const Vec& data, const IVec& indices, const IVec& indptr, int n_genes, int n_cells, const IVec& sample_of_cell, nb::list units, const Vec& lib, int n_samples,
                               int min_n_obs_per_samp, const IMat& pairs, nb::dict prof_opts) {
    const std::vector<int> soc(sample_of_cell.data(), sample_of_cell.data() + sample_of_cell.shape(0)); const std::vector<double> lb(lib.data(), lib.data() + lib.shape(0));
    const cacoa::IndexLists ul = indexLists(units); const cacoa_prof::ProfOpts po = profOpts(prof_opts);
    std::vector<cacoa::UnitProfileResult> res; { nb::gil_scoped_release rel; res = cacoa::cfUnitProfiles(cscView(data, indices, indptr, n_genes, n_cells), soc, ul, lb, n_samples, min_n_obs_per_samp, imatView(pairs), po); }
    nb::list out;
    for (const cacoa::UnitProfileResult& r : res) {
      const cacoa_prof::Unit& u = r.unit; nb::dict d;
      d["genes"] = toNumpy(arma::conv_to<arma::ivec>::from(u.genes)); d["present"] = toNumpy(arma::conv_to<arma::ivec>::from(u.present));
      d["x"] = toNumpy(u.x); d["v"] = toNumpy(u.v); d["w"] = toNumpy(u.w); d["mu"] = toNumpy(u.mu); d["c"] = toNumpy(u.c); d["tau2"] = toNumpy(u.t2); d["y"] = toNumpy(r.y);
      d["nobs"] = toNumpy(std::vector<int>(u.nobs.begin(), u.nobs.end())); out.append(d);
    }
    return out; },
    "data"_a, "indices"_a, "indptr"_a, "n_genes"_a, "n_cells"_a, "sample_of_cell"_a, "units"_a, "lib"_a, "n_samples"_a, "min_n_obs_per_samp"_a, "pairs"_a, "prof_opts"_a);

  m.def("random_order", [](int n, uint64_t seed) { return toNumpy(cacoa::randomOrder(n, seed)); }, "n"_a, "seed"_a = 1, "A random order of 0..n-1 fixed by the seed (the core's generator, shared with R).");
  m.def("random_signs", [](int n, uint64_t seed) { return toNumpy(cacoa::randomSigns(n, seed)); }, "n"_a, "seed"_a = 7, "n random signs +-1 fixed by the seed (the kernel probes, shared with R).");
  // ---- relabelings from plan codes (0-based output; the plan is decided by the host) ----
  m.def("draw_permutations", [](const IVec& in_set, const IVec& stratum, const IVec& label, nb::object unit, nb::object slot, nb::object unit_key, int B, uint64_t seed) {
    cacoa::PlanCodes plan; plan.in_set = ivec(in_set); plan.stratum = ivec(stratum); plan.label = ivec(label);
    if (!unit.is_none()) plan.unit = ivec(nb::cast<IVec>(unit)); if (!slot.is_none()) plan.slot = ivec(nb::cast<IVec>(slot)); if (!unit_key.is_none()) plan.unit_key = ivec(nb::cast<IVec>(unit_key));
    arma::umat P; { nb::gil_scoped_release rel; P = cacoa::drawPermutations(plan, B, seed); }
    return toNumpy(arma::conv_to<arma::imat>::from(P)); },
    "in_set"_a, "stratum"_a, "label"_a, "unit"_a = nb::none(), "slot"_a = nb::none(), "unit_key"_a = nb::none(), "B"_a = 999, "seed"_a = 1,
    "B random relabelings of a plan (columns: sample i takes the labels of sample p[i]); the same seed gives the same draws in R and Python.");
  m.def("enumerate_permutations", [](const IVec& in_set, const IVec& stratum, const IVec& label, nb::object unit, nb::object slot, nb::object unit_key) {
    cacoa::PlanCodes plan; plan.in_set = ivec(in_set); plan.stratum = ivec(stratum); plan.label = ivec(label);
    if (!unit.is_none()) plan.unit = ivec(nb::cast<IVec>(unit)); if (!slot.is_none()) plan.slot = ivec(nb::cast<IVec>(slot)); if (!unit_key.is_none()) plan.unit_key = ivec(nb::cast<IVec>(unit_key));
    arma::umat P; { nb::gil_scoped_release rel; P = cacoa::enumeratePermutations(plan); }
    return toNumpy(arma::conv_to<arma::imat>::from(P)); },
    "in_set"_a, "stratum"_a, "label"_a, "unit"_a = nb::none(), "slot"_a = nb::none(), "unit_key"_a = nb::none());
  m.def("log_distinct_permutations", [](const IVec& in_set, const IVec& stratum, const IVec& label, nb::object unit, nb::object slot, nb::object unit_key) {
    cacoa::PlanCodes plan; plan.in_set = ivec(in_set); plan.stratum = ivec(stratum); plan.label = ivec(label);
    if (!unit.is_none()) plan.unit = ivec(nb::cast<IVec>(unit)); if (!slot.is_none()) plan.slot = ivec(nb::cast<IVec>(slot)); if (!unit_key.is_none()) plan.unit_key = ivec(nb::cast<IVec>(unit_key));
    return cacoa::logDistinctPermutations(plan); }, "in_set"_a, "stratum"_a, "label"_a, "unit"_a = nb::none(), "slot"_a = nb::none(), "unit_key"_a = nb::none());
}
