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
#include "cacoa/pseudobulk.hpp"
#include "cacoa/random_intercept.hpp"
#include "cacoa/types.hpp"
#include "qnorm.h"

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

  m.def("fit_and_randomize", [](const FMat& X, const FMat& Y, const Vec& contrast, nb::object Z, nb::object perm_matrix, int n_randomizations,
                                const std::string& alternative, bool return_residuals, bool return_sampled_stats, const std::string& robust,
                                const std::string& na_mode, const std::string& statistic, int n_cores, bool closed_form) {
    cacoa::FitOptions o;
    o.n_randomizations = n_randomizations; o.alternative = alternative; o.return_residuals = return_residuals; o.return_sampled_stats = return_sampled_stats;
    o.robust = robust; o.na_mode = na_mode; o.statistic = statistic; o.n_cores = n_cores; o.closed_form = closed_form;
    const arma::mat Xm = matView(X), Ym = matView(Y); const arma::vec c = vecView(contrast);
    arma::mat Zm; bool has_Z = false;
    if (!Z.is_none()) { FMat z = nb::cast<FMat>(Z); Zm = matView(z); has_Z = Zm.n_cols > 0; }
    arma::umat P; bool has_P = false;
    if (!perm_matrix.is_none()) {
      IMat pm = nb::cast<IMat>(perm_matrix); P.set_size(pm.shape(0), pm.shape(1)); has_P = true;
      for (size_t b = 0; b < pm.shape(1); ++b) for (size_t i = 0; i < pm.shape(0); ++i) { const int v = pm(i, b); if (v < 0 || (size_t)v >= pm.shape(0)) throw std::invalid_argument("perm_matrix has an index outside the rows"); P(i, b) = (arma::uword)v; }
    }
    cacoa::FitResult r;
    { nb::gil_scoped_release release; r = cacoa::fitAndRandomize(Xm, Ym, c, has_Z ? &Zm : nullptr, nullptr, has_P ? &P : nullptr, nullptr, o); }
    nb::dict out;
    out["coef"] = toNumpy(r.coef); out["effect"] = toNumpy(r.effect); out["se"] = toNumpy(r.se); out["df"] = toNumpy(r.df); out["stat"] = toNumpy(r.stat);
    out["p_value"] = toNumpy(r.p_value); out["effect_perm_mean"] = toNumpy(r.effect_perm_mean); out["closed_form"] = r.closed_form;
    if (r.has_residuals) out["residuals"] = toNumpy(r.residuals);
    if (r.has_sampled_stats) out["sampled_stats"] = toNumpy(r.sampled_stats);
    if (r.has_sampled_effects) out["sampled_effects"] = toNumpy(r.sampled_effects);
    return out;
  }, "X"_a, "Y"_a, "contrast"_a, "Z"_a = nb::none(), "perm_matrix"_a = nb::none(), "n_randomizations"_a = 0, "alternative"_a = "two-sided",
  "return_residuals"_a = true, "return_sampled_stats"_a = false, "robust"_a = "none", "na_mode"_a = "drop", "statistic"_a = "t", "n_cores"_a = 1, "closed_form"_a = true,
  "Per-column linear-model fit of Y on X with a contrast, tested against the relabelings in perm_matrix (0-based row permutations as columns).");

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
}
