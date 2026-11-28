// Transitional (phase 1): the Rcpp side of the accumulator, used by the entry points that still live in the core files
// (cluster_free_shift_kernel.cpp, lm_fit.cpp). Moves into r/src/bindings.cpp when those are converted.
#ifndef CACOA_CF_ACCUM_RCPP_H
#define CACOA_CF_ACCUM_RCPP_H

#include <RcppArmadillo.h>
#include "cf_accum.h"

namespace cacoa_cf {

inline Rcpp::List accumResult(const Accum::Result &a) {
  return Rcpp::List::create(Rcpp::_["stat"] = a.stat, Rcpp::_["p"] = a.pval, Rcpp::_["z"] = a.z, Rcpp::_["n_perm"] = a.nperm,
                            Rcpp::_["max"] = a.mx, Rcpp::_["min"] = a.mn, Rcpp::_["hist"] = a.hist, Rcpp::_["grid"] = a.grid,
                            Rcpp::_["group_sum"] = a.gsum, Rcpp::_["group_count"] = a.gcount, Rcpp::_["group_obs"] = a.gobs, Rcpp::_["group_n"] = a.gn,
                            Rcpp::_["perm"] = a.perm, Rcpp::_["averaged"] = a.average);
}

// 0-based neighbour lists (self included) from an R list of integer vectors
inline std::vector<std::vector<int>> neighbour_lists(Rcpp::List nn_ids, bool one_based, int n_cells, bool add_self) {
  std::vector<std::vector<int>> nn(nn_ids.size());
  for (int k = 0; k < nn_ids.size(); ++k) {
    Rcpp::IntegerVector ids = nn_ids[k]; nn[k].reserve(ids.size() + 1); bool has_self = false;
    for (int t = 0; t < ids.size(); ++t) { if (Rcpp::IntegerVector::is_na(ids[t])) continue; int v = one_based ? ids[t] - 1 : ids[t];
      if (v < 0 || v >= n_cells) Rcpp::stop("neighbour list %d has an index outside the cells", k + 1); if (v == k) has_self = true; nn[k].push_back(v); }
    if (add_self && !has_self) nn[k].push_back(k);
  }
  return nn;
}

inline Rcpp::List accumResult(const Accum &a) { return accumResult(a.result()); }

} // namespace cacoa_cf
#endif
