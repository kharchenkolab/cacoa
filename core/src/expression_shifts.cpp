#include "cacoa/expression_shifts.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <vector>

#include "cacoa/eigen_views.hpp"
#include "cf_common.h"

namespace cacoa {

arma::mat expressionShiftsPairs(const CscView &cm_view, const std::vector<int> &sample_of_cell, const IndexLists &units,
                                const arma::imat &pairs, int min_n_obs_per_samp, const std::string &dist, bool log_vecs) {
  const SparseCols cm = sparseCols(cm_view);
  require(cm.cols() == (int)sample_of_cell.size(), "cm.ncols (" + std::to_string(cm.cols()) + ") must equal length(sample_per_cell) (" + std::to_string(sample_of_cell.size()) + ").");
  require(pairs.n_cols == 2, "pairs_mat must have exactly 2 columns (sample indices).");
  require(dist == "cor" || dist == "cosine" || dist == "js", "dist must be one of {'cor','cosine','js'}.");
  int max_fac = -1;
  for (size_t i = 0; i < sample_of_cell.size(); ++i) { require(sample_of_cell[i] >= 0, "sample_per_cell must be a positive (1-based) factor."); max_fac = std::max(max_fac, sample_of_cell[i]); }
  const int n_samples = max_fac + 1;
  if (pairs.n_rows > 0) require(pairs.min() >= 0 && pairs.max() < n_samples, "pairs_mat has indices outside [0, " + std::to_string(n_samples) + ") after normalization.");
  const int n_neigh = units.size();
  arma::mat Y(pairs.n_rows, n_neigh);
  Y.fill(std::numeric_limits<double>::quiet_NaN());
  for (int k = 0; k < n_neigh; ++k) {
    const std::vector<int> ids(units.begin(k), units.end(k));
    for (int v : ids) require(v >= 0 && v < cm.cols(), "nn_ids[[" + std::to_string(k + 1) + "]] has out-of-range index.");
    if ((int)ids.size() < min_n_obs_per_samp) continue;
    std::vector<unsigned> n_obs_per_samp = count_values(sample_of_cell, ids, n_samples);
    Eigen::MatrixXd collapsed = collapseMatrixNorm(cm, sample_of_cell, ids, n_obs_per_samp);
    if (log_vecs) for (Eigen::Index i = 0; i < collapsed.size(); ++i) collapsed(i) = std::log10(1e3 * collapsed(i) + 1.0);
    for (arma::uword r = 0; r < pairs.n_rows; ++r) {
      const int a = pairs(r, 0), b = pairs(r, 1);
      if (a < 0 || b < 0 || a >= n_samples || b >= n_samples) continue;
      if ((int)n_obs_per_samp[a] < min_n_obs_per_samp || (int)n_obs_per_samp[b] < min_n_obs_per_samp) continue;
      const Eigen::VectorXd v1 = collapsed.col((Eigen::Index)a);
      const Eigen::VectorXd v2 = collapsed.col((Eigen::Index)b);
      Y(r, k) = estimateVectorDistance(v1, v2, dist);
    }
  }
  return Y;
}

std::vector<double> medianFilter(const std::vector<double> &x, const std::vector<std::vector<int>> &nn,
                                 const std::vector<size_t> &non_zero_ids) {
  require(nn.size() == x.size(), "nn_ids length (" + std::to_string(nn.size()) + ") must equal length(x) (" + std::to_string(x.size()) + ").");
  return applyMedianFilter(x, nn, non_zero_ids);
}

std::vector<double> adjustedZScoresMaxStat(const std::vector<double> &z_obs, int alt, std::vector<double> max_vals,
                                           std::vector<double> min_vals, double wins, bool smooth,
                                           const std::vector<std::vector<int>> &nn, const std::vector<size_t> &non_zero_ids) {
  require(alt == 0 || alt == 1 || alt == 2, "alt must be 0, 1, or 2.");
  require(min_vals.size() == max_vals.size(), "max_vals and min_vals must have equal lengths.");
  std::sort(max_vals.begin(), max_vals.end());
  std::sort(min_vals.begin(), min_vals.end());
  if (alt == 1) return adjustZScoresWithPermutations(z_obs, wins, max_vals);   // one-sided: the maxima only
  std::mutex r_mut;
  return adjustZScoresWithPermutations(z_obs, nn, non_zero_ids, wins, smooth, min_vals, max_vals, r_mut);
}

} // namespace cacoa
