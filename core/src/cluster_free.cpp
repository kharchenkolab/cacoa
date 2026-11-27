// Per-cell, per-gene neighbourhood means for the cluster-free DE (R: estimateClusterFreeDE()). The older per-cell z-score
// and shift estimators that lived here (clusterFreeZScoreMat, estimateClusterFreeExpressionShifts{C,Info}) were not called
// from R and were removed in phase 1 of lm2.
#include "cacoa/cluster_free.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <vector>

#include "cacoa/eigen_views.hpp"
#include "cf_common.h"

namespace cacoa {

namespace {
const double EPS = std::numeric_limits<double>::epsilon();

Eigen::MatrixXd buildCellXSampleMatrix(const Eigen::VectorXd &gene_vec, const std::vector<int> &sample_factor,
                                       const IndexLists &nn_ids, const std::vector<std::vector<unsigned>> &n_obs_per_samp,
                                       const std::vector<size_t>& non_zero_ids) {
    assert_r(gene_vec.size() > 0, "gene_vec is empty");
    assert_r(gene_vec.size() == (Eigen::Index)sample_factor.size(),
             "gene_vec size (" + std::to_string(gene_vec.size()) +
             ") must match the sample_factor size (" + std::to_string(sample_factor.size()) + ")");
    assert_r(n_obs_per_samp.size() == sample_factor.size(),
             "n_obs_per_samp size (" + std::to_string(n_obs_per_samp.size()) +
             ") must match the sample_factor size (" + std::to_string(sample_factor.size()) + ")");
    Eigen::MatrixXd sample_x_cell_cm = Eigen::MatrixXd::Zero(n_obs_per_samp.at(0).size(), gene_vec.size());
    for (size_t ci : non_zero_ids) {
        const auto &n_obs = n_obs_per_samp.at(ci);
        for (const int *it = nn_ids.begin((int)ci); it != nn_ids.end((int)ci); ++it) {
            const int fac = sample_factor.at(*it);
            sample_x_cell_cm(fac, ci) += gene_vec(*it) / n_obs.at(fac);
        }
    }
    return sample_x_cell_cm;
}

std::vector<size_t> findNonZeroInds(const Eigen::VectorXd &vec) {
    std::vector<size_t> nz_ids;
    for (Eigen::Index i = 0; i < vec.size(); ++i) if (vec(i) > EPS) nz_ids.emplace_back((size_t)i);
    return nz_ids;
}
} // namespace

std::vector<std::vector<int>> mapIds(const std::vector<std::vector<int>> &ids_vec, const std::vector<int> &id_map) {
    std::map<int, int> id_map_c;
    for (size_t i = 0; i < id_map.size(); ++i) id_map_c.emplace(id_map[i], (int)i + 1);
    std::vector<std::vector<int>> res_ids;
    for (auto const &ids : ids_vec) {
        std::vector<int> mapped;
        for (int id : ids) { auto iter = id_map_c.find(id); if (iter != id_map_c.end()) mapped.emplace_back(iter->second); }
        res_ids.emplace_back(mapped);
    }
    return res_ids;
}

void clusterFreeGeneMat(const CscView &cm_view, const std::vector<int> &samp, const IndexLists &nn_ids, int min_n_obs_per_samp,
                        int gi, double na, double *Y) {
  const SparseCols cm = sparseCols(cm_view);
  assert_r(cm.rows() == (int)samp.size(), "cm rows must equal length(sample_per_cell)");
  assert_r(gi >= 0 && gi < cm.cols(), "gi out of range");
  const int n_cells = cm.rows();
  const int n_samples = (*std::max_element(samp.begin(), samp.end())) + 1;
  assert_r(nn_ids.size() == n_cells, "nn_ids length must equal number of cells (rows of cm)");
  // for each focal cell, count neighbours by sample (used for averaging and the NA threshold)
  std::vector<std::vector<unsigned>> n_obs_per_samp; n_obs_per_samp.reserve(n_cells);
  for (int ci = 0; ci < n_cells; ++ci) {
    std::vector<unsigned> counts(n_samples, 0u);
    for (const int *it = nn_ids.begin(ci); it != nn_ids.end(ci); ++it) {
      assert_r(*it >= 0 && *it < n_cells, "nn_ids has an index outside the cells");
      const int fac = samp.at(*it);
      assert_r(fac >= 0 && fac < n_samples, "sample id out of range in nn_ids");
      counts[fac] += 1u;
    }
    n_obs_per_samp.emplace_back(std::move(counts));
  }
  const Eigen::VectorXd gene_vec = cm.col(gi);
  const auto nz_ids = findNonZeroInds(gene_vec);        // focal cells with gene > EPS
  const Eigen::MatrixXd sample_x_cell = buildCellXSampleMatrix(gene_vec, samp, nn_ids, n_obs_per_samp, nz_ids);
  for (long j = 0; j < (long)n_samples * n_cells; ++j) Y[j] = 0.0;
  for (size_t k = 0; k < nz_ids.size(); ++k) {
    const int ci = (int)nz_ids[k];
    const auto &counts = n_obs_per_samp[ci];
    for (int s = 0; s < n_samples; ++s)
      Y[s + (long)ci * n_samples] = counts[s] >= (unsigned)min_n_obs_per_samp ? sample_x_cell(s, ci) : na;
  }
}

} // namespace cacoa
