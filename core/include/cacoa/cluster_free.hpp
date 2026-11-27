#ifndef CACOA_CLUSTER_FREE_HPP
#define CACOA_CLUSTER_FREE_HPP

#include <vector>

#include "cacoa/types.hpp"

namespace cacoa {
// Maps every id of every list through id_map (value -> 1-based position in id_map); ids absent from the map are dropped
// (R: mapIds()).
std::vector<std::vector<int>> mapIds(const std::vector<std::vector<int>> &ids_vec, const std::vector<int> &id_map);

// Per-cell neighbourhood means of one gene per sample (R: estimateClusterFreeDE()). cm is cells x genes; sample_of_cell
// 0-based; nn the neighbours of every cell (0-based). Writes the n_samples x n_cells matrix (column-major) into Y: a column
// is filled for the cells where the gene is expressed, with `na` where a sample has fewer than min_n_obs_per_samp neighbours;
// the other columns are zero.
void clusterFreeGeneMat(const CscView &cm, const std::vector<int> &sample_of_cell, const IndexLists &nn, int min_n_obs_per_samp,
                        int gi, double na, double *Y);
}

#endif
