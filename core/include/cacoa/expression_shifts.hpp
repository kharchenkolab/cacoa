#ifndef CACOA_EXPRESSION_SHIFTS_HPP
#define CACOA_EXPRESSION_SHIFTS_HPP

#include <string>
#include <vector>

#include "cacoa/arma.hpp"
#include "cacoa/types.hpp"

namespace cacoa {
// Sample-sample distances within neighbourhoods: Y (pairs x neighbourhoods). cm is genes x cells; the cells of every
// neighbourhood are collapsed to per-sample means (log10(1e3 x + 1) when log_vecs), and for every row of pairs (0-based
// sample indices) the distance ("cor", "cosine" or "js") between the two sample vectors; NaN where a sample has fewer than
// min_n_obs_per_samp cells in the neighbourhood.
arma::mat expressionShiftsPairs(const CscView &cm, const std::vector<int> &sample_of_cell, const IndexLists &units,
                                const arma::imat &pairs, int min_n_obs_per_samp, const std::string &dist, bool log_vecs);

// Median of each value over its neighbours (nn: 0-based lists, one per value, never empty), for the positions in
// non_zero_ids; the other positions are 0.
std::vector<double> medianFilter(const std::vector<double> &x, const std::vector<std::vector<int>> &nn,
                                 const std::vector<size_t> &non_zero_ids);

// Permutation-adjusted z-scores from the per-permutation extremes (max-statistic adjustment): alt 0 two-sided, 1 greater,
// 2 less; max_vals and min_vals (length B) are sorted here; with smooth the statistics are first median-filtered over nn
// (one non-empty 0-based list per value) at the positions non_zero_ids.
std::vector<double> adjustedZScoresMaxStat(const std::vector<double> &z_obs, int alt, std::vector<double> max_vals,
                                           std::vector<double> min_vals, double wins, bool smooth,
                                           const std::vector<std::vector<int>> &nn, const std::vector<size_t> &non_zero_ids);
}

#endif
