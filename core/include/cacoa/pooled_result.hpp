#ifndef CACOA_POOLED_RESULT_HPP
#define CACOA_POOLED_RESULT_HPP

#include "cacoa/arma.hpp"

namespace cacoa {
// What the pooled accumulator of the cluster-free maps returns per run: per cell the observed statistic, exact p-value,
// standardized z and the number of admissible relabelings; per relabeling the extremes of z, the pooled histogram on `grid`
// and the per-group sums and counts; the permutation matrix when kept.
struct PooledResult {
  arma::vec stat, pval, z; arma::ivec nperm; arma::vec mx, mn; arma::imat hist; arma::vec grid;
  arma::mat gsum; arma::imat gcount; arma::vec gobs; arma::ivec gn; arma::mat perm; bool average = false;
};
}

#endif
