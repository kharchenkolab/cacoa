#ifndef CACOA_POOLED_STATS_HPP
#define CACOA_POOLED_STATS_HPP

#include <vector>

namespace cacoa {
// Pooled permutation summaries of the cluster-free maps (R: scanCallCounts(), pooledScanStep(), pooledMinPFDR()).
// Matrices are column-major. "tail": 0 identity, 1 absolute value, 2 negation; non-finite values count as -Inf.

// scanCallCounts(): S is the (B + 1) x N matrix of tail-transformed (and, if asked, standardized) statistics, row 0
// observed. Returns per row the number of data sets called at FDR alpha against the pool of all values.
std::vector<int> scanCallCounts(const double *S, int nr, int N, double alpha, int n_cores);
// The same from the observed statistics s_obs (N) and the permuted B x N matrix sp, with the tail transform applied here.
std::vector<int> scanCallCountsRaw(const double *s_obs, const double *sp, int B, int N, int tail, double alpha, int n_cores);
// The same with each cell standardized over its B + 1 values (the shift map), no tail transform.
std::vector<int> scanCallCountsStd(const double *s_obs, const double *sp, int B, int N, double alpha, int n_cores);
// pooledScanStep(): writes pp (B x N, the pooled p of every permuted value), p (N) and ge (N, pool values at or above s_obs).
void pooledScanStep(const double *s_obs, const double *sp, int B, int N, int tail, int n_cores, double *pp, double *p, double *ge);
// pooledMinPFDR() counts: per observed value the permuted values at or below it (cnt) and the observed values at or below
// it (R). Returns the pool size.
double pooledMinCounts(const double *m_obs, int N, const double *m_perm, long M, int n_cores, double *cnt, double *R);
}

#endif
