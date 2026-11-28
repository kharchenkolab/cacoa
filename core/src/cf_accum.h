// Shared accumulator of the cluster-free per-cell permutation tests (density map and expression-shift map).
//
// Every kernel hands over, per cell, the observed statistic and its vector of permuted statistics (NaN where the
// cell is not tested under a relabeling). The accumulator computes the exact permutation p-value, the
// permutation-standardized statistic z (observed minus permutation mean over permutation sd) and its permuted
// values, and accumulates what the pooled procedures need without keeping the permutations x cells matrix:
//   - per-permutation histograms of the permuted z (or |z|) pooled over cells on a fixed grid (the pooled
//     permutation p-values and FDR, pooledPermutationP() / permutationFDR() in R),
//   - per-permutation extremes of z over cells (max-statistic adjustment),
//   - per-group sums and counts of the permuted z and the observed sum (exact group-level permutation test).
// With `average` the statistics are first averaged over each cell and its graph neighbours (self included in
// `nn_graph`), observed and permuted alike (NaN counted as 0, divisor the neighbourhood size), and the per-cell
// quantities above are computed from the averaged values in finalize(): the exact test of the one-hop-larger unit.
// The permutation matrix is kept only on request (keep_perm), of the averaged statistics when averaging.
// Every result is independent of the thread count and of the order in which the workers finish: the averages are
// gathered in index order from the units' stored statistics (in double), and the per-group sums are added in cell
// order in finalize() from the cells' stored standardized values.
#ifndef CACOA_CF_ACCUM_H
#define CACOA_CF_ACCUM_H

#include "cacoa/arma.hpp"
#include "cacoa/types.hpp"
#include "cacoa/pooled_result.hpp"
#include <mutex>
#include <vector>
#include <algorithm>
#include <cmath>
#include "parallel.h"

namespace cacoa_cf {

struct Accum {
  arma::uword m, B;
  arma::vec stat, pval, z; arma::ivec nperm;
  arma::vec mx, mn; arma::imat hist; arma::vec grid; bool use_abs; bool negate; int alt_code; bool standardize;   // histogram of the standardized z (standardize) or of the raw statistic; |.| (use_abs), negated (negate); alt_code: 0 two-sided, 1 greater, 2 less
  arma::ivec group; arma::mat gsum; arma::imat gcount; arma::vec gobs; arma::ivec gn;
  arma::mat perm;                                     // B x m (keep_perm)
  bool average; const std::vector<std::vector<int>>* nn; std::vector<double> unit_obs, unit_perm; std::vector<char> seen;   // per tested unit (average): obs and its B permuted values
  std::vector<double> zp_store; std::vector<char> has_zp;   // per cell (groups): the standardized permuted values, summed per group in cell order in finalize()
  std::mutex lock;
  // thinned units (by_count): only index units are tested; each cell's average is over the index units scattered into it
  // (divisor = their number, cnt), not over its own neighbour list, and a cell needs no result of its own
  bool by_count = false; std::vector<int> cnt;

  Accum(arma::uword m_, arma::uword B_, const arma::vec& z_grid, bool use_abs_, int alt_code_, const arma::ivec& group_, int n_groups,
        bool keep_perm, bool average_, const std::vector<std::vector<int>>* nn_graph, bool standardize_ = true)
    : m(m_), B(B_), stat(m_), pval(m_), z(m_), nperm(m_, arma::fill::zeros), mx(B_), mn(B_), grid(z_grid), use_abs(use_abs_), negate(alt_code_ == 2), alt_code(alt_code_), standardize(standardize_),
      group(group_), average(average_), nn(nn_graph) {
    stat.fill(arma::datum::nan); pval.fill(arma::datum::nan); z.fill(arma::datum::nan); mx.fill(-arma::datum::inf); mn.fill(arma::datum::inf);
    if (grid.n_elem) hist.zeros(B, grid.n_elem + 1);
    if (n_groups > 0) { gsum.zeros(B, n_groups); gcount.zeros(B, n_groups); gobs.zeros(n_groups); gn.zeros(n_groups); zp_store.assign((size_t)m * B, 0.0); has_zp.assign(m, 0); }
    if (keep_perm) { perm.set_size(B, m); perm.fill(arma::datum::nan); }
    if (average) {
      if (!nn || nn->size() != m) cacoa::fail("averaging needs one neighbour list per cell");
      unit_obs.assign(m, 0.0); unit_perm.assign((size_t)m * B, 0.0); seen.assign(m, 0);
    }
  }

  // per-cell quantities from an observed statistic and its permuted vector; thread-safe
  void cell(arma::uword k, double obs, const arma::vec& fp) {
    if (!std::isfinite(obs) || fp.n_elem != B) return;
    const arma::uvec adm = arma::find_finite(fp); const arma::uword B_adm = adm.n_elem;
    if (B_adm == 0) return;
    arma::uword ge = 0, le = 0, ge_abs = 0;
    const double tol = (average ? 1e-6 : 1e-12) * std::max(1.0, std::abs(obs));   // ties count; float32 accumulation under averaging
    for (arma::uword i = 0; i < B_adm; ++i) { const double v = fp[adm[i]]; if (v >= obs - tol) ++ge; if (v <= obs + tol) ++le; if (std::abs(v) >= std::abs(obs) - tol) ++ge_abs; }
    const double p = ((alt_code == 0 ? ge_abs : alt_code == 1 ? ge : le) + 1.0) / (B_adm + 1.0);
    const arma::vec fa = fp(adm); const double mu = arma::mean(fa), sdv = arma::stddev(fa);
    double zk = arma::datum::nan; arma::vec zp;
    if (std::isfinite(sdv) && sdv > 0) { zk = (obs - mu) / sdv; zp = (fp - mu) / sdv; }
    stat[k] = obs; pval[k] = p; nperm[k] = (int)B_adm; z[k] = zk;
    if (perm.n_elem) perm.col(k) = fp;                       // column k is written by one worker only
    if (!zp.n_elem) return;
    std::vector<arma::uword> bins;
    if (grid.n_elem) { bins.resize(B); for (arma::uword b = 0; b < B; ++b) { const double s = standardize ? zp[b] : fp[b]; const double v = use_abs ? std::abs(s) : (negate ? -s : s);
      bins[b] = std::isfinite(v) ? (arma::uword)(std::upper_bound(grid.begin(), grid.end(), v) - grid.begin()) : 0; } }
    const int g = (group.n_elem > k) ? group[k] : -1;
    const bool in_group = g >= 0 && (arma::uword)g < gsum.n_cols;
    if (in_group) { std::copy(zp.begin(), zp.end(), zp_store.begin() + (size_t)k * B); has_zp[k] = 1; }   // column k is written by one worker only
    std::lock_guard<std::mutex> lk(lock);   // the extremes and the histogram counts do not depend on the order of the updates
    for (arma::uword b = 0; b < B; ++b) {
      if (!std::isfinite(zp[b])) continue;
      if (zp[b] > mx[b]) mx[b] = zp[b];
      if (zp[b] < mn[b]) mn[b] = zp[b];
      if (grid.n_elem && std::isfinite(standardize ? zp[b] : fp[b])) ++hist(b, bins[b]);
    }
  }

  // the per-group sums of the standardized permuted values and of the observed z, added in cell order
  void reduceGroups() {
    if (!gsum.n_cols) return;
    for (arma::uword k = 0; k < m; ++k) {
      if (!has_zp[k]) continue;
      const int g = group[k]; const double* zp = zp_store.data() + (size_t)k * B;
      for (arma::uword b = 0; b < B; ++b) if (std::isfinite(zp[b])) { gsum(b, g) += zp[b]; ++gcount(b, g); }
      gobs[g] += z[k]; ++gn[g];
    }
    std::vector<double>().swap(zp_store);
  }

  // the accumulated quantities as plain values (the host turns them into its own objects)
  using Result = cacoa::PooledResult;
  Result result() const { return Result{stat, pval, z, nperm, mx, mn, hist, grid, gsum, gcount, gobs, gn, perm, average}; }

  // entry point of the kernels: direct per-cell accumulation, or the unit's statistics kept for the neighbours' averages
  void add(arma::uword k, double obs, const arma::vec& fp) {
    if (!average) { cell(k, obs, fp); return; }
    if (!std::isfinite(obs) || fp.n_elem != B) return;
    seen[k] = 1; unit_obs[k] = obs;
    double* row = unit_perm.data() + (size_t)k * B;
    for (arma::uword b = 0; b < B; ++b) { const double v = fp[b]; row[b] = std::isfinite(v) ? v : 0.0; }   // NaN counted as 0
  }

  // averaging: every cell gathers the statistics of the tested units that contain it (in unit order), divides by the
  // neighbourhood size (by_count: by the number of those units) and runs the per-cell accumulation on the averages;
  // then the group sums
  void finalize(int n_cores) {
    if (average) {
      std::vector<std::vector<int>> inv(m);   // units containing each cell, in increasing unit index
      for (arma::uword k = 0; k < m; ++k) { if (!seen[k]) continue; for (int j : (*nn)[k]) if (j >= 0 && (arma::uword)j < m) inv[j].push_back((int)k); }
      if (by_count) for (arma::uword j = 0; j < m; ++j) cnt[j] = (int)inv[j].size();
      cacoa::parallelFor(0, (int)m, [&](int k) {
        const std::vector<int>& ids = (*nn)[k];
        if (!by_count && ids.empty()) return;
        if (by_count ? inv[k].empty() : seen[k] == 0) return;         // a cell not tested on its own stays NA (its own vector is absent)
        const double inv_n = 1.0 / (double)(by_count ? inv[k].size() : ids.size());
        arma::vec fp(B, arma::fill::zeros); double obs = 0.0;
        for (int u : inv[k]) { obs += unit_obs[u]; const double* row = unit_perm.data() + (size_t)u * B; for (arma::uword b = 0; b < B; ++b) fp[b] += row[b]; }
        cell((arma::uword)k, obs * inv_n, fp * inv_n);
      }, n_cores, false);
      std::vector<double>().swap(unit_perm);
    }
    reduceGroups();
  }

};

} // namespace cacoa_cf
#endif
