#ifndef CACOA_SHIFT_KERNEL_HPP
#define CACOA_SHIFT_KERNEL_HPP

#include <string>
#include <vector>

#include "cacoa/arma.hpp"
#include "cacoa/pooled_result.hpp"
#include "cacoa/types.hpp"

// The cluster-free expression-shift kernel (R: clusterFreeExpressionShifts()): per neighbourhood unit the sample
// profiles, their pair distances (distance model) or the per-gene statistic (gsd), and the permutation test through the
// shared accumulator. Options are plain structs; validate() checks them as the former R-list parsers did.
namespace cacoa_prof {
struct ProfOpts {
  double scale = 1e3;
  int dist = 1;                // 1 cor (gene-centred), 2 euclidean
  bool noise = false;          // M2 noise model (gene weights 1 / (vbar + tau2))
  bool tau = false;            // tau2(mu) floor in the gene weights
  bool correct = false;        // known-noise correction
  double disatt_floor = 0.05;
  double unit_detection = 0;   // > 0: per unit, only the genes detected in at least this fraction of the unit's cells (label-free)
  std::vector<double> mu_grid, phi, tau2;   // curves on mu = log10(pbar)
  std::vector<double> lam_grid, s_grid;     // Poisson lookup axes: log10(lambda), log10(scale / N)
  arma::mat V1;                             // Var(log10(s Y + 1)), Y ~ Pois(lambda); rows lambda, cols s
};
void validate(const ProfOpts &o);

struct Unit {
  arma::uvec genes, present;   // rows of cm used; samples with >= min cells
  arma::mat x, v;              // genes x n_samples (columns of absent samples unused)
  arma::vec w, mu, c, t2;      // gene weights, log10 pbar, sample noise c_a (n_samples), tau2(mu_g) (zeros without the floor)
  std::vector<unsigned> nobs;
};
} // namespace cacoa_prof

namespace cacoa_gsd {
struct GsdOpts {
  int mode = 2;          // 1 model variance, 2 moderated
  double gamma = 0;      // 0 adaptive; 1, 2, 4, 8, or >= 99 (max) for one T only
  double d0 = 10;        // prior degrees of freedom of the model variance in the moderated variance
  double winsor_k = 0;   // > 0: winsorize each gene's values at med +- k robust sd (label-free)
  int force_lm = 0;      // 1: the general kernel also for two-group designs (tests)
  int sym = 1;           // 1 (default): the standardizations over relabelings (adaptive combination, unit z) include the observed data set, so that
                         // it is treated exactly as the relabeled ones; 0: over the relabeled data sets only. Standardizing the observed value by the
                         // others but each relabeled value by a set that includes itself makes the observed one slightly more extreme: immaterial for a
                         // rank p-value, but it raised the far-tail calls of the maps by a third (paired data, 400 null data sets)
  int fl_norm = 3;       // Freedman-Lane, scale of the relabeled statistics: 0 one average factor, 1 per relabeling, 2 per relabeling, to the observed arrangement,
                         // 3 (default) as 1 with the residuals of the relabeled fit made independent of the relabeled contrast estimate
  int keep_genes = 0;    // 1: keep, per tested unit, the observed contrast estimate and its moderated error of every gene (the gene programs)
};
void validate(const GsdOpts &o);
} // namespace cacoa_gsd

namespace cacoa {

// Options shared by the batched and the streaming kernel (the former trailing arguments of the entry points).
struct ShiftOptions {
  bool freedman_lane = true, bias_correct = true; int n_cores = 1; int robust = 0; double robust_k = 1.345;
  arma::vec z_grid; arma::ivec group; bool keep_perm = false, average = false;
  const std::vector<std::vector<int>> *avg_nn = nullptr;   // 0-based neighbour lists with self, when average
  bool vectorize = true, standardize = true;
};
struct ShiftResult {
  PooledResult pooled; arma::vec shift; arma::ivec n;
  // with GsdOpts::keep_genes: per unit (empty where not tested) the genes used (rows of cm), the observed contrast estimate and its
  // moderated error per gene (beta / se is the gene's z of the observed arrangement)
  std::vector<arma::uvec> genes; std::vector<arma::vec> gene_beta, gene_se;
};

// Batched kernel on a precomputed pair-layout distance matrix Y (pairs x cells): the reference for the streaming kernel.
// P: 1-based sample permutations as columns; level_code, stratum, inset: per sample (see the R model layer).
ShiftResult clusterFreeShiftBatch(const arma::mat &Y, const arma::imat &pairs, int n_samples, const arma::mat &X, const arma::vec &cvec,
                                  const arma::ivec &level_code, int min_samp_per_level, const arma::ivec &stratum, const arma::uvec &inset,
                                  const arma::imat &P, const ShiftOptions &o);

// Normalized profiles, noise, weights and pair distances of a list of units (0-based cell ids per unit), one per unit.
struct UnitProfileResult { cacoa_prof::Unit unit; arma::vec y; };
std::vector<UnitProfileResult> cfUnitProfiles(const CscView &cm, const std::vector<int> &sample_of_cell, const IndexLists &units,
                                              const std::vector<double> &lib, int n_samples, int min_n_obs_per_samp, const arma::imat &pairs,
                                              const cacoa_prof::ProfOpts &o);

// Moment estimates of the within-unit heterogeneity for the noise-curve fit: pairs (mu, v) over units, samples and genes.
struct PhiMoments { std::vector<double> mu, v; int n_units = 0; };
PhiMoments cfPhiMoments(const CscView &cm, const std::vector<int> &sample_of_cell, const IndexLists &units, const std::vector<double> &lib,
                        int n_samples, int min_n_obs_per_samp);

// Streaming kernel: profiles, distances and the test per cell, nothing cells-wide kept. cm is genes x cells; sample_of_cell
// 0-based; nn the 0-based neighbour lists; pairs 0-based sample indices; prof (normalized profiles) and gsd (per-gene
// statistic) are optional; lib (per-cell library sizes) is needed with prof.
ShiftResult clusterFreeShiftStream(const CscView &cm, const std::vector<int> &sample_of_cell, const std::vector<std::vector<int>> &nn,
                                   int min_n_obs_per_samp, const std::string &dist, bool log_vecs, const arma::imat &pairs, int n_samples,
                                   const arma::mat &X, const arma::vec &cvec, const arma::ivec &level_code, int min_samp_per_level,
                                   const arma::ivec &stratum, const arma::uvec &inset, const arma::imat &P, const ShiftOptions &o,
                                   const cacoa_prof::ProfOpts *prof, const std::vector<double> &lib, const cacoa_gsd::GsdOpts *gsd, bool avg_count);
}

#endif
