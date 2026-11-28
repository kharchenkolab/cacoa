#ifndef CACOA_LM_FIT_HPP
#define CACOA_LM_FIT_HPP

#include <string>
#include <vector>

#include "cacoa/arma.hpp"
#include "cacoa/pooled_result.hpp"

namespace cacoa {

// Options of fitAndRandomize() (the former arguments of fit_and_randomize(); see lm_fit.cpp for their meaning).
struct FitOptions {
  int n_randomizations = 100;
  std::string alternative = "two-sided";   // "two-sided", "greater", "less"
  bool return_residuals = true, return_sampled_fits = false, return_sampled_stats = false;
  std::string robust = "none";             // "none", "huber", "winsor"
  double huber_k = 1.345; int huber_maxit = 8; double huber_tol = 1e-6;
  std::string na_mode = "drop";            // "drop", "impute_weak"
  double na_weight = 1e-4; std::string na_center = "mean";
  double illcond_rcond = 1e-12, pinv_tol = 0.0;
  int n_cores = 1;
  std::string statistic = "t";             // "t", "coef"
  bool pooled = false; arma::vec z_grid; bool use_abs = true; arma::ivec group; bool average = false;
  bool closed_form = true, pooled_standardize = false;
  arma::vec prior_var; double prior_df = 0;
  std::vector<int> perm_units, perm_slots;
};

struct FitResult {
  arma::mat coef; arma::vec effect, se; arma::ivec df; arma::vec stat, p_value, effect_perm_mean; bool closed_form = false;
  bool has_residuals = false; arma::mat residuals;
  bool has_sampled_stats = false, has_sampled_effects = false; arma::mat sampled_stats, sampled_effects;
  bool has_pooled = false; PooledResult pooled;
  bool has_sampled_fits = false; std::vector<arma::mat> sampled_fits;
};

// Fits Y[, j] ~ X (| Z) for every column j of Y, estimates the contrast and tests it against the relabelings in
// perm_matrix (n x B, 0-based row indices; null for none). Z (null for none), perm_groups (0-based row index sets in which
// the relabelings were drawn; null for one cell) and nn_graph (0-based neighbour lists with self, for pooled averaging) are
// optional.
FitResult fitAndRandomize(const arma::mat& X, const arma::mat& Y, const arma::vec& contrast, const arma::mat* Z,
                          const std::vector<arma::uvec>* perm_groups, const arma::umat* perm_matrix,
                          const std::vector<std::vector<int>>* nn_graph, const FitOptions& o);
}

#endif
