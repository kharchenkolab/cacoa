#ifndef CACOA_PERM_STATS_HPP
#define CACOA_PERM_STATS_HPP

#include "cacoa/arma.hpp"

// Per-permutation statistics of the pairwise-effects engine and the distance model (R: permutedStats() and the weighted
// kernels in R/pairwise_inference.R, R/expression_shifts_api.R). P holds 1-based sample permutations as columns.
namespace cacoa {
struct WeightedContrastFit { arma::rowvec stats; arma::vec w; arma::vec score; };

arma::vec permuted_contrast_F(const arma::mat& G, const arma::vec& a, const arma::mat& H, double cXc, int q, const arma::imat& P);
arma::vec permuted_contrast_F_fl(const arma::mat& K1, const arma::mat& K2, const arma::mat& K3, const arma::mat& K4, const arma::vec& a, const arma::mat& H, double cXc, int q, const arma::imat& P);
arma::mat permuted_contrast_stats(const arma::mat& G, const arma::mat& X, const arma::mat& Z, const arma::mat& A, const arma::mat& H, const arma::vec& a, const arma::vec& cvec, double cXc, int q, const arma::vec& znum, const arma::vec& zden, const arma::imat& P, const arma::uvec& z_fixed, bool bias_correct = true, bool need_var = true);
arma::mat permuted_contrast_stats_fl(const arma::mat& K1, const arma::mat& K2, const arma::mat& K3, const arma::mat& K4, const arma::mat& X, const arma::mat& Z, const arma::mat& A, const arma::mat& H, const arma::vec& a, const arma::vec& cvec, double cXc, int q, const arma::vec& znum, const arma::vec& zden, const arma::imat& P, bool bias_correct = true, bool need_var = true);
arma::mat permuted_term_stats(const arma::mat& G, const arma::mat& Hf, const arma::mat& Hr, const arma::mat& Zf, const arma::mat& Zr, double df, double nu, int qZf, int qZr, const arma::imat& P, bool need_disp = true);
arma::mat permuted_term_stats_fl(const arma::mat& K1, const arma::mat& K2, const arma::mat& K3, const arma::mat& K4, const arma::mat& Hf, const arma::mat& Hr, const arma::mat& Zf, const arma::mat& Zr, double df, double nu, int qZf, int qZr, const arma::imat& P, bool need_disp = true);
arma::mat permuted_contrast_stats_w(const arma::mat& G, const arma::mat& X, const arma::mat& Z, const arma::vec& w, const arma::vec& cvec, const arma::vec& znum, const arma::vec& zden, const arma::imat& P, bool freedman_lane, const arma::vec& w_fl, const arma::uvec& z_fixed, bool bias_correct = true, bool need_var = true, int robust = 0, double k = 1.345, int maxit = 5);
arma::mat permuted_term_stats_w(const arma::mat& G, const arma::mat& Xf, const arma::mat& Xr, const arma::mat& Zf, const arma::mat& Zr, const arma::vec& w, const arma::imat& P, bool freedman_lane, const arma::vec& w_fl, bool need_disp = true, int robust = 0, double k = 1.345, int maxit = 5);
WeightedContrastFit weighted_contrast_fit(const arma::mat& G, const arma::mat& X, const arma::mat& Z, const arma::vec& base, const arma::vec& cvec, const arma::vec& znum, const arma::vec& zden, bool bias_correct = true, int robust = 0, double k = 1.345, int maxit = 5);
}

#endif
