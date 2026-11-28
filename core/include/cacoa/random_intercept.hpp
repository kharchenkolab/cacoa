#ifndef CACOA_RANDOM_INTERCEPT_HPP
#define CACOA_RANDOM_INTERCEPT_HPP

#include <vector>

#include "cacoa/arma.hpp"

namespace cacoa {
// Contrast test with a random intercept per group, by relabeling (R: randomInterceptContrast(), composition with a grouping
// term). Per feature (column of Y): the generalized least-squares estimate of the contrast under y = F beta + u[group] + e,
// u ~ N(0, theta sigma^2), theta by restricted maximum likelihood over `grid`; its standard error and t statistic; and the same
// on every relabeled data set (the fit of the model without the tested contrast plus its exchanged residuals, on the
// whitened scale and transformed back, theta re-estimated). group: 0-based group per sample; P: 0-based sample permutations as
// columns. Results per feature; est_perm and t_perm are features x B.
struct RandomInterceptResult { arma::vec est, se, theta; arma::mat est_perm, t_perm; int df = 0; };
RandomInterceptResult randomInterceptContrast(const arma::mat &Y, const arma::mat &F, const arma::vec &cvec, const std::vector<int> &group,
                                              const arma::umat &P, const arma::vec &grid, int n_cores);
}

#endif
