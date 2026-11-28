// The random-intercept contrast: with theta fixed at 0 it is the least-squares contrast; identity relabelings give the
// observed values back; the same output at any thread count.
#include <vector>

#include "cacoa/random_intercept.hpp"
#include "test_framework.hpp"

TEST_CASE("randomInterceptContrast with grid {0} equals least squares; identity relabelings reproduce the observed estimate") {
  arma::arma_rng::set_seed(17);
  const int n = 15, m = 3, B = 4;
  arma::mat F = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2), arma::randn<arma::vec>(n));
  arma::vec c = {0, 1, 0}; arma::mat Y = arma::randn<arma::mat>(n, m);
  std::vector<int> group(n); for (int i = 0; i < n; ++i) group[i] = i % 5;
  arma::umat P(n, B); for (int b = 0; b < B; ++b) P.col(b) = arma::regspace<arma::uvec>(0, n - 1);
  const arma::vec grid0 = {0.0};
  const cacoa::RandomInterceptResult r = cacoa::randomInterceptContrast(Y, F, c, group, P, grid0, 2);
  REQUIRE_EQ(r.df, n - 3);
  const arma::mat XtXi = arma::inv_sympd(F.t() * F);
  for (int j = 0; j < m; ++j) {
    const arma::vec beta = XtXi * F.t() * Y.col(j); const arma::vec res = Y.col(j) - F * beta;
    const double est = arma::dot(c, beta), se = std::sqrt(arma::as_scalar(c.t() * XtXi * c) * arma::dot(res, res) / (n - 3));
    REQUIRE_NEAR(r.est[j], est, 1e-10); REQUIRE_NEAR(r.se[j], se, 1e-10); REQUIRE_NEAR(r.theta[j], 0.0, 0.0);
    for (int b = 0; b < B; ++b) { REQUIRE_NEAR(r.est_perm(j, b), est, 1e-10); REQUIRE_NEAR(r.t_perm(j, b), est / se, 1e-10); }
  }
}

TEST_CASE("randomInterceptContrast: REML over a grid picks a positive ratio for grouped data, identical at 1 and 4 threads") {
  arma::arma_rng::set_seed(18);
  const int n = 20, m = 2, B = 9;
  arma::mat F = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2));
  arma::vec c = {0, 1}; std::vector<int> group(n); arma::vec u = 3 * arma::randn<arma::vec>(5);
  arma::mat Y = arma::randn<arma::mat>(n, m); for (int i = 0; i < n; ++i) { group[i] = i % 5; Y.row(i) += u[group[i]]; }
  arma::umat P(n, B); for (int b = 0; b < B; ++b) P.col(b) = arma::randperm(n);
  arma::vec grid(26); grid[0] = 0; for (int t = 1; t < 26; ++t) grid[t] = std::pow(10.0, -2.0 + 4.0 * (t - 1) / 24.0);
  const cacoa::RandomInterceptResult r1 = cacoa::randomInterceptContrast(Y, F, c, group, P, grid, 1);
  const cacoa::RandomInterceptResult r4 = cacoa::randomInterceptContrast(Y, F, c, group, P, grid, 4);
  for (int j = 0; j < m; ++j) { REQUIRE(r1.theta[j] > 0); REQUIRE(r1.se[j] > 0); REQUIRE(r1.theta[j] == r4.theta[j]); REQUIRE(r1.est[j] == r4.est[j]); }
  REQUIRE(arma::approx_equal(r1.t_perm, r4.t_perm, "absdiff", 0.0));
  REQUIRE_THROWS(cacoa::randomInterceptContrast(Y, F, c, std::vector<int>(n - 1, 0), P, grid, 1));
}
