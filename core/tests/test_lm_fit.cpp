// The linear-model fitter: least squares against the normal equations; the same output at any thread count.
#include <random>

#include "cacoa/lm_fit.hpp"
#include "test_framework.hpp"

TEST_CASE("fitAndRandomize without relabelings equals the normal equations, with a missing value dropped") {
  arma::arma_rng::set_seed(3);
  const int n = 24, p = 3, m = 5;
  arma::mat X = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2), arma::randn<arma::vec>(n));
  arma::mat Y = arma::randn<arma::mat>(n, m); Y(2, 1) = arma::datum::nan;
  arma::vec c = {0, 1, 0};
  cacoa::FitOptions o; o.n_randomizations = 0; o.return_residuals = true;
  const cacoa::FitResult r = cacoa::fitAndRandomize(X, Y, c, nullptr, nullptr, nullptr, nullptr, o);
  REQUIRE_EQ(r.coef.n_rows, (arma::uword)p); REQUIRE_EQ(r.coef.n_cols, (arma::uword)m);
  for (int j = 0; j < m; ++j) {
    arma::uvec keep = arma::find_finite(Y.col(j));
    const arma::vec beta = arma::solve(X.rows(keep), Y.col(j).eval()(keep));
    for (int k = 0; k < p; ++k) REQUIRE_NEAR(r.coef(k, j), beta[k], 1e-10);
    REQUIRE_NEAR(r.effect[j], arma::dot(c, beta), 1e-10);
    REQUIRE_EQ(r.df[j], (int)keep.n_elem - p);
  }
  REQUIRE(r.has_residuals); REQUIRE(std::isnan(r.residuals(2, 1)));
}

TEST_CASE("fitAndRandomize with relabelings: p-values in (0, 1], identical output at 1 and 4 threads") {
  arma::arma_rng::set_seed(4);
  const int n = 20, m = 40, B = 99;
  arma::mat X = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2));
  arma::mat Y = arma::randn<arma::mat>(n, m); arma::vec c = {0, 1};
  arma::umat P(n, B); for (int b = 0; b < B; ++b) P.col(b) = arma::randperm(n);
  cacoa::FitOptions o; o.n_randomizations = B; o.return_sampled_stats = true;
  o.n_cores = 1; const cacoa::FitResult r1 = cacoa::fitAndRandomize(X, Y, c, nullptr, nullptr, &P, nullptr, o);
  o.n_cores = 4; const cacoa::FitResult r4 = cacoa::fitAndRandomize(X, Y, c, nullptr, nullptr, &P, nullptr, o);
  for (int j = 0; j < m; ++j) { REQUIRE(r1.p_value[j] > 0 && r1.p_value[j] <= 1); REQUIRE(r1.p_value[j] == r4.p_value[j]); REQUIRE(r1.stat[j] == r4.stat[j]); }
  REQUIRE(r1.has_sampled_stats); REQUIRE(arma::approx_equal(r1.sampled_stats, r4.sampled_stats, "reldiff", 1e-10));   // blocks of columns differ per thread count: rounding only
  REQUIRE(r1.closed_form);
  o.closed_form = false; o.n_cores = 2; const cacoa::FitResult rg = cacoa::fitAndRandomize(X, Y, c, nullptr, nullptr, &P, nullptr, o);
  REQUIRE(!rg.closed_form);
  for (int j = 0; j < m; ++j) REQUIRE_NEAR(rg.stat[j], r1.stat[j], 1e-9 * (1 + std::fabs(r1.stat[j])));   // the general path agrees with the closed form
  cacoa::FitOptions bad = o; bad.robust = "other";
  REQUIRE_THROWS(cacoa::fitAndRandomize(X, Y, c, nullptr, nullptr, &P, nullptr, bad));
}
