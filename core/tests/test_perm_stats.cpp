// Permutation statistics of the pairwise-effects engine: the identity relabeling reproduces the observed statistic.
#include <random>

#include "cacoa/perm_stats.hpp"
#include "test_framework.hpp"

namespace {
struct Design { arma::mat X, G, H, A; arma::vec a, cvec; double cXc; int q; };
Design make(int n, unsigned seed) {
  arma::arma_rng::set_seed(seed);
  Design d; d.X = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2), arma::randn<arma::vec>(n));
  arma::mat D = arma::randn<arma::mat>(n, 6); arma::mat S = D * D.t(); arma::mat C = arma::eye(n, n) - arma::ones(n, n) / n;
  d.G = C * S * C;                                    // a Gower-centred matrix
  const arma::mat XtXi = arma::pinv(d.X.t() * d.X); d.A = XtXi * d.X.t(); d.H = d.X * d.A;
  d.cvec = {0, 1, 0}; d.a = d.X * XtXi * d.cvec; d.cXc = arma::as_scalar(d.cvec.t() * XtXi * d.cvec); d.q = (int)d.X.n_cols;
  return d;
}
}

TEST_CASE("permuted_contrast_F under the identity relabeling equals the observed pivotal F") {
  const int n = 16; Design d = make(n, 11);
  arma::imat P(n, 3); for (int b = 0; b < 3; ++b) P.col(b) = arma::regspace<arma::ivec>(1, n);   // 1-based identity
  const arma::vec F = cacoa::permuted_contrast_F(d.G, d.a, d.H, d.cXc, d.q, P);
  const double num = arma::as_scalar(d.a.t() * d.G * d.a) / d.cXc;
  const double den = (arma::trace(d.G) - arma::accu(d.H % d.G)) / (n - d.q);
  REQUIRE_EQ(F.n_elem, 3u);
  for (int b = 0; b < 3; ++b) REQUIRE_NEAR(F[b], num / den, 1e-10 * std::fabs(num / den));
  REQUIRE_THROWS(cacoa::permuted_contrast_F(d.G, d.a.head(n - 1), d.H, d.cXc, d.q, P));
}

TEST_CASE("permuted_contrast_stats: a relabeling that only reorders the samples with equal design rows gives the same F") {
  const int n = 16; Design d = make(n, 12);
  arma::imat P(n, 2); P.col(0) = arma::regspace<arma::ivec>(1, n);
  arma::uvec perm = arma::randperm(n); P.col(1) = arma::conv_to<arma::ivec>::from(perm) + 1;
  arma::mat Z = arma::join_rows(arma::ones<arma::vec>(n), arma::conv_to<arma::vec>::from(arma::regspace(0, n - 1) >= n / 2));
  arma::vec znum = {1, 1}, zden = {1, 0};
  const arma::mat st = cacoa::permuted_contrast_stats(d.G, d.X, Z, d.A, d.H, d.a, d.cvec, d.cXc, d.q, znum, zden, P, arma::uvec(), true, true);
  const arma::vec F = cacoa::permuted_contrast_F(d.G, d.a, d.H, d.cXc, d.q, P);
  REQUIRE_EQ(st.n_rows, 2u);
  for (int b = 0; b < 2; ++b) REQUIRE_NEAR(st(b, 0), F[b], 1e-10 * std::fabs(F[b]));
  REQUIRE(st.is_finite());
}
