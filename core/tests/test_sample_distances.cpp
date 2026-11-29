// Sample distances against the plain formulas (R: sampleDistanceMatrices()).
#include <cmath>
#include <random>
#include <vector>

#include "cacoa/sample_distances.hpp"
#include "test_framework.hpp"

TEST_CASE("sampleDistances: correlation, l2 and l1 equal the plain formulas; a constant row gives NaN; thread counts agree") {
  const int n = 7, g = 25; std::vector<double> M((size_t)n * g);
  std::mt19937 rng(3); std::normal_distribution<double> nd(0, 1);
  for (double& v : M) v = nd(rng);
  for (int k = 0; k < g; ++k) M[6 + (size_t)k * n] = 0.0;   // a zero profile: norm 0 without centering (after centering it is minus the column means)
  cacoa::DenseView V{n, g, M.data()};
  auto at = [&](int i, int k) { return M[i + (size_t)k * n]; };
  arma::mat Dc = cacoa::sampleDistances(V, cacoa::SampleDist::cor, true, 1);
  arma::mat D2 = cacoa::sampleDistances(V, cacoa::SampleDist::l2, false, 1);
  arma::mat D1 = cacoa::sampleDistances(V, cacoa::SampleDist::l1, false, 1);
  std::vector<double> mu(g, 0.0); for (int k = 0; k < g; ++k) { for (int i = 0; i < n; ++i) mu[k] += at(i, k); mu[k] /= n; }
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
    double sij = 0, sii = 0, sjj = 0, e2 = 0, e1 = 0;
    for (int k = 0; k < g; ++k) { const double a = at(i, k) - mu[k], b = at(j, k) - mu[k]; sij += a * b; sii += a * a; sjj += b * b; e2 += (at(i, k) - at(j, k)) * (at(i, k) - at(j, k)); e1 += std::fabs(at(i, k) - at(j, k)); }
    const double cor = i == j ? 0.0 : 1 - sij / std::sqrt(sii * sjj);
    REQUIRE_NEAR(Dc(i, j), cor, 1e-12); REQUIRE_NEAR(D2(i, j), std::sqrt(e2), 1e-12); REQUIRE_NEAR(D1(i, j), e1, 1e-12);
  }
  REQUIRE(Dc(6, 6) == 0.0); REQUIRE(D2(6, 6) == 0.0); REQUIRE(D1(0, 0) == 0.0);
  arma::mat Dc4 = cacoa::sampleDistances(V, cacoa::SampleDist::cor, true, 4), Du = cacoa::sampleDistances(V, cacoa::SampleDist::cor, false, 2);
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { REQUIRE(Dc4(i, j) == Dc(i, j)); REQUIRE(Du(i, j) >= 0.0 || std::isnan(Du(i, j))); }
  REQUIRE(std::isnan(Du(6, 0))); REQUIRE(std::isnan(Du(0, 6))); REQUIRE(Du(6, 6) == 0.0);   // the zero row: no norm without centering
  REQUIRE(cacoa::sampleDistances(cacoa::DenseView{1, g, M.data()}, cacoa::SampleDist::cor, true, 1).n_rows == 1);
}
