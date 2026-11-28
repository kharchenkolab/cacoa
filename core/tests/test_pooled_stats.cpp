// Pooled permutation summaries against their definitions written out plainly.
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

#include "cacoa/pooled_stats.hpp"
#include "test_framework.hpp"

namespace {
// scanCallCounts() by definition: per row the values in decreasing order, the pool count strictly below each, the row's own
// count at or above each; fdr = (Nn - cnt - R) / B / R; the number called is R at the last position with fdr < alpha.
std::vector<int> plain_counts(const std::vector<double>& S, int nr, int N, double alpha) {
  const int B = nr - 1; const double Nn = (double)nr * N;
  std::vector<double> pool(S); std::sort(pool.begin(), pool.end());
  std::vector<int> out(nr, 0);
  for (int r = 0; r < nr; ++r) {
    std::vector<double> m; for (int c = 0; c < N; ++c) { const double x = S[r + (size_t)c * nr]; if (std::isfinite(x)) m.push_back(x); }
    std::sort(m.begin(), m.end(), std::greater<double>());
    int called = 0;
    for (size_t i = 0; i < m.size(); ++i) {
      size_t R = 0; for (double v : m) if (v >= m[i]) ++R;
      const double cnt = std::lower_bound(pool.begin(), pool.end(), m[i]) - pool.begin();
      const double fdr = (Nn - cnt - (double)R) / B / (double)R;
      if (fdr < alpha) called = (int)R;
    }
    out[r] = called;
  }
  return out;
}
}

TEST_CASE("scanCallCounts equals the plain definition, with ties and non-finite values, at 1 and 4 threads") {
  std::mt19937 g(5); std::normal_distribution<double> nd(0, 1);
  const int nr = 21, N = 300;
  std::vector<double> S((size_t)nr * N);
  for (double& v : S) v = std::round(nd(g) * 4) / 4;          // many ties
  for (int c = 0; c < 10; ++c) S[0 + (size_t)c * nr] += 8.0;  // observed signal in ten data sets, above every other value
  S[5] = -std::numeric_limits<double>::infinity(); S[(size_t)7 * nr + 2] = -std::numeric_limits<double>::infinity();
  const std::vector<int> ref = plain_counts(S, nr, N, 0.1);
  for (int n_cores : {1, 4}) {
    const std::vector<int> got = cacoa::scanCallCounts(S.data(), nr, N, 0.1, n_cores);
    REQUIRE_EQ(got.size(), ref.size());
    for (size_t i = 0; i < ref.size(); ++i) REQUIRE_EQ(got[i], ref[i]);
  }
  REQUIRE(ref[0] >= 10);
}

TEST_CASE("pooledScanStep and pooledMinCounts match plain counting") {
  std::mt19937 g(9); std::normal_distribution<double> nd(0, 1);
  const int B = 15, N = 40; std::vector<double> sp((size_t)B * N), s_obs(N);
  for (double& v : sp) v = nd(g); for (double& v : s_obs) v = nd(g) + 0.5;
  std::vector<double> pp((size_t)B * N), p(N), ge(N);
  cacoa::pooledScanStep(s_obs.data(), sp.data(), B, N, 1, 2, pp.data(), p.data(), ge.data());   // tail 1: |x|
  const double Nn = (double)B * N;
  for (int i = 0; i < N; ++i) {
    double cnt = 0; for (double v : sp) if (std::fabs(v) >= std::fabs(s_obs[i])) ++cnt;
    REQUIRE_NEAR(ge[i], cnt, 0); REQUIRE_NEAR(p[i], (cnt + 1) / (Nn + 1), 1e-15);
  }
  for (size_t j = 0; j < sp.size(); ++j) { double cnt = 0; for (double v : sp) if (std::fabs(v) >= std::fabs(sp[j])) ++cnt; REQUIRE_NEAR(pp[j], (cnt + 1) / (Nn + 1), 1e-15); }
  std::vector<double> cnt(N), R(N);
  const double M = cacoa::pooledMinCounts(s_obs.data(), N, sp.data(), (long)sp.size(), 2, cnt.data(), R.data());
  REQUIRE_NEAR(M, Nn, 0);
  for (int i = 0; i < N; ++i) {
    double c = 0, r = 0; for (double v : sp) if (v <= s_obs[i]) ++c; for (double v : s_obs) if (v <= s_obs[i]) ++r;
    REQUIRE_NEAR(cnt[i], c, 0); REQUIRE_NEAR(R[i], r, 0);
  }
}
