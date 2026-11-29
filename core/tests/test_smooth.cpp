// Chebyshev smoothing against the recurrence written out densely.
#include <random>
#include <vector>

#include "cacoa/smooth.hpp"
#include "test_framework.hpp"
#include <algorithm>
#include <cmath>

TEST_CASE("chebyshevSmooth equals the dense recurrence, at 1 and 4 threads") {
  // a path graph Laplacian on n vertices, CSC
  const int n = 30, p = 3; std::vector<int> indptr(n + 1, 0), indices; std::vector<double> values;
  for (int j = 0; j < n; ++j) {
    if (j > 0) { indices.push_back(j - 1); values.push_back(-1); }
    indices.push_back(j); values.push_back(j == 0 || j == n - 1 ? 1 : 2);
    if (j < n - 1) { indices.push_back(j + 1); values.push_back(-1); }
    indptr[j + 1] = (int)indices.size();
  }
  cacoa::CscView lap; lap.nrow = lap.ncol = n; lap.indptr = indptr.data(); lap.indices = indices.data(); lap.values = values.data();
  std::mt19937 g(1); std::normal_distribution<double> nd(0, 1);
  std::vector<double> X((size_t)n * p); for (double& v : X) v = nd(g);
  const double l_max = 4.0, sc = 2.0 / l_max; const std::vector<double> co = {1.2, -0.7, 0.3, -0.05};
  // dense: L' = sc L; T0 = X, T1 = L'X - X, T_k = 2(L'T_{k-1} - T_{k-1}) - T_{k-2}; r = 0.5 c0 T0 + sum c_k T_k; two steps
  auto lprod = [&](const std::vector<double>& A) { std::vector<double> out((size_t)n * p, 0.0);
    for (int j = 0; j < n; ++j) for (int t = indptr[j]; t < indptr[j + 1]; ++t) for (int c = 0; c < p; ++c) out[indices[t] + (size_t)c * n] += sc * values[t] * A[j + (size_t)c * n]; return out; };
  std::vector<double> Xs = X;
  for (int s = 0; s < 2; ++s) {
    std::vector<double> T0 = Xs, T1 = lprod(Xs); for (size_t i = 0; i < T1.size(); ++i) T1[i] -= Xs[i];
    std::vector<double> r(T0.size()); for (size_t i = 0; i < r.size(); ++i) r[i] = 0.5 * co[0] * T0[i] + co[1] * T1[i];
    std::vector<double> prev = T0, cur = T1;
    for (size_t k = 2; k < co.size(); ++k) { std::vector<double> nw = lprod(cur); for (size_t i = 0; i < nw.size(); ++i) nw[i] = 2 * (nw[i] - cur[i]) - prev[i]; for (size_t i = 0; i < r.size(); ++i) r[i] += co[k] * nw[i]; prev = cur; cur = nw; }
    Xs = r;
  }
  for (int n_cores : {1, 4}) {
    std::vector<double> out((size_t)n * p, 0.0);
    cacoa::chebyshevSmooth(lap, cacoa::DenseView{n, p, X.data()}, l_max, co.data(), (int)co.size(), 2, n_cores, out.data());
    for (size_t i = 0; i < out.size(); ++i) REQUIRE_NEAR(out[i], Xs[i], 1e-12);
  }
  REQUIRE_THROWS(cacoa::chebyshevSmooth(lap, cacoa::DenseView{n, p, X.data()}, l_max, co.data(), 1, 1, 1, X.data()));
}

TEST_CASE("chebyshevSmooth with heat-kernel coefficients: the tail truncation changes nothing beyond rounding, and trailing zero coefficients nothing at all") {
  const int n = 40, p = 2; std::vector<int> indptr(n + 1, 0), indices; std::vector<double> values;
  for (int j = 0; j < n; ++j) {   // a ring graph Laplacian
    const int l = (j + n - 1) % n, r = (j + 1) % n;
    std::vector<std::pair<int, double>> col = {{l, -1.0}, {j, 2.0}, {r, -1.0}}; std::sort(col.begin(), col.end());
    for (auto& e : col) { indices.push_back(e.first); values.push_back(e.second); }
    indptr[j + 1] = (int)indices.size();
  }
  cacoa::CscView lap; lap.nrow = lap.ncol = n; lap.indptr = indptr.data(); lap.indices = indices.data(); lap.values = values.data();
  std::mt19937 g(2); std::normal_distribution<double> nd(0, 1);
  std::vector<double> X((size_t)n * p); for (double& v : X) v = nd(g);
  const double l_max = 4.0, sc = 2.0 / l_max, beta = 20.0; const int m = 51;
  std::vector<double> co(m);   // R's chebyshevCoefficients(function(x) exp(-beta * x / l.max), l.max, 50)
  { const int nn = m; const double a = l_max / 2; for (int i = 0; i < m; ++i) { double s = 0; for (int t = 0; t < nn; ++t) { double x = std::cos(M_PI * (t + 0.5) / nn); s += std::exp(-beta * (a * (x + 1)) / l_max) * std::cos(M_PI * i * (t + 0.5) / nn); } co[i] = 2.0 / nn * s; } }
  auto lprod = [&](const std::vector<double>& A) { std::vector<double> out((size_t)n * p, 0.0);
    for (int j = 0; j < n; ++j) for (int t = indptr[j]; t < indptr[j + 1]; ++t) for (int c = 0; c < p; ++c) out[indices[t] + (size_t)c * n] += sc * values[t] * A[j + (size_t)c * n]; return out; };
  std::vector<double> T0 = X, T1 = lprod(X); for (size_t i = 0; i < T1.size(); ++i) T1[i] -= X[i];
  std::vector<double> ref(T0.size()); for (size_t i = 0; i < ref.size(); ++i) ref[i] = 0.5 * co[0] * T0[i] + co[1] * T1[i];
  std::vector<double> prev = T0, cur = T1;
  for (int k = 2; k < m; ++k) { std::vector<double> nw = lprod(cur); for (size_t i = 0; i < nw.size(); ++i) nw[i] = 2 * (nw[i] - cur[i]) - prev[i]; for (size_t i = 0; i < ref.size(); ++i) ref[i] += co[k] * nw[i]; prev = cur; cur = nw; }
  std::vector<double> out((size_t)n * p, 0.0), out2((size_t)n * p, 0.0);
  for (int n_cores : {1, 4}) {
    cacoa::chebyshevSmooth(lap, cacoa::DenseView{n, p, X.data()}, l_max, co.data(), m, 1, n_cores, out.data());
    double amax = 0; for (double v : ref) amax = std::max(amax, std::fabs(v));
    for (size_t i = 0; i < out.size(); ++i) REQUIRE_NEAR(out[i], ref[i], 1e-13 * amax);
  }
  std::vector<double> co2 = co; co2.resize(m + 30, 0.0);
  cacoa::chebyshevSmooth(lap, cacoa::DenseView{n, p, X.data()}, l_max, co2.data(), (int)co2.size(), 1, 2, out2.data());
  for (size_t i = 0; i < out.size(); ++i) REQUIRE(out[i] == out2[i]);
}
