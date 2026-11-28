// kNN units on a small ring graph, and the per-sample counts.
#include <vector>

#include "cacoa/neighbourhoods.hpp"
#include "test_framework.hpp"

namespace {
// ring of n cells: i ~ i-1, i+1
struct Ring { std::vector<int> indptr, indices; std::vector<double> values; cacoa::CscView view(int n) {
  indptr.assign(n + 1, 0); indices.clear(); values.clear();
  for (int j = 0; j < n; ++j) { int a = (j + n - 1) % n, b = (j + 1) % n; if (a > b) std::swap(a, b); indices.push_back(a); indices.push_back(b); values.push_back(1); values.push_back(1); indptr[j + 1] = (int)indices.size(); }
  cacoa::CscView v; v.nrow = v.ncol = n; v.indptr = indptr.data(); v.indices = indices.data(); v.values = values.data(); return v; } };
}

TEST_CASE("knnNeighbourhoods: the cell, its graph neighbours, then two-hop neighbours up to k") {
  Ring ring; const int n = 12; const cacoa::CscView adj = ring.view(n);
  const cacoa::IndexLists u3 = cacoa::knnNeighbourhoods(adj, 3, 2);
  REQUIRE_EQ(u3.size(), n);
  for (int i = 0; i < n; ++i) { REQUIRE_EQ(u3.length(i), 3); REQUIRE_EQ(*u3.begin(i), i); }   // self + the two neighbours
  const cacoa::IndexLists u5 = cacoa::knnNeighbourhoods(adj, 5, 1);
  for (int i = 0; i < n; ++i) {
    REQUIRE_EQ(u5.length(i), 5);
    std::vector<int> ids(u5.begin(i), u5.end(i));
    REQUIRE_EQ(ids[0], i);
    for (int t = 3; t < 5; ++t) { const int d = std::min((ids[t] - i + n) % n, (i - ids[t] + n) % n); REQUIRE_EQ(d, 2); }   // two-hop
  }
  REQUIRE_THROWS(cacoa::knnNeighbourhoods(adj, 1, 1));
}

TEST_CASE("neighbourhoodCounts counts cells per sample and skips cells without a sample") {
  cacoa::IndexLists units; units.push_back({0, 1, 2}); units.push_back({2, 3});
  const int sample_of_cell[] = {0, 0, 1, -1};
  std::vector<double> counts(2 * 2, -1);
  cacoa::neighbourhoodCounts(units, sample_of_cell, 4, 2, counts.data());
  REQUIRE_NEAR(counts[0], 2, 0); REQUIRE_NEAR(counts[0 + 2], 1, 0);   // unit 0: samples 0, 1
  REQUIRE_NEAR(counts[1], 0, 0); REQUIRE_NEAR(counts[1 + 2], 1, 0);   // unit 1
  cacoa::IndexLists bad; bad.push_back({7});
  REQUIRE_THROWS(cacoa::neighbourhoodCounts(bad, sample_of_cell, 4, 2, counts.data()));
}
