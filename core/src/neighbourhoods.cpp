#include "cacoa/neighbourhoods.hpp"

#include <algorithm>
#include <unordered_map>
#include <vector>

#include "cacoa/eigen_views.hpp"
#include "parallel.h"

namespace cacoa {

IndexLists knnNeighbourhoods(const CscView &adj_view, int k, int n_cores) {
  const int n = adj_view.nrow;
  require(adj_view.ncol == n, "adj must be square");
  require(k >= 2, "k must be at least 2");
  const SparseCols adj = sparseCols(adj_view);
  std::vector<std::vector<int>> nb(n);
  for (int j = 0; j < n; ++j) for (SparseCols::InnerIterator it(adj, j); it; ++it) { if (it.value() != 0.0 && it.row() != j) nb[it.row()].push_back(j); }
  for (int i = 0; i < n; ++i) std::sort(nb[i].begin(), nb[i].end());
  std::vector<std::vector<int>> out(n);
  cacoa::parallelFor(0, n, [&](int i) {
    std::vector<int>& o = out[i]; o.reserve(std::max((size_t)k, nb[i].size() + 1));
    o.push_back(i); o.insert(o.end(), nb[i].begin(), nb[i].end());
    const int need = k - 1 - (int)nb[i].size();
    if (need <= 0) return;
    std::unordered_map<int, int> shared; shared.reserve(nb[i].size() * 16);
    for (int j : nb[i]) for (int l : nb[j]) ++shared[l];
    std::vector<std::pair<int, int>> cand; cand.reserve(shared.size());
    for (auto& kv : shared) { const int l = kv.first; if (l == i || std::binary_search(nb[i].begin(), nb[i].end(), l)) continue; cand.push_back({kv.first, kv.second}); }
    if ((int)cand.size() > need) {
      std::partial_sort(cand.begin(), cand.begin() + need, cand.end(), [](const std::pair<int, int>& a, const std::pair<int, int>& b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
      cand.resize(need);
    } else std::sort(cand.begin(), cand.end(), [](const std::pair<int, int>& a, const std::pair<int, int>& b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
    for (auto& c : cand) o.push_back(c.first);
  }, n_cores, false);
  IndexLists res; res.indices.reserve((size_t)n * k); res.offsets.reserve(n + 1);
  for (int i = 0; i < n; ++i) res.push_back(out[i]);
  return res;
}

void neighbourhoodCounts(const IndexLists &units, const int *sample_of_cell, int n_cells, int n_samples, double *counts) {
  const int m = units.size();
  for (long j = 0; j < (long)m * n_samples; ++j) counts[j] = 0.0;
  for (int i = 0; i < m; ++i) {
    for (const int *v = units.begin(i); v != units.end(i); ++v) {
      require(*v >= 0 && *v < n_cells, "neighbour index outside the cells");
      const int s = sample_of_cell[*v]; if (s < 0 || s >= n_samples) continue;
      counts[i + (long)s * m] += 1.0;
    }
  }
}

} // namespace cacoa
