#include "cacoa/pseudobulk.hpp"

namespace cacoa {

PseudobulkSums pseudobulkSums(const CscView &cm, bool cells_are_rows, const std::vector<int> &sample_of_cell,
                              const std::vector<int> &type_of_cell, int n_samples, int n_types) {
  const int n_cells = cells_are_rows ? cm.nrow : cm.ncol, n_genes = cells_are_rows ? cm.ncol : cm.nrow;
  require((int)sample_of_cell.size() == n_cells && (int)type_of_cell.size() == n_cells, "sample_of_cell and type_of_cell must have one entry per cell");
  for (int c = 0; c < n_cells; ++c) { require(sample_of_cell[c] < n_samples, "sample code out of range"); require(type_of_cell[c] < n_types, "type code out of range"); }
  PseudobulkSums r;
  r.sums.zeros(n_genes, (size_t)n_types * n_samples); r.det_sample.zeros(n_genes, n_samples); r.det_type.zeros(n_genes, n_types);
  r.lib.zeros(n_cells); r.ncells.zeros(n_types, n_samples); r.N.zeros(n_types, n_samples); r.n_sample.zeros(n_samples);
  auto add = [&](int c, int g, double x) {
    const int s = sample_of_cell[c]; if (s < 0) return;
    const int t = type_of_cell[c];
    r.lib[c] += x;
    if (x > 0) r.det_sample(g, s) += 1.0;
    if (t >= 0) { r.sums(g, t + (size_t)s * n_types) += x; if (x > 0) r.det_type(g, t) += 1.0; }
  };
  for (int j = 0; j < cm.ncol; ++j)
    for (int k = cm.indptr[j]; k < cm.indptr[j + 1]; ++k) {
      if (cells_are_rows) add(cm.indices[k], j, cm.values[k]); else add(j, cm.indices[k], cm.values[k]);
    }
  for (int c = 0; c < n_cells; ++c) {
    const int s = sample_of_cell[c]; if (s < 0) continue;
    r.n_sample[s] += 1.0;
    const int t = type_of_cell[c]; if (t >= 0) { r.ncells(t, s) += 1.0; r.N(t, s) += r.lib[c]; }
  }
  return r;
}

} // namespace cacoa
