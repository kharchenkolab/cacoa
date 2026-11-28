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

namespace cacoa {

SparseTransposed transposeSubset(const CscView &cm, const std::vector<int> &cells, const std::vector<int> &genes) {
  SparseTransposed out; out.nrow = (int)genes.size(); out.ncol = (int)cells.size();
  std::vector<int> pos(cm.nrow, -1);
  for (size_t c = 0; c < cells.size(); ++c) { require(cells[c] >= 0 && cells[c] < cm.nrow, "cell index outside the matrix"); require(pos[cells[c]] < 0, "duplicate cell"); pos[cells[c]] = (int)c; }
  for (int g : genes) require(g < cm.ncol, "gene index outside the matrix");
  out.lib.assign(cells.size(), 0.0);
  for (int j = 0; j < cm.ncol; ++j) for (int k = cm.indptr[j]; k < cm.indptr[j + 1]; ++k) { const int p = pos[cm.indices[k]]; if (p >= 0) out.lib[p] += cm.values[k]; }
  std::vector<int> count(cells.size(), 0);
  for (int g : genes) { if (g < 0) continue; for (int k = cm.indptr[g]; k < cm.indptr[g + 1]; ++k) { const int p = pos[cm.indices[k]]; if (p >= 0) ++count[p]; } }
  out.indptr.assign(cells.size() + 1, 0);
  for (size_t c = 0; c < cells.size(); ++c) out.indptr[c + 1] = out.indptr[c] + count[c];
  out.indices.resize(out.indptr.back()); out.values.resize(out.indptr.back());
  std::vector<int> fill(out.indptr.begin(), out.indptr.end() - 1);
  for (size_t r = 0; r < genes.size(); ++r) {   // rows in increasing order: every column's indices come out sorted
    const int g = genes[r]; if (g < 0) continue;
    for (int k = cm.indptr[g]; k < cm.indptr[g + 1]; ++k) { const int p = pos[cm.indices[k]]; if (p < 0) continue; out.indices[fill[p]] = (int)r; out.values[fill[p]] = cm.values[k]; ++fill[p]; }
  }
  return out;
}

} // namespace cacoa
