#ifndef CACOA_PSEUDOBULK_HPP
#define CACOA_PSEUDOBULK_HPP

#include <vector>

#include "cacoa/arma.hpp"
#include "cacoa/types.hpp"

namespace cacoa {
// One pass over a count matrix for the pseudobulk profiles (R: pseudobulkPerCellType()): per (cell type, sample, gene) the
// summed counts, per (sample, gene) and (cell type, gene) the number of cells with a count > 0, per cell its library size,
// per (cell type, sample) the cell count and the summed library sizes, per sample the number of cells. cm is genes x cells
// (CSC) or cells x genes (CSC, cells_are_rows); sample_of_cell and type_of_cell are 0-based, a negative sample excludes the
// cell, a negative type keeps it for the per-sample quantities only. All values are integer-valued sums, so the result does
// not depend on the order of summation.
struct PseudobulkSums {
  arma::mat sums;        // genes x (n_types * n_samples), column t + s * n_types
  arma::mat det_sample;  // genes x n_samples
  arma::mat det_type;    // genes x n_types
  arma::vec lib;         // cells
  arma::mat ncells, N;   // n_types x n_samples: cells, summed library sizes
  arma::vec n_sample;    // cells per sample
};
PseudobulkSums pseudobulkSums(const CscView &cm, bool cells_are_rows, const std::vector<int> &sample_of_cell,
                              const std::vector<int> &type_of_cell, int n_samples, int n_types);
}

#endif

namespace cacoa {
// A genes x cells column-compressed matrix from a cells x genes one (the transpose), restricted to the given cells (0-based
// rows of cm, in the order of the output columns) and genes (0-based columns of cm in the order of the output rows; -1 for a
// gene absent from cm, which gives an empty row). Row indices of every output column come out sorted. lib: per selected cell
// its summed counts over all genes of cm.
struct SparseTransposed { int nrow = 0, ncol = 0; std::vector<int> indptr, indices; std::vector<double> values; std::vector<double> lib; };
SparseTransposed transposeSubset(const CscView &cm, const std::vector<int> &cells, const std::vector<int> &genes);
}
