#ifndef CACOA_NEIGHBOURHOODS_HPP
#define CACOA_NEIGHBOURHOODS_HPP

#include "cacoa/types.hpp"

namespace cacoa {
// kNN neighbourhood units on the cell graph (R: knnNeighbourhoodMatrix()). For every cell: itself, every graph neighbour
// (never cut to the strongest edges: those are own-arm edges when expression differs between the arms), then, if those are
// fewer than k, two-hop neighbours ranked by the number of shared neighbours (ties by index). `adj` is the symmetric cells x
// cells adjacency (any non-zero = edge; the diagonal is ignored). Returns 0-based index lists, the cell first.
IndexLists knnNeighbourhoods(const CscView &adj, int k, int n_cores);

// Per-sample counts of the cells in each neighbourhood, written into `counts` (lists x n_samples, column-major).
// sample_of_cell: 0-based sample per cell, a negative value for no sample (skipped).
void neighbourhoodCounts(const IndexLists &units, const int *sample_of_cell, int n_cells, int n_samples, double *counts);
}

#endif
