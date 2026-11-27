#ifndef CACOA_UTILS_HPP
#define CACOA_UTILS_HPP

namespace cacoa {
// Pairwise distance between the columns of an integer matrix (column-major, nrow x ncol): the fraction of rows where the two
// columns differ, over the rows where neither is `na`; 0 when no row can be compared. Writes the symmetric ncol x ncol matrix
// (column-major) into out; the diagonal is 0.
void colwiseBinaryDistance(const int *mat, int nrow, int ncol, int na, double *out);
}

#endif
