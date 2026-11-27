// Plain types at the boundary of the cacoa core. The host language (R, Python) owns all memory; the core reads views and
// writes into buffers the host allocates, so that no matrix is copied when crossing the boundary.
#ifndef CACOA_TYPES_HPP
#define CACOA_TYPES_HPP

#include <stdexcept>
#include <string>
#include <vector>

namespace cacoa {

// Errors of the core: invalid input (an argument check failed) or a failure during the computation. The hosts turn them
// into their own errors with the same text.
struct invalid_input : std::invalid_argument { using std::invalid_argument::invalid_argument; };
[[noreturn]] inline void fail(const std::string &msg) { throw invalid_input(msg); }
inline void require(bool cond, const std::string &msg) { if (!cond) fail(msg); }

// Column-compressed sparse matrix, read only: the layout of an R dgCMatrix (slots p, i, x) and of a scipy CSC matrix.
struct CscView {
  int nrow = 0, ncol = 0;
  const int *indptr = nullptr;   // ncol + 1 column starts
  const int *indices = nullptr;  // row index of every stored value
  const double *values = nullptr;
  long nnz() const { return indptr ? (long)indptr[ncol] : 0; }
};

// Dense column-major matrix view (R matrix; numpy Fortran order).
struct DenseView {
  int nrow = 0, ncol = 0;
  const double *data = nullptr;
  double operator()(int i, int j) const { return data[i + (long)j * nrow]; }
};

// Lists of integer indices (neighbour lists, units), as offsets into one index array: list k is
// indices[offsets[k] .. offsets[k + 1]).
struct IndexLists {
  std::vector<int> offsets{0};
  std::vector<int> indices;
  int size() const { return (int)offsets.size() - 1; }
  int length(int k) const { return offsets[k + 1] - offsets[k]; }
  const int *begin(int k) const { return indices.data() + offsets[k]; }
  const int *end(int k) const { return indices.data() + offsets[k + 1]; }
  void push_back(const std::vector<int> &v) { indices.insert(indices.end(), v.begin(), v.end()); offsets.push_back((int)indices.size()); }
};

} // namespace cacoa

#endif
