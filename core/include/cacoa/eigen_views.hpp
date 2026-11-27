// Eigen views over the boundary types (header kept apart from types.hpp so that types.hpp needs no Eigen).
#ifndef CACOA_EIGEN_VIEWS_HPP
#define CACOA_EIGEN_VIEWS_HPP

#include <Eigen/Sparse>
#include <Eigen/Dense>

#include "cacoa/types.hpp"

namespace cacoa {
using SparseCols = Eigen::Map<const Eigen::SparseMatrix<double>>;   // column-compressed, no copy
inline SparseCols sparseCols(const CscView &v) { return SparseCols(v.nrow, v.ncol, v.nnz(), v.indptr, v.indices, v.values); }
inline Eigen::Map<const Eigen::MatrixXd> dense(const DenseView &v) { return Eigen::Map<const Eigen::MatrixXd>(v.data, v.nrow, v.ncol); }
}

#endif
