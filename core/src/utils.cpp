#include "cacoa/utils.hpp"

namespace cacoa {

void colwiseBinaryDistance(const int *mat, int nrow, int ncol, int na, double *out) {
  for (long j = 0; j < (long)ncol * ncol; ++j) out[j] = 0.0;
  for (int c1 = 0; c1 < ncol; ++c1) {
    const int *x1 = mat + (long)c1 * nrow;
    for (int c2 = c1 + 1; c2 < ncol; ++c2) {
      const int *x2 = mat + (long)c2 * nrow;
      double n_comp = 0, n_eq = 0;
      for (int r = 0; r < nrow; ++r) {
        const int v1 = x1[r], v2 = x2[r];
        if (v1 == na || v2 == na) continue;
        n_eq += (v1 == v2);
        n_comp++;
      }
      if (n_comp < 0.1) n_comp = 1;
      out[c1 + (long)c2 * ncol] = out[c2 + (long)c1 * ncol] = 1 - n_eq / n_comp;
    }
  }
}

} // namespace cacoa
