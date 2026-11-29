#include "cacoa/sample_distances.hpp"

#include <cmath>
#include <limits>
#include <vector>

#include "parallel.h"

namespace cacoa {

arma::mat sampleDistances(const DenseView &M, SampleDist dist, bool center, int n_cores) {
  const int n = M.nrow, g = M.ncol;
  arma::mat D(n, n, arma::fill::zeros);
  if (n < 2) return D;
  // rows contiguous: X(i, k) = row i, gene k
  std::vector<double> X((size_t)n * g);
  for (int k = 0; k < g; ++k) for (int i = 0; i < n; ++i) X[(size_t)i * g + k] = M(i, k);
  if (dist == SampleDist::cor) {
    if (center) {
      for (int k = 0; k < g; ++k) { double s = 0; for (int i = 0; i < n; ++i) s += M(i, k); const double mu = s / n; for (int i = 0; i < n; ++i) X[(size_t)i * g + k] -= mu; }
    }
    std::vector<double> nrm(n);
    for (int i = 0; i < n; ++i) { double s = 0; const double* xi = &X[(size_t)i * g]; for (int k = 0; k < g; ++k) s += xi[k] * xi[k]; nrm[i] = std::sqrt(s); }
    for (int i = 0; i < n; ++i) { const double* xi = &X[(size_t)i * g]; double* ui = &X[(size_t)i * g];
      if (nrm[i] < 1e-12) { for (int k = 0; k < g; ++k) ui[k] = std::numeric_limits<double>::quiet_NaN(); } else { for (int k = 0; k < g; ++k) ui[k] = xi[k] / nrm[i]; } }
    parallelFor(0, n, [&](int i) {
      const double* ui = &X[(size_t)i * g];
      for (int j = 0; j < i; ++j) {
        const double* uj = &X[(size_t)j * g]; double s = 0; for (int k = 0; k < g; ++k) s += ui[k] * uj[k];
        double d = 1.0 - s; if (d < 0 && d > -1e-12) d = 0; D(i, j) = d; D(j, i) = d;
      }
    }, n_cores);
    for (int i = 0; i < n; ++i) D(i, i) = 0;   // as R: the diagonal set to 0 after the product (a NaN row stays NaN off the diagonal)
  } else {
    parallelFor(0, n, [&](int i) {
      const double* xi = &X[(size_t)i * g];
      for (int j = 0; j < i; ++j) {
        const double* xj = &X[(size_t)j * g]; double s = 0;
        if (dist == SampleDist::l2) { for (int k = 0; k < g; ++k) { const double d = xi[k] - xj[k]; s += d * d; } s = std::sqrt(s); }
        else { for (int k = 0; k < g; ++k) s += std::fabs(xi[k] - xj[k]); }
        D(i, j) = s; D(j, i) = s;
      }
    }, n_cores);
  }
  return D;
}

}  // namespace cacoa
