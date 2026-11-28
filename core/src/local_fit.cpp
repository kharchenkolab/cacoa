#include "cacoa/local_fit.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "cacoa/arma.hpp"
#include "cacoa/types.hpp"

namespace cacoa {

std::vector<double> localQuadraticFit(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &w,
                                      double span, const std::vector<double> &xout) {
  const int n = (int)x.size();
  require(n >= 3, "localQuadraticFit needs at least three points");
  require((int)y.size() == n && (int)w.size() == n, "x, y and w must have the same length");
  require(span > 0 && span <= 1, "span must be in (0, 1]");
  for (int i = 0; i < n; ++i) require(std::isfinite(x[i]) && std::isfinite(y[i]) && std::isfinite(w[i]) && w[i] >= 0, "x, y and w must be finite, w >= 0");
  const int q = std::max(1, std::min(n, (int)std::floor(n * span + 1e-5)));
  std::vector<double> out(xout.size(), 0.0), d(n);
  std::vector<int> ord(n);
  for (size_t k = 0; k < xout.size(); ++k) {
    const double x0 = xout[k];
    for (int i = 0; i < n; ++i) d[i] = std::fabs(x[i] - x0);
    std::iota(ord.begin(), ord.end(), 0);
    std::nth_element(ord.begin(), ord.begin() + (q - 1), ord.end(), [&](int a, int b) { return d[a] < d[b]; });
    const double h = d[ord[q - 1]];
    arma::mat A(n, 3, arma::fill::zeros); arma::vec b(n, arma::fill::zeros); int used = 0;
    for (int i = 0; i < n; ++i) {
      double tw;
      if (h > 0) {
        if (d[i] >= h) continue;
        const double r = d[i] / h, t = 1 - r * r * r; tw = w[i] * t * t * t;
      } else {                       // every neighbour at x0: a weighted mean
        if (d[i] > 0) continue;
        tw = w[i];
      }
      if (!(tw > 0)) continue;
      const double s = std::sqrt(tw), dx = x[i] - x0;
      A(used, 0) = s; A(used, 1) = s * dx; A(used, 2) = s * dx * dx; b(used) = s * y[i]; ++used;
    }
    if (used == 0) { out[k] = std::numeric_limits<double>::quiet_NaN(); continue; }
    A.resize(used, 3); b.resize(used);
    // columns scaled to unit norm, the solution by a pseudo-inverse with a relative tolerance (as R's local fit): the fitted
    // value is the intercept, the first coefficient
    arma::rowvec sc = arma::sqrt(arma::sum(arma::square(A), 0)); sc.elem(arma::find(sc == 0)).ones();
    arma::mat As = A.each_row() / sc;
    arma::mat U, V; arma::vec sv;
    if (!arma::svd_econ(U, sv, V, As)) fail("localQuadraticFit: SVD failed");
    const double tol = 1e-10 * sv.max();
    arma::vec coef(3, arma::fill::zeros);
    for (arma::uword j = 0; j < sv.n_elem; ++j) if (sv(j) > tol) coef += V.col(j) * (arma::dot(U.col(j), b) / sv(j));
    out[k] = coef(0) / sc(0);
  }
  return out;
}

}  // namespace cacoa
