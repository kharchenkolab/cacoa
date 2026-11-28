#include "cacoa/lowess.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "cacoa/types.hpp"

namespace cacoa {
namespace {
inline double fsquare(double v) { return v * v; }
inline double fcube(double v) { return v * v * v; }

// the local linear fit at xs from the points nleft..nright (1-based, x sorted); w is scratch, rw the robustness weights
void lowest(const double *x, const double *y, int n, double xs, double &ys, int nleft, int nright, double *w, bool userw, const double *rw, bool &ok) {
  const double range = x[n] - x[1];
  const double h = std::max(xs - x[nleft], x[nright] - xs), h9 = 0.999 * h, h1 = 0.001 * h;
  double a = 0.0; int j = nleft;
  while (j <= n) {
    w[j] = 0.0;
    const double r = std::fabs(x[j] - xs);
    if (r <= h9) {
      if (r <= h1) w[j] = 1.0; else w[j] = fcube(1.0 - fcube(r / h));
      if (userw) w[j] *= rw[j];
      a += w[j];
    } else if (x[j] > xs) break;
    ++j;
  }
  const int nrt = j - 1;
  if (a <= 0.0) { ok = false; return; }
  ok = true;
  for (j = nleft; j <= nrt; ++j) w[j] /= a;
  if (h > 0.0) {
    a = 0.0;
    for (j = nleft; j <= nrt; ++j) a += w[j] * x[j];
    double b = xs - a, c = 0.0;
    for (j = nleft; j <= nrt; ++j) c += w[j] * (x[j] - a) * (x[j] - a);
    if (std::sqrt(c) > 0.001 * range) {
      b /= c;
      for (j = nleft; j <= nrt; ++j) w[j] *= (b * (x[j] - a) + 1.0);
    }
  }
  ys = 0.0;
  for (j = nleft; j <= nrt; ++j) ys += w[j] * y[j];
}

// R's clowess on sorted x (1-based arrays of length n + 1; element 0 unused); ys receives the fit, rw and res are scratch
void clowess(const double *x, const double *y, int n, double f, int nsteps, double delta, double *ys, double *rw, double *res) {
  if (n < 2) { ys[1] = y[1]; return; }
  const int ns = std::max(2, std::min(n, (int)(f * n + 1e-7)));
  std::vector<double> w(n + 1, 0.0);
  int iter = 1;
  while (iter <= nsteps + 1) {
    int nleft = 1, nright = ns, last = 0, i = 1;
    for (;;) {
      if (nright < n) {
        const double d1 = x[i] - x[nleft], d2 = x[nright + 1] - x[i];
        if (d1 > d2) { ++nleft; ++nright; continue; }
      }
      bool ok;
      lowest(x, y, n, x[i], ys[i], nleft, nright, w.data(), iter > 1, rw, ok);
      if (!ok) ys[i] = y[i];
      if (last < i - 1) {
        const double denom = x[i] - x[last];
        for (int j = last + 1; j < i; ++j) { const double alpha = (x[j] - x[last]) / denom; ys[j] = alpha * ys[i] + (1.0 - alpha) * ys[last]; }
      }
      last = i;
      const double cut = x[last] + delta;
      for (i = last + 1; i <= n; ++i) {
        if (x[i] > cut) break;
        if (x[i] == x[last]) { ys[i] = ys[last]; last = i; }
      }
      i = std::max(last + 1, i - 1);
      if (last >= n) break;
    }
    for (int k = 1; k <= n; ++k) res[k] = y[k] - ys[k];
    double sc = 0.0;
    for (int k = 1; k <= n; ++k) sc += std::fabs(res[k]);
    sc /= n;
    if (iter > nsteps) break;
    for (int k = 1; k <= n; ++k) rw[k] = std::fabs(res[k]);
    const int m1 = n / 2;   // 0-based positions into rw[1..n]
    std::vector<double> srt(rw + 1, rw + n + 1);
    std::nth_element(srt.begin(), srt.begin() + m1, srt.end());
    double cmad;
    if (n % 2 == 0) {
      const int m2 = n - m1 - 1; const double v1 = srt[m1];
      std::nth_element(srt.begin(), srt.begin() + m2, srt.end());
      cmad = 3.0 * (v1 + srt[m2]);
    } else cmad = 6.0 * srt[m1];
    if (cmad < 1e-7 * sc) break;
    const double c9 = 0.999 * cmad, c1 = 0.001 * cmad;
    for (int k = 1; k <= n; ++k) {
      const double r = std::fabs(res[k]);
      if (r <= c1) rw[k] = 1.0; else if (r <= c9) rw[k] = fsquare(1.0 - fsquare(r / cmad)); else rw[k] = 0.0;
    }
    ++iter;
  }
}
}  // namespace

std::vector<double> lowess(const std::vector<double> &x, const std::vector<double> &y, double f, int iter, double delta) {
  const int n = (int)x.size();
  require(n >= 1 && (int)y.size() == n, "lowess: x and y must have the same positive length");
  require(f > 0 && iter >= 0, "lowess: f must be positive and iter non-negative");
  for (int i = 0; i < n; ++i) require(std::isfinite(x[i]) && std::isfinite(y[i]), "lowess: x and y must be finite");
  std::vector<int> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return x[a] < x[b]; });
  std::vector<double> xs(n + 1), ys_(n + 1), fit(n + 1, 0.0), rw(n + 1, 0.0), res(n + 1, 0.0);
  for (int i = 0; i < n; ++i) { xs[i + 1] = x[ord[i]]; ys_[i + 1] = y[ord[i]]; }
  if (delta < 0) delta = 0.01 * (xs[n] - xs[1]);
  clowess(xs.data(), ys_.data(), n, f, iter, delta, fit.data(), rw.data(), res.data());
  std::vector<double> out(n);
  for (int i = 0; i < n; ++i) out[ord[i]] = fit[i + 1];
  return out;
}

}  // namespace cacoa
