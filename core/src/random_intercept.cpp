// Random intercept for one grouping variable in a per-feature linear model, inference by relabeling: the port of
// R/random_intercept.R (randomInterceptContrast(), remlVarianceRatio(), groupWhitener()). Same arithmetic as the R code:
// W = V^(-1/2) = I - k_b J_b / m_b per group b with k_b = 1 - 1 / sqrt(1 + m_b theta) (V^(1/2): k_b = sqrt(1 + m_b theta) - 1);
// the REML criterion profiled over the grid, (n - p) log(rss / (n - p)) + sum_b log(1 + m_b theta) + 2 sum_i log |R_ii| with R
// the triangular factor of the whitened design; the first minimum of the grid is taken (which.min).
#include "cacoa/random_intercept.hpp"

#include <cmath>
#include <limits>

#include "cacoa/types.hpp"
#include "parallel.h"

namespace cacoa {

namespace {
struct Groups { std::vector<int> g; arma::vec size_of_group; arma::vec size_of_row; int n_groups; };

Groups makeGroups(const std::vector<int> &group) {
  Groups G; G.g = group; G.n_groups = 0; for (int v : group) { require(v >= 0, "group codes must be non-negative"); G.n_groups = std::max(G.n_groups, v + 1); }
  G.size_of_group.zeros(G.n_groups); for (int v : group) G.size_of_group[v] += 1.0;
  G.size_of_row.set_size(group.size()); for (size_t i = 0; i < group.size(); ++i) G.size_of_row[i] = G.size_of_group[group[i]];
  return G;
}

// M -> M -/+ (group mean of M) * k per row; whiten: k = 1 - 1 / sqrt(1 + m theta); unwhiten: k = sqrt(1 + m theta) - 1
arma::mat transform(const arma::mat &M, const Groups &G, double theta, bool inverse) {
  arma::mat S(G.n_groups, M.n_cols, arma::fill::zeros);
  for (arma::uword i = 0; i < M.n_rows; ++i) S.row(G.g[i]) += M.row(i);
  arma::mat out = M;
  for (arma::uword i = 0; i < M.n_rows; ++i) {
    const double m = G.size_of_row[i];
    const double k = inverse ? std::sqrt(1.0 + m * theta) - 1.0 : 1.0 - 1.0 / std::sqrt(1.0 + m * theta);
    out.row(i) += (inverse ? 1.0 : -1.0) * (S.row(G.g[i]) / m) * k;
  }
  return out;
}

// economy QR of the whitened design with the rank by R's tolerance (|R_ii| > 1e-7 max |R_ii|)
struct Qr { arma::mat Q, R; int rank; double logdet; };
Qr qrOf(const arma::mat &Fw) {
  Qr q; if (!arma::qr_econ(q.Q, q.R, Fw)) fail("design factorization failed");
  const arma::vec d = arma::abs(q.R.diag()); const double tol = 1e-7 * d.max();
  q.rank = 0; q.logdet = 0.0;
  for (arma::uword i = 0; i < d.n_elem; ++i) if (d[i] > tol) { ++q.rank; q.logdet += std::log(d[i]); }
  return q;
}

double remlVarianceRatio(const arma::vec &y, const arma::mat &F, const Groups &G, const arma::vec &grid) {
  const double n = (double)F.n_rows; double best = std::numeric_limits<double>::infinity(); double theta = grid[0];
  const arma::vec logfac_m = G.size_of_group;
  for (arma::uword t = 0; t < grid.n_elem; ++t) {
    const double th = grid[t];
    const Qr q = qrOf(transform(F, G, th, false)); const int p = q.rank;
    const arma::vec yw = transform(y, G, th, false);
    const arma::vec res = yw - q.Q * (q.Q.t() * yw); const double rss = arma::dot(res, res);
    double crit;
    if (n - p < 1 || !(rss > 0)) crit = std::numeric_limits<double>::infinity();
    else crit = (n - p) * std::log(rss / (n - p)) + arma::accu(arma::log(1.0 + logfac_m * th)) + 2.0 * q.logdet;
    if (crit < best) { best = crit; theta = th; }   // the first minimum (which.min)
  }
  return theta;
}

struct Stat { double est, se, theta; int df; };
Stat statOf(const arma::vec &v, const arma::mat &F, const arma::vec &cvec, const Groups &G, const arma::vec &grid) {
  const double th = remlVarianceRatio(v, F, G, grid);
  const arma::vec vw = transform(v, G, th, false); const arma::mat Fw = transform(F, G, th, false);
  const Qr q = qrOf(Fw); const int n = (int)F.n_rows, df = n - q.rank;
  const arma::mat Rinv = arma::inv(arma::trimatu(q.R)); const arma::mat XtXi = Rinv * Rinv.t();   // chol2inv(R)
  const arma::vec a = Fw * (XtXi * cvec);
  const arma::vec res = vw - q.Q * (q.Q.t() * vw);
  const double est = arma::dot(a, vw), se = std::sqrt(arma::as_scalar(cvec.t() * XtXi * cvec) * arma::dot(res, res) / df);
  return Stat{est, se, th, df};
}
} // namespace

RandomInterceptResult randomInterceptContrast(const arma::mat &Y, const arma::mat &F, const arma::vec &cvec, const std::vector<int> &group,
                                              const arma::umat &P, const arma::vec &grid, int n_cores) {
  const arma::uword n = F.n_rows, m = Y.n_cols, B = P.n_cols;
  require(Y.n_rows == n, "Y must have one row per row of F");
  require(cvec.n_elem == F.n_cols, "cvec must have one entry per column of F");
  require(group.size() == n, "group must have one entry per row of F");
  require(P.n_rows == n, "P must have one row per sample");
  require(P.n_elem == 0 || P.max() < n, "P has an index outside the samples");
  require(grid.n_elem > 0, "grid must not be empty");
  const Groups G = makeGroups(group);
  const arma::mat N0 = F * arma::null(cvec.t());   // the model without the tested contrast
  RandomInterceptResult out; out.est.set_size(m); out.se.set_size(m); out.theta.set_size(m);
  out.est_perm.set_size(m, B); out.est_perm.fill(arma::datum::nan); out.t_perm.set_size(m, B); out.t_perm.fill(arma::datum::nan);
  struct Base { double theta0; arma::vec fit0, r0; };
  std::vector<Base> base(m);
  cacoa::parallelFor(0, (int)m, [&](int j) {
    const arma::vec y = Y.col(j);
    const Stat s0 = statOf(y, F, cvec, G, grid);
    out.est[j] = s0.est; out.se[j] = s0.se; out.theta[j] = s0.theta; out.df = s0.df;
    Base &b = base[j];
    b.theta0 = N0.n_cols ? remlVarianceRatio(y, N0, G, grid) : 0.0;
    const arma::vec yw = transform(y, G, b.theta0, false);
    if (N0.n_cols) { const Qr q0 = qrOf(transform(N0, G, b.theta0, false)); b.fit0 = q0.Q * (q0.Q.t() * yw); } else b.fit0.zeros(n);
    b.r0 = yw - b.fit0;
  }, n_cores, false);
  cacoa::parallelFor(0, (int)(m * B), [&](int job) {
    const int j = job / (int)B, b = job % (int)B;
    const Base &bs = base[j];
    arma::vec z = bs.fit0; for (arma::uword i = 0; i < n; ++i) z[i] += bs.r0[P(i, b)];
    const Stat s = statOf(transform(z, G, bs.theta0, true), F, cvec, G, grid);
    out.est_perm(j, b) = s.est; out.t_perm(j, b) = s.est / s.se;
  }, n_cores, false);
  return out;
}

} // namespace cacoa
