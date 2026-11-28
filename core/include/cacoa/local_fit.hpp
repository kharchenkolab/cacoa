#ifndef CACOA_LOCAL_FIT_HPP
#define CACOA_LOCAL_FIT_HPP

#include <vector>

namespace cacoa {
// Local quadratic regression with tricube weights, evaluated exactly at every point of xout (R: stats::loess with degree = 2,
// family = "gaussian" and surface = "direct"). At a point x0 the q = floor(n * span + 1e-5) nearest data points enter, with
// weights w_i (1 - (d_i / h)^3)^3, d_i = |x_i - x0| and h the q-th smallest distance (points at d_i >= h get weight 0), and the
// fitted value is the intercept of the weighted least-squares fit of y on 1, (x - x0), (x - x0)^2 (a pseudo-inverse when the
// window holds fewer than three distinct x). Used for the noise curves of the shift map (R: binnedNoiseCurve(), smoother =
// "core"), which R's default loess surface (interpolated) does not reproduce exactly. span in (0, 1]; w are prior weights (> 0).
std::vector<double> localQuadraticFit(const std::vector<double> &x, const std::vector<double> &y, const std::vector<double> &w,
                                      double span, const std::vector<double> &xout);
}

#endif
