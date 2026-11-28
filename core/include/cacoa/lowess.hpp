#ifndef CACOA_LOWESS_HPP
#define CACOA_LOWESS_HPP

#include <vector>

namespace cacoa {
// Cleveland's lowess as R's stats::lowess() computes it (clowess: local linear fits with tricube weights over the f * n nearest
// points, `iter` robustness iterations with bisquare weights of the residuals, and the delta skipping that interpolates between
// fitted points closer than delta). x need not be sorted: the fitted values are returned in the order of x (R returns them with
// the sorted x). delta < 0 means R's default, 0.01 * range(x). Used by the moderated-variance prior of the fitter (R: fitFPrior()).
std::vector<double> lowess(const std::vector<double> &x, const std::vector<double> &y, double f = 2.0 / 3.0, int iter = 3, double delta = -1);
}

#endif
