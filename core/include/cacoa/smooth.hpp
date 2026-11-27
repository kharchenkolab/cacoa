#ifndef CACOA_SMOOTH_HPP
#define CACOA_SMOOTH_HPP

#include "cacoa/types.hpp"

namespace cacoa {
// Chebyshev polynomial of the graph Laplacian applied to a dense signal (R: chebyshevSmooth(), heatSmooth()). lap is the
// symmetric n x n Laplacian, X the n x p signal (column-major), coeffs the m >= 2 Chebyshev coefficients; the recurrence is
// repeated n_steps times. Writes the smoothed n x p signal (column-major) into out.
void chebyshevSmooth(const CscView &lap, const DenseView &X, double l_max, const double *coeffs, int m, int n_steps,
                     int n_cores, double *out);
}

#endif
