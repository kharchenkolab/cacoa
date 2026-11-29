#ifndef CACOA_SAMPLE_DISTANCES_HPP
#define CACOA_SAMPLE_DISTANCES_HPP

#include "cacoa/arma.hpp"
#include "cacoa/types.hpp"

namespace cacoa {
// Sample x sample distances of pseudobulk profiles (R: sampleDistanceMatrices(), Python: sample_distances()). M is samples x
// genes, dense column-major, with no missing values (the caller leaves out the samples without a profile). "cor": one minus
// the correlation of the rows, the genes centered over the samples when `center` (a row of norm below 1e-12 gives NaN), the
// diagonal 0 and values above -1e-12 clamped to 0; "l2": Euclidean; "l1": Manhattan. Plain loops in a fixed order (no BLAS),
// so R and Python get the same bits; rows are split over n_cores threads.
enum class SampleDist { cor = 0, l2 = 1, l1 = 2 };
arma::mat sampleDistances(const DenseView &M, SampleDist dist, bool center, int n_cores);
}

#endif
