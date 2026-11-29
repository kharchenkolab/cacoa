# cacoa core

The numerical core of cacoa: C++17, no dependency on R or Python. Linear algebra: Armadillo and Eigen on the host's
BLAS and LAPACK (R's in the R package). Threads: its own pool (`src/parallel.h`), with hooks the host sets for interrupt
checks and progress text. Errors are `cacoa::invalid_input` (an argument check) or `std::runtime_error`; the hosts turn them
into their own errors with the same text.

## Boundary

`include/cacoa/types.hpp`: the core reads views and writes into buffers the host owns, so that no matrix is copied at the
boundary.

| type | content |
|---|---|
| `CscView` | column-compressed sparse matrix (an R `dgCMatrix`, a scipy CSC matrix): dimensions, column starts, row indices, values |
| `DenseView` | column-major dense matrix (an R matrix, a Fortran-order numpy array) |
| `IndexLists` | lists of 0-based indices (neighbour lists, units) as offsets into one index array |

Armadillo types (`arma::mat`, `arma::vec`, `arma::imat`, ...) appear in the signatures of the Armadillo modules; the R
binding converts them as RcppArmadillo does, a Python binding builds them over numpy buffers. `include/cacoa/arma.hpp`
configures Armadillo as the R build does (32-bit words, BLAS/LAPACK, no wrapper library).

## Modules and entry points

| header | functions | R entry point (`r/src/bindings.cpp`) | used by (R) |
|---|---|---|---|
| `lm_fit.hpp` | `fitAndRandomize` (`FitOptions`, `FitResult`) | `fit_and_randomize` | composition, density map, cluster-free DE, covariate screen |
| `shift_kernel.hpp` | `clusterFreeShiftStream`, `clusterFreeShiftBatch`, `cfUnitProfiles`, `cfPhiMoments` (`ShiftOptions`, `ProfOpts`, `GsdOpts` with `keep_genes`: the per-gene export of the gene programs) | `cluster_free_shift_stream`, `cluster_free_shift_batch`, `cf_unit_profiles`, `cf_phi_moments` | expression-shift map (gsd and distance), noise curves |
| `perm_stats.hpp` | `permuted_contrast_stats[_fl,_w]`, `permuted_term_stats[_fl,_w]`, `permuted_contrast_F[_fl]`, `weighted_contrast_fit` | the same names | cell-type expression shifts (distance model) |
| `pooled_stats.hpp` | `scanCallCounts[Raw,Std]`, `pooledScanStep`, `pooledMinCounts` | `scan_call_counts_{cpp,raw_cpp,std_cpp}`, `pooled_scan_step_cpp`, `pooled_min_counts_cpp` | pooled permutation FDR of the maps, scale scans |
| `smooth.hpp` | `chebyshevSmooth` | `chebyshev_smooth_cpp` | heat smoothing on the graph |
| `neighbourhoods.hpp` | `knnNeighbourhoods`, `neighbourhoodCounts` | `knn_neighbourhoods`, `neighbourhood_counts` | kNN units of the maps |
| `expression_shifts.hpp` | `expressionShiftsPairs`, `medianFilter`, `adjustedZScoresMaxStat` | `estimateExpressionShiftsPairsLM`, `applyMedianFilterES`, `adjustedZScoresMaxStat` | tests; max-statistic adjustment |
| `cluster_free.hpp` | `mapIds`, `clusterFreeGeneMat` | the same names | cluster-free DE (gene programs) |
| `utils.hpp` | `colwiseBinaryDistance` | the same name | ontology similarity |
| `random_intercept.hpp` | `randomInterceptContrast` | `random_intercept_contrast` | composition with a random baseline (`estimateCellLoadings(random.baseline = TRUE)`) |
| `pseudobulk.hpp` | `pseudobulkSums`, `transposeSubset` | `pseudobulk_sums`, `sparse_transpose_subset` | pseudobulk profiles (`pseudobulkFromCounts()`), the gsd input |
| `permutations.hpp` | `drawPermutations`, `enumeratePermutations`, `logDistinctPermutations` (plan codes), `randomOrder`, `randomSigns` | `draw_permutations_core`, `enumerate_permutations_core`, `random_order_core`, `random_signs_core` | every relabeling and label-free draw (`draws = "core"`) |
| `local_fit.hpp` | `localQuadraticFit` (R's `loess(degree = 2, surface = "direct")`) | `local_quadratic_fit` | the noise curves of the shift map (`noise.smoother = "core"`) |
| `lowess.hpp` | `lowess` (R's `stats::lowess`) | | the moderated-variance prior's trend (Python; R keeps `stats::lowess`) |
| `src/qnorm.h` | `qnorm` (AS 241, equals R's `qnorm`) | | z-scores from p-values |

Internal headers in `src/`: `lm_common.h` (the fitter's helpers), `cf_common.h` (profiles, distances, median filter),
`cf_accum.h` (the pooled accumulator of the maps; every result independent of the thread count), `gower_stats.h` (weighted Gower
statistics), `qnorm.h`. The Python module (`python/`) binds the same entry points through nanobind.

## Build and tests

```sh
cmake -S core -B build [-DCACOA_ARMADILLO_INCLUDE=<dir with armadillo> -DCACOA_EIGEN_INCLUDE=<dir with Eigen/>]
cmake --build build -j 8 && build/cacoa_core_tests
```

Without the two options CMake looks for Armadillo and Eigen3 packages. The tests (`tests/`) check each module against plain
definitions written in the test, the reference values of R's `qnorm` (`tests/data/qnorm_reference.csv`), and the independence of
results from the thread count. The phase-0 harness of the reimplementation (outside the repository) checks every analysis of the R
package against the reference results of the previous version.
