# cacoa (Python)

The Python interface of the cacoa core (phase 3 of lm2, in progress): a nanobind extension built from `core/` with
scikit-build-core. `cacoa._core` exposes every entry point of the core (the fitter, the random-intercept contrast, the pseudobulk sums, the
permutation statistics, the pooled counts, kNN units, smoothing, the shift kernel, `qnorm`); on top of it: the model layer (`build_design`: formulaic with the R package's design conventions, checked against the R
designs of the phase-0 fixtures) the relabeling plan (`build_plan`: R's cells and schemes on the phase-0 models, draws from the core's
portable generator) and the composition test (`composition`: observed results equal to R's on the phase-0 models, p-values
within Monte Carlo error of R's); the other analyses and the AnnData adapter follow.

Build and test on cbe.next with the host's BLAS (`BLA_VENDOR=FlexiBLAS`), or against the OpenBLAS of the scipy-openblas32 wheel
(`-C cmake.define.CACOA_BLAS_VENDOR=scipy`, the wheel route: the standard BLAS/LAPACK names are mapped onto the wheel's
`scipy_`-prefixed exports by a generated header):

```sh
source env/activate.sh
cd python && uv pip install --no-build-isolation \
  -C cmake.define.CACOA_ARMADILLO_INCLUDE=$HOME/R/cacoa451/RcppArmadillo/include \
  -C cmake.define.CACOA_EIGEN_INCLUDE=$HOME/R/cacoa451/RcppEigen/include -C cmake.define.BLA_VENDOR=FlexiBLAS .
python -m pytest tests                      # CACOA_PHASE0=<phase0 dir> adds the design conformance tests
```
