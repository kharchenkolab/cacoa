# cacoa (Python)

The Python interface of the cacoa core (phase 3 of lm2, in progress): a nanobind extension built from `core/` with
scikit-build-core. Today it exposes the fitter (`fit_and_randomize`), the random-intercept contrast, the pseudobulk sums and
`qnorm`; the model layer (formulaic), the analyses and the AnnData adapter follow.

Build and test on cbe.next (host BLAS; the wheel route is decided in phase 3):

```sh
source env/activate.sh
cd python && uv pip install --no-build-isolation \
  -C cmake.define.CACOA_ARMADILLO_INCLUDE=$HOME/R/cacoa451/RcppArmadillo/include \
  -C cmake.define.CACOA_EIGEN_INCLUDE=$HOME/R/cacoa451/RcppEigen/include -C cmake.define.BLA_VENDOR=FlexiBLAS .
python -m pytest tests
```
