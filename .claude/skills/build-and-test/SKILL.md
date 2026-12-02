---
name: build-and-test
description: Build the C++ core, the R package and the Python package of cacoa and run their tests; regenerate the R man pages; build the self-contained R tarball as CI does. Use after any change to core/, r/ or python/, and before committing.
---

# Build and test cacoa

The three parts build independently; build the ones a change touches, and the core's dependents when the core changes.

## Core (C++17)

Needs CMake, Armadillo, Eigen and BLAS/LAPACK headers (`libarmadillo-dev libeigen3-dev libopenblas-dev liblapack-dev`).

```sh
cmake -S core -B build/core -DCMAKE_BUILD_TYPE=Release
cmake --build build/core -j 4
./build/core/cacoa_core_tests
```

A new core function needs: a declaration in `core/include/cacoa/*.hpp`, a test in `core/tests/`, an R entry point in
`r/src/bindings.cpp` (then `Rscript tools/compile_attributes.R` to regenerate `RcppExports`), a Python entry point in
`python/src/`, and a row in the module table of `core/README.md`.

## R package

```sh
R CMD INSTALL --preclean r                      # compiles the core from ../../core (r/src/Makevars)
Rscript -e 'roxygen2::roxygenise("r")'          # after changing roxygen comments: regenerates r/man and NAMESPACE
Rscript -e 'testthat::test_dir("r/tests/testthat", package = "cacoa", load_package = "installed", reporter = "summary")'
```

While iterating, `devtools::load_all("r")` and `testthat::test_file("r/tests/testthat/test-<topic>.R")` avoid reinstalling.
Read the whole summary before calling a run clean: a `Failed` section lists every failing file; warnings and skips are
expected in a few files.

Do not reinstall the package into a library that a running R session or a notebook render is using: replacing the
lazy-load database under a live session corrupts it.

As CI and CRAN build it (the tarball must carry the core):

```sh
bash tools/sync_core.sh && R CMD build --no-build-vignettes r && R CMD check --no-manual cacoa_*.tar.gz
git checkout -- r/src/Makevars r/src/Makevars.win   # sync_core.sh rewrote them
```

## Python package

```sh
pip install "./python[anndata,de]" pytest       # builds the nanobind extension with scikit-build-core
python -m pytest python/tests -q                # from the repository root
```

- Run pytest from the repository root: inside `python/`, `import cacoa` finds the source tree, which has no compiled
  `_core`.
- CMake options pass through pip: `-C cmake.define.BLA_VENDOR=FlexiBLAS`, or `-C cmake.define.CACOA_ARMADILLO_INCLUDE=...`
  and `CACOA_EIGEN_INCLUDE=...` when the headers are not system-wide (the RcppArmadillo and RcppEigen include directories
  work).
- Some tests compare with reference outputs of the R package and are skipped unless `CACOA_PHASE0` points at that fixture
  directory; the fixtures that every run uses are in `python/tests/data/`.

## Before committing

- The tests of the touched language(s) pass, and the other language's tests too when the change is shared (core, defaults,
  plots both languages draw).
- `r/NEWS.md` has an entry for a user-visible change.
- Generated files are regenerated, not edited: `r/man/`, `RcppExports`, tutorial outputs (skill `render-tutorials`).
