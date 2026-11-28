# cacoa

Single-cell case-control analysis: composition, expression shifts, density and expression-shift maps, differential
expression and enrichment across the samples of two or more conditions, with a linear model of the sample design.

This branch (`lm2`) restructures the package into a C++ core with language interfaces:

| path | content |
|---|---|
| `core/` | the numerical core: C++17, Armadillo and Eigen on BLAS/LAPACK, its own thread pool; no dependency on R or Python. `core/README.md` lists the modules and the entry points. CMake build and C++ tests: `cmake -S core -B build && cmake --build build && build/cacoa_core_tests`. |
| `r/` | the R package, which compiles the core through `r/src/Makevars` and adds the Rcpp bindings (`r/src/bindings.cpp`), the model layer, the analyses, plots and the `Cacoa` R6 class. Install from GitHub with `remotes::install_github("kharchenkolab/cacoa", ref = "lm2", subdir = "r")`. |
| `tools/` | `sync_core.sh` copies the core into `r/src/core` for a self-contained source package; `compile_attributes.R` regenerates the Rcpp glue. |

Licence: MIT (see `LICENSE`).
