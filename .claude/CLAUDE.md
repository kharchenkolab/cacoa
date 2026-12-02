# cacoa: notes for coding agents

cacoa is case-control analysis of single-cell data: across the samples of two or more conditions it estimates which cell
types change in abundance (composition), how far each cell type's expression moves (expression shifts), where on the cell
graph cells shift or appear (the cluster-free density and expression-shift maps), gene programs, differential expression
with enrichment, and the robustness of each result. One **model** (a formula over the sample table and the tested
variable) is set once and used by every analysis; significance comes from relabeling **samples** (the unit of
replication), within the groups of a `(1 | group)` term when there is one.

## Layout

| path | what |
|---|---|
| `core/` | C++17 numerical core, no R or Python dependency (Armadillo/Eigen on BLAS/LAPACK, own thread pool). `core/README.md` lists modules and entry points. |
| `r/` | R package: the `Cacoa` R6 class (`R/cacoa.R`), analysis functions in `R/*.R`, Rcpp bindings in `r/src/bindings.cpp`. |
| `python/` | Python package: `cacoa.tl` (analyses on AnnData), `cacoa.pl` (plots), nanobind extension `cacoa._core` (`python/src/`). |
| `tools/` | `sync_core.sh` (self-contained R tarball), `render_tutorials.sh` (tutorials of both languages). |
| `docs/` | landing page of the GitHub Pages site; R site by pkgdown (`r/_pkgdown.yml`), Python by Sphinx (`python/docs/`). |
| `assets/readme/` | README figures and `make_figures.R`, which draws them. |

The full example analyses (seven data sets, R and Python) live in a separate repository,
[cacoaAnalysis](https://github.com/kharchenkolab/cacoaAnalysis) (`examples/`, branch `lm2`).

## Principles that shape every change

- **One core, two interfaces, one answer.** R and Python call the same core and share its random generator: the same seed
  must give the same relabelings, neighborhoods and results. A feature added to one language is added to the other, with
  the same defaults, and checked numerically against it (skill `r-python-parity`).
- **The model is the interface.** Analyses take the model (`cao$setModel()`, `tl.set_model()`) or a formula + test; they
  never invent their own design. The model report (`print(model)`) names what an analysis rests on (aliasing, range
  overlap, distinct relabelings).
- **R methods come in pairs**: `cao$estimateX()` computes and stores in `cao$test.results[[name]]`; `cao$plotX()` draws it
  and takes plotting arguments only. Former method names stay as aliases (listed in `r/NEWS.md`).
- **Python mirrors R by function**: `tl.x()` returns a result object, `pl.x(result)` draws it. Argument names are R's with
  underscores (`n.permutations` -> `n_permutations`); choices are checked like `match.arg()` (`cacoa._checks.check_choice`).
- **Plots look alike in both languages**: the reference level blue, the target red; labels only on the first panel of
  multi-panel maps; continuous covariates on continuous color scales.

## Conventions

- US spelling, plain language, short sentences in docs and messages. Explain what a result means, not how it was computed.
- R code style: `r/CONTRIBUTING.md` (lowerCamelCase functions, dotted variables, snake_case file names). Roxygen comments are
  the source of `r/man/` (regenerate, do not edit `.Rd` files).
- Python: numpy-style docstrings with types and defaults; no new mandatory dependencies (optional ones behind extras).
- Every user-visible change gets an entry in `r/NEWS.md` (it covers both packages).
- Commit messages: one short line, no signatures.
- Tests accompany every fix: `r/tests/testthat/`, `python/tests/`, `core/tests/`. A fix of a numerical path is tested
  against the former path or against R.

## Build and test (short form; skill `build-and-test` has the details)

```sh
# core
cmake -S core -B build/core -DCMAKE_BUILD_TYPE=Release && cmake --build build/core -j 4 && ./build/core/cacoa_core_tests
# R (the repository Makevars compiles ../../core)
R CMD INSTALL r
Rscript -e 'testthat::test_dir("r/tests/testthat", package = "cacoa", load_package = "installed")'
# Python
pip install "./python[anndata,de]" pytest && python -m pytest python/tests -q   # run from the repository root, not python/
```

CI (`.github/workflows/ci.yml`) runs all three on pushes to `main` and `lm2` and on pull requests; `docs.yml` builds and
deploys the documentation site.
