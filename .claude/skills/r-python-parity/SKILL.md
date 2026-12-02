---
name: r-python-parity
description: Add or change an analysis or plot of cacoa in both R and Python so that they agree - same defaults, same numbers for the same seed, plots that look alike - and test it. Use for any new feature, changed default or bug fix that one language exposes.
---

# Keeping R and Python in parity

R and Python call one C++ core with one random generator, so the same input and seed must give the same relabelings and
results. A change to one side is a change to both.

## Names

| R (`Cacoa` method) | Python |
|---|---|
| `cao$setModel(formula, test)` | `tl.set_model(adata, formula, test)` |
| `cao$estimateComposition()` / `plotComposition()` | `tl.composition()` / `pl.composition()` |
| `cao$estimateExpressionShifts()` / `plotExpressionShifts()` | `tl.expression_shifts()` / `pl.expression_shifts()` |
| `cao$estimateDensityMap()` / `plotDensityMap()` | `tl.density_map()` / `pl.density_map()` |
| `cao$estimateShiftMap()` / `plotShiftMap()` | `tl.shift_map()` / `pl.shift_map()` |
| `cao$estimateGenePrograms(source = "shift.map")` | `tl.gene_programs()` |
| `cao$estimateDEPerCellType()` / `plotDECounts()` | `tl.de_per_cell_type()` / `pl.de_counts()` |
| `cao$estimateEnrichment()` / `plotEnrichment()` | `tl.enrichment()` / `pl.enrichment()` |
| `cao$screenCovariates()`, `checkSensitivity()` | `tl.screen_covariates()`, `tl.check_sensitivity()` |

Arguments: R's names with underscores (`n.permutations` -> `n_permutations`, `shape.by` -> `shape_by`). Python functions
that need the sample table take `sample_meta=` (R reads `cao$sample.meta`).

## Steps

1. **Decide where the computation lives.** Numerical work shared by both goes into the core (`core/`), with thin bindings.
   Work that is natural in each language (tables, plots, model formulas) is written in both, following the R version.
2. **Same defaults.** A default changed in one language is changed in the other in the same commit (e.g. the number of
   genes clustered into gene programs: R `n.top.genes = 1000`, Python `max_genes = 1000`).
3. **Check the numbers.** Run both on the same input and seed and compare: equal to rounding for deterministic paths
   (limma-voom matches R to 1e-13), equal relabelings for permutation tests, within Monte Carlo error otherwise. For a
   regression fixture, dump R's result as JSON into `python/tests/data/<topic>/` and test Python against it.
4. **Check the plots by eye**, side by side: same panels, order, colors (reference blue, target red), labels on the first
   map panel only, continuous covariates on continuous scales, readable labels. Render to PNG and look at them; a test
   that only checks that a plot draws is not enough.
5. **Test both sides** (`r/tests/testthat/`, `python/tests/`), including the argument checks: an unknown choice raises with
   the allowed values in both languages.
6. **Document both**: roxygen (R) and numpy docstrings (Python) name the counterpart (`R: plotCodaSamples()`); one entry in
   `r/NEWS.md` covers both.

## Pitfalls seen before

- A distance used two ways: the expression sample space is a correlation distance, not Euclidean; squaring it as Euclidean
  inflated Python's R2 against R's (`tl.sample_space()` now records `attrs["dist"]`).
- Category order: Python sorts strings, R keeps factor levels. Make the tested variable an ordered categorical with the
  reference first, or colors and contrast directions swap.
- A Python loop that R does with BLAS (or the reverse) can be 100x slower on full data sets; profile on a real cohort, not
  only on the simulated one.
- Warnings that print local paths in notebooks: fix the cause in the package rather than filtering warnings in notebooks.
