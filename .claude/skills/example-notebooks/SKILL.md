---
name: example-notebooks
description: Write, render, review and publish the full example analyses of cacoa (seven published data sets, R and Python, in the cacoaAnalysis repository, examples/<ds>/). Use when adding a data set, reworking a notebook, or re-rendering the examples after package changes.
---

# The example notebooks (cacoaAnalysis)

The long tutorials are complete analyses of published cohorts, one folder per data set in
[cacoaAnalysis](https://github.com/kharchenkolab/cacoaAnalysis) `examples/<ds>/` (branch `lm2`): pf, scc, alz, ms, natri,
sle, onek1k. Each has the R notebook and, in `python/`, the Python notebook on the same input.

## Files of a data set

| file | role |
|---|---|
| `prepare_<ds>_data.R`, `prepare_<ds>_harmony.R` | build the analysis objects from the published data (Conos object, Harmony/Seurat graph) |
| `prepare_<ds>_inputs.R` | writes one input for both languages with the shared `write_inputs.R`: `<ds>_inputs.rds` (counts, sample table, sample and cell type per cell, embedding, graph, `alternatives$harmony`) and `<ds>_inputs.h5ad` (the same as AnnData: `X`, `obs[sample, cell_type]`, `obsm["X_umap"]`, `obsp["connectivities"]`, `uns["sample_meta"]`) |
| `<ds>_cacoa.Rmd` -> `<ds>_cacoa.md` + `<ds>_cacoa_files/` | the R notebook (github_document), parameters `inputs`, `n.cores`, `n.permutations` |
| `python/make_<ds>.py` (with `python/nb.py`) -> `<ds>_cacoa.ipynb`, `<ds>_cacoa.md` | the Python generator and its executed notebook, with a markdown copy whose figures GitHub shows |

Sample-table summaries the analyses need (number of cells, median UMIs per cell, ...) are added in `prepare_<ds>_inputs.R`,
not computed in the notebook.

## Outline (both languages)

1. Initialization: one `readRDS()` / `read_h5ad()`.
2. The model: the design (associations, balance), what the covariates explain (covariate screen, metadata separation,
   variance partition, sample maps), setting the model and reading its report.
3. Composition: cluster-based, cluster-free (density map).
4. Expression shifts: cluster-based (and the genes behind them), cluster-free (shift map; gene programs where the preprint
   showed them).
5. Differential expression and its function: limma-voom per cell type, enrichment. DE counts follow statistical power and
   are not a measure of impact.
6. The data set's own question: alternative models (pairing, nested batches, covariates, a continuous test).
7. Robustness: influence, fit diagnostics, residual sample maps, sensitivity.
8. Summary.

## Writing rules

- Manuscript style: short and direct ("Here we test the dependency on *age*, a continuous variable"); the introduction
  holds the details.
- One line before each large calculation says what it does; the interpretation follows the result.
- Alternative models are compared side by side for the main results (composition, shifts, maps), e.g.
  `cowplot::plot_grid()` of the two plots with titles; not computed once and dropped. Diagnostics are shown when they reveal
  a difference, with a sentence on what pattern to look for and what it indicates.
- When a sample map shows structure, explore the metadata until it is explained (e.g. processing pools differing in
  sequencing depth), and show the explaining variable.
- Do not print large results without need; no session info.
- Every number in the text comes from the current render; re-read the text after each render.

## Render and review

- R: `rmarkdown::render("<ds>_cacoa.Rmd", params = list(inputs = "<ds>_inputs.rds", n.cores = 16, n.permutations = 999))`.
- Python: `python python/make_<ds>.py <ds>_inputs.h5ad <out dir> [n_cores] [n_permutations]`, then execute the notebook
  (nbclient) and export the markdown copy with its figures.
- The large data sets take 15-45 min per language on 16 cores and up to about 40 GB.
- Review every figure of both languages against each other (same calls, directions, colors), and scan the outputs for
  errors, warnings and local paths before publishing.

## Publish

Copy into `examples/<ds>/` only the figures the new markdown references (the figure folders keep stale files across
renders); replace absolute input paths by the file name; drop warning lines that carry local paths; validate each
`.ipynb`; update `examples/README.md` (the table of data sets and what each shows); push to `lm2`. The cacoa README, the
quick starts' "Where to go next" and the docs site link these notebooks by name.
