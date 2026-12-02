# cacoa

Case-control analysis of single-cell data: which cell types change in abundance, which change their expression, where in
the cell manifold cells shift or appear, which genes drive it, and how robust each answer is to the samples and the
covariates. One model (a formula over the sample table and a contrast) is set once and every analysis uses it, so that
composition, expression shifts, the cluster-free maps and differential expression answer the same question about the
same samples.

The package is one numerical core in C++ with an R interface and a Python interface. Both interfaces share the core's
random generator, so the same seed gives the same relabelings, neighborhoods and maps in R and Python.

| part | what it is |
|---|---|
| [`r/`](r/) | the R package: `Cacoa` objects on Seurat, Conos or count-matrix inputs, the analyses, plots, enrichment |
| [`python/`](python/) | the Python package: `cacoa.tl` on AnnData objects, results as pandas tables |
| [`core/`](core/) | the C++17 core (Armadillo and Eigen on BLAS/LAPACK, its own thread pool); see `core/README.md` |
| [`tools/`](tools/) | `sync_core.sh` makes the R package self-contained for `R CMD build` |

## Installation

R (from GitHub; the clone carries the core):

```r
install.packages("remotes")
remotes::install_github("kharchenkolab/cacoa", subdir = "r")
```

Python (from GitHub; a C++17 compiler, CMake and the Armadillo and Eigen headers are needed to build the extension):

```sh
pip install "cacoa[anndata,de] @ git+https://github.com/kharchenkolab/cacoa#subdirectory=python"
```

Releases will add the R source tarball on CRAN and wheels on PyPI (no compiler needed).

## The analyses

| analysis | R | Python |
|---|---|---|
| cell-type composition (clr loadings, relabeling test) | `estimateComposition()` | `tl.composition()` |
| expression shifts per cell type: the distance model, the per-gene statistic gsd | `estimateExpressionShifts()` | `tl.expression_shifts()` |
| cluster-free density map | `estimateDensityMap()` | `tl.density_map()` |
| cluster-free expression-shift map, with the scale scan | `estimateShiftMap()` | `tl.shift_map()` |
| differential expression per cell type | `estimateDEPerCellType()` | `tl.de_per_cell_type()` |
| gene programs on the shift map, with a split-sample test | `estimateGenePrograms()`, `testGeneProgramsSplit()` | `tl.gene_programs()`, `tl.gene_program_split_test()` |
| sensitivity to covariates and samples | `checkSensitivity()`, `screenCovariates()` | `tl.check_sensitivity()`, `tl.screen_covariates()` |
| enrichment of the DE genes (GO, GSEA) | `estimateEnrichment()` | `tl.enrichment()` |

## Documentation

The R and Python documentation and the quick starts (a thinned real data set downloaded on demand) are being assembled on
the project's GitHub Pages site; until then, `r/README.md`, `python/README.md` and the quick starts
(`r/vignettes/articles/quickstart.Rmd`, `python/docs/tutorials/quickstart.ipynb`) describe the use. The complete example
analyses of seven published data sets, in R and in Python, are in
[cacoaAnalysis/examples](https://github.com/kharchenkolab/cacoaAnalysis/tree/lm2/examples) (branch `lm2`): a paired design,
nested batches, covariates that cannot be adjusted for, a continuous tested variable, and maps on two cell graphs.

The methods are described in the preprint [Petukhov et al., 2022](https://doi.org/10.1101/2022.03.15.484475); the
analyses of the paper are reproduced in [cacoaAnalysis](https://github.com/kharchenkolab/cacoaAnalysis).

License: MIT (see `LICENSE`).
