# cacoa

**Case-control analysis of single-cell data.** Given cells from many samples of two or more conditions, cacoa asks
which cell types change in abundance, which change their expression, where in the cell manifold cells shift or appear,
which genes drive it, and how robust each answer is to the samples and the covariates. One model (a formula over the
sample table and the variable under test) is set once and every analysis uses it, so composition, expression shifts, the
cluster-free maps and differential expression answer the same question about the same samples. The tests treat samples,
not cells, as the unit of replication.

cacoa is one numerical core in C++ with an R and a Python interface. The two share the core's random generator: the
same seed gives the same relabelings, neighborhoods and maps in both.

**Documentation: [kharchenkolab.github.io/cacoa](https://kharchenkolab.github.io/cacoa/)**

| R | Python |
|---|---|
| [quick start](https://kharchenkolab.github.io/cacoa/r/articles/quickstart.html) | [quick start](https://kharchenkolab.github.io/cacoa/python/tutorials/quickstart.html) |
| [functions](https://kharchenkolab.github.io/cacoa/r/reference/index.html) | [functions](https://kharchenkolab.github.io/cacoa/python/api.html) |
| [Pulmonary fibrosis (Habermann et al. 2020)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/pf_cacoa.md)<br>[Squamous cell carcinoma (Ji et al. 2020)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/scc_cacoa.md)<br>[Alzheimer's disease (Grubman et al. 2019)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/alz/alz_cacoa.md)<br>[Multiple sclerosis (Schirmer et al. 2019)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/ms/ms_cacoa.md)<br>[Pulmonary fibrosis, two centers (Natri et al. 2024)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/natri/natri_cacoa.md)<br>[Lupus (Perez et al. 2022)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/sle_cacoa.md)<br>[Aging blood, OneK1K (Yazar et al. 2022)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/onek1k_cacoa.md) | [Pulmonary fibrosis (Habermann et al. 2020)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/python/pf_cacoa.ipynb)<br>[Squamous cell carcinoma (Ji et al. 2020)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/python/scc_cacoa.ipynb)<br>[Alzheimer's disease (Grubman et al. 2019)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/alz/python/alz_cacoa.ipynb)<br>[Multiple sclerosis (Schirmer et al. 2019)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/ms/python/ms_cacoa.ipynb)<br>[Pulmonary fibrosis, two centers (Natri et al. 2024)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/natri/python/natri_cacoa.ipynb)<br>[Lupus (Perez et al. 2022)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/python/sle_cacoa.ipynb)<br>[Aging blood, OneK1K (Yazar et al. 2022)](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/python/onek1k_cacoa.ipynb) |

## What it does

The figures are from the [pulmonary fibrosis example](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/pf_cacoa.md)
(Habermann et al. 2020: 12 IPF and 10 control lungs, 89,000 cells).

### Cluster-based: per cell type

**Composition.** Which cell types gain or lose abundance relative to the others: log-ratio loadings of each cell type,
tested against relabelings of the samples (grey: the null range), with jackknife intervals. Basal, secretory and aberrant
basaloid (`KRT5-/KRT17+`) cells expand in IPF; AT1 and transitional AT2 cells are lost.

<img src="assets/readme/composition.png" width="560" alt="Composition loadings per cell type, IPF against control">

**Expression shifts.** How far each cell type's expression moves between the conditions, relative to the spread among
samples of the same condition, with the significance of a coordinated change over many genes; the margin counts the
genes changed at a gene-level FDR of 10 %, which follows statistical power rather than the size of the shift.

<img src="assets/readme/expression_shifts.png" width="620" alt="Normalized expression shift per cell type">

### Cluster-free: on the cell graph, without the annotation

**Density map.** Where cells of one condition are denser: the change in cell density over diffusion neighborhoods of the
cell graph, its z-score against relabeled samples, and the z-score adjusted over the map (outlined: significant regions).
Here on a Harmony graph of the cells; the example shows how the map depends on the graph.

<img src="assets/readme/density_map.png" alt="Cluster-free density map: log2 fold change, z-score and adjusted z-score">

**Expression-shift map.** Where expression moves, cell by cell: the same distance-based shift as above, computed in each
neighborhood, with its z-score and the adjusted z-score. Gene programs then group the genes that change together across
the map.

<img src="assets/readme/shift_map.png" alt="Cluster-free expression-shift map: shift, z-score and adjusted z-score">

Around these: a check of the design and of what the covariates explain before any test (covariate screen, variance
partition, sample maps), differential expression per cell type (limma-voom, DESeq2) with gene-set enrichment for its
functional reading, and the robustness of each result (sample influence, fit diagnostics, sensitivity to the covariate
set).

## Example notebooks

Complete analyses in R and in Python on the same input, in
[cacoaAnalysis/examples](https://github.com/kharchenkolab/cacoaAnalysis/tree/lm2/examples):

- [pf](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/pf_cacoa.md): a covariate (age) that cannot be
  adjusted for, and cluster-free maps that depend on the cell graph.
- [scc](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/scc_cacoa.md): tumor and normal skin of the
  same patients, a paired design.
- [sle](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/sle_cacoa.md): 261 donors, covariates and a
  processing cohort that a second contrast cannot be separated from.
- [onek1k](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/onek1k_cacoa.md): age as a continuous
  tested variable.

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
| the model: design, relabeling plan, report of its issues | `setModel()` | `tl.set_model()` |
| what the covariates explain | `screenCovariates()`, `plotSampleDistances()` | `tl.screen_covariates()`, `tl.variance_partition()`, `tl.sample_space()` |
| cell-type composition (clr loadings, relabeling test) | `estimateComposition()` | `tl.composition()` |
| expression shifts per cell type: the distance model, the per-gene statistic gsd | `estimateExpressionShifts()` | `tl.expression_shifts()` |
| cluster-free density map | `estimateDensityMap()` | `tl.density_map()` |
| cluster-free expression-shift map, with the scale scan | `estimateShiftMap()` | `tl.shift_map()` |
| gene programs on the shift map, with a split-sample test | `estimateGenePrograms()`, `testGeneProgramsSplit()` | `tl.gene_programs()`, `tl.gene_program_split_test()` |
| differential expression per cell type | `estimateDEPerCellType()` | `tl.de_per_cell_type()` |
| enrichment of the DE genes (GO, GSEA) | `estimateEnrichment()` | `tl.enrichment()` |
| sensitivity to covariates and samples | `checkSensitivity()` | `tl.check_sensitivity()`, `tl.check_composition_sensitivity()` |

## Repository

| part | what it is |
|---|---|
| [`r/`](r/) | the R package: `Cacoa` objects on Seurat, Conos or count-matrix inputs, the analyses and plots |
| [`python/`](python/) | the Python package: `cacoa.tl` and `cacoa.pl` on AnnData objects, results as pandas tables |
| [`core/`](core/) | the C++17 core (Armadillo and Eigen on BLAS/LAPACK, its own thread pool); see `core/README.md` |
| [`tools/`](tools/) | `sync_core.sh` makes the R package self-contained for `R CMD build` |

The methods are described in the preprint [Petukhov et al., 2022](https://doi.org/10.1101/2022.03.15.484475); the
analyses of the paper are reproduced in [cacoaAnalysis](https://github.com/kharchenkolab/cacoaAnalysis).

License: MIT (see `LICENSE`).
