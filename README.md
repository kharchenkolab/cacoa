# cacoa

**Case-control analysis of single-cell data.** Given cells from many samples of two or more conditions, cacoa asks
which cell types change in abundance, which change their expression, where in the cell manifold cells shift or appear,
which genes drive it, and how robust each answer is to the samples and the covariates
([Petukhov et al., 2022](https://doi.org/10.1101/2022.03.15.484475)).

The analyses are driven by one **model formula** over the sample table, set once and used by every analysis, so that
composition, expression shifts, the cluster-free maps and differential expression answer the same question about the
same samples. For example, with lungs of fibrosis patients and controls processed at two centers, we want to test for
differences between the conditions, accounting for differences between the sexes and controlling for the centers' batch
effects:

```r
cao$setModel(~ condition + sex + (1 | center), test = "condition")        # R
```

```python
model = tl.set_model(adata, "~ condition + sex + (1 | center)", "condition")   # Python
```

The center enters as a grouping term: samples are relabeled only within each center, and differential expression
(limma-voom) fits a random intercept per center (the composition can too, with `random.baseline = TRUE`). Covariates can
be continuous (age, the sequencing depth), the tested variable too (`test = "age"`), and the model report says what each
test rests on (aliased covariates, the number of distinct relabelings). The tests treat samples, not cells, as the unit
of replication.

cacoa is one numerical core in C++ with an R and a Python interface. The two share the core's random generator: the
same seed gives the same relabelings, neighborhoods and maps in both. Please see the full
**[documentation](https://kharchenkolab.github.io/cacoa/)** for details.

- **Quick start:** \[[R](https://kharchenkolab.github.io/cacoa/r/articles/quickstart.html), [Python](https://kharchenkolab.github.io/cacoa/python/tutorials/quickstart.html)\]
- **Method documentation:** \[[R](https://kharchenkolab.github.io/cacoa/r/reference/index.html), [Python](https://kharchenkolab.github.io/cacoa/python/api.html)\]
- **Analysis of example datasets from the paper, and of three more:**
  - Pulmonary fibrosis ([Habermann et al. 2020](https://doi.org/10.1126/sciadv.aba1972)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/pf_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/python/pf_cacoa.ipynb)\]
  - Squamous cell carcinoma ([Ji et al. 2020](https://doi.org/10.1016/j.cell.2020.05.039)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/scc_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/python/scc_cacoa.ipynb)\]
  - Alzheimer's disease ([Grubman et al. 2019](https://doi.org/10.1038/s41593-019-0539-4)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/alz/alz_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/alz/python/alz_cacoa.ipynb)\]
  - Multiple sclerosis ([Schirmer et al. 2019](https://doi.org/10.1038/s41586-019-1404-z)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/ms/ms_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/ms/python/ms_cacoa.ipynb)\]
  - Pulmonary fibrosis, two centers ([Natri et al. 2024](https://doi.org/10.1038/s41588-024-01702-0)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/natri/natri_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/natri/python/natri_cacoa.ipynb)\]
  - Lupus ([Perez et al. 2022](https://doi.org/10.1126/science.abf1970)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/sle_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/python/sle_cacoa.ipynb)\]
  - Aging blood, OneK1K ([Yazar et al. 2022](https://doi.org/10.1126/science.abf3041)): \[[R](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/onek1k_cacoa.md), [Python](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/python/onek1k_cacoa.ipynb)\]

## What it does

The figures are from the [pulmonary fibrosis example](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/pf_cacoa.md)
(Habermann et al. 2020: 12 IPF and 10 control lungs, 89,000 cells).

### Cluster-based: per cell type

**Compositional changes** (left): which cell types gain or lose abundance relative to the others, as log-ratio loadings
tested against relabelings of the samples (grey: the null range), with jackknife intervals. Basal, secretory and aberrant
basaloid (`KRT5-/KRT17+`) cells expand in IPF; AT1 and transitional AT2 cells are lost.
**Expression shifts** (right): how far each cell type's expression moves between the conditions, relative to the spread
among samples of the same condition, with the significance of a coordinated change over many genes; the margin counts
the genes changed at a gene-level FDR of 10 %, which follows statistical power rather than the size of the shift.

<img src="assets/readme/cluster_based.png" alt="Compositional changes and expression shifts per cell type, IPF against control">

### Cluster-free: on the cell graph, without the annotation

The same two questions asked in diffusion neighborhoods of the cell graph (here a Harmony graph of the cells), each cell
colored by the adjusted z-score of its neighborhood (outlined: significant regions). **Compositional changes**: where
cells of one condition are denser; **expression shifts**: where expression moves. Gene programs then group the genes that
change together across the map.

<img src="assets/readme/cluster_free.png" alt="Cell types, cluster-free compositional changes and expression shifts on the UMAP">

The maps find changes the annotation does not resolve. The macrophages as a whole do not change in abundance (the
cluster-based composition above), but one corner of them, about 7 % of the cells, is enriched in IPF: these are the SPP1-high profibrotic
macrophages Habermann et al. describe (SPP1, CHI3L1, CHIT1 and MMP9 up; the alveolar markers FABP4 and INHBA down), 88 %
of them from IPF lungs.

Around these: a check of the design and of what the covariates explain before any test (covariate screen, variance
partition, sample maps), differential expression per cell type (limma-voom, DESeq2) with gene-set enrichment for its
functional reading, and the robustness of each result (sample influence, fit diagnostics, sensitivity to the covariate
set).

## Installation

R (from GitHub; the clone carries the core):

```r
install.packages("remotes")
remotes::install_github("kharchenkolab/cacoa", subdir = "r", build = FALSE)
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
