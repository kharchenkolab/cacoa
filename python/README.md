# cacoa (Python)

Case-control analysis of single-cell data across the samples of two or more conditions, on AnnData objects: cell-type
composition, expression shifts per cell type, the cluster-free density and expression-shift maps, gene programs,
differential expression (limma-voom, DESeq2) and gene-set enrichment, with checks of the design and of the sensitivity of
each result to the covariates. It is the Python interface of the C++ core shared with the [R package](https://github.com/kharchenkolab/cacoa/tree/lm2/r); the same
seed gives the same relabelings, neighborhoods and maps in both.

**Documentation: [kharchenkolab.github.io/cacoa/python](https://kharchenkolab.github.io/cacoa/python/)**: the
[quick start](https://kharchenkolab.github.io/cacoa/python/tutorials/quickstart.html) (a real data set downloaded on
demand, every analysis in order) and the [API reference](https://kharchenkolab.github.io/cacoa/python/api.html).

**Example notebooks** on complete data sets, each also in R on the same input, in
[cacoaAnalysis/examples](https://github.com/kharchenkolab/cacoaAnalysis/tree/lm2/examples):
[pf](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/python/pf_cacoa.ipynb) (a covariate that cannot be
adjusted for; maps on two cell graphs),
[scc](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/python/scc_cacoa.ipynb) (a paired design),
[sle](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/python/sle_cacoa.ipynb) (covariates and a
processing cohort), [onek1k](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/python/onek1k_cacoa.ipynb)
(a continuous tested variable), and three more.

## Installation

From GitHub (the clone carries the core; a C++17 compiler, CMake 3.18 and the Armadillo and Eigen headers are needed):

```sh
pip install "cacoa[anndata,de] @ git+https://github.com/kharchenkolab/cacoa#subdirectory=python"
```

`anndata` adds the AnnData entry points (`cacoa.tl`), `de` adds pydeseq2 for the differential expression per cell type.
Wheels on PyPI (no compiler) come with the first release. The headers: `apt install libarmadillo-dev libeigen3-dev`, or
`conda install armadillo eigen`, or the include folders of the R packages RcppArmadillo and RcppEigen
(`-C cmake.define.CACOA_ARMADILLO_INCLUDE=... -C cmake.define.CACOA_EIGEN_INCLUDE=...`).

## Quick start

```python
import anndata
from cacoa import tl, pl
adata = anndata.read_h5ad("cohort.h5ad")   # raw counts in X, obs["sample"], obs["cell_type"], obsp["connectivities"]
```

Every analysis takes the formula over the sample table (the `obs` columns that are constant within a sample) and the
variable under test:

```python
comp = tl.composition(adata, "~ condition + age", "condition")     # which cell types change in abundance
pl.composition(comp)
```

```python
sh = tl.expression_shifts(adata, "~ condition + age", "condition") # how far each cell type's expression moves
pl.expression_shifts(sh)
```

```python
dm = tl.density_map(adata, "~ condition + age", "condition")       # where cells of one condition are denser
pl.density_map(adata, dm)
sm = tl.shift_map(adata, "~ condition + age", "condition")         # where expression moves
pl.shift_map(adata, sm)
```

```python
de = tl.de_per_cell_type(adata, "~ condition + age", "condition")  # pydeseq2 on the pseudobulk, the same design
de.table()
```

## The analyses (`cacoa.tl`, on an AnnData object)

| function | what it does | R |
|---|---|---|
| `tl.composition(adata, formula, test)` | the cell-type composition test (clr / ilr, the per-column fitter with relabelings) | `estimateComposition()` |
| `tl.expression_shifts(adata, formula, test)` | the per-gene statistic gsd per cell type (the default, as in R): magnitudes, per-gene z-scores, exact p-values | `estimateExpressionShifts()` |
| `tl.expression_shifts(adata, formula, test, statistic="distance")` | the distance model on pseudobulk profiles: shift / var / total, jackknife errors, relabeling p-values, family-wise p-values | `estimateExpressionShifts(statistic = "distance")` |
| `tl.shift_map(adata, formula, test)` | the cluster-free expression-shift map on diffusion neighborhoods of the cell graph, with the scale scan | `estimateShiftMap()` |
| `tl.density_map(adata, formula, test)` | the cell-density map (heat-kernel densities, the moderated per-cell test, the scale scan) | `estimateDensityMap()` |
| `tl.set_model(adata, formula, test)` | the model: design, relabeling plan and the report of its issues; every analysis accepts it in place of the formula | `setModel()` |
| `tl.screen_covariates()`, `tl.variance_partition()`, `tl.sample_space()` | what the covariates explain: the covariate screen, the variance partition, the sample distances behind the sample maps | `screenCovariates()`, `plotSampleDistances()` |
| `tl.de_per_cell_type(adata, formula, test)` | differential expression per cell type: the R package's pseudobulk inputs and model matrix, the Wald test by pydeseq2, or native limma-voom (`method="limma-voom"`, with a random intercept for a grouping term) | `estimateDEPerCellType()` |
| `tl.enrichment(de, "GO:BP")` | gene-set enrichment of the DE results: preranked GSEA or over-representation, on MSigDB GO collections (downloaded once) or a GMT file | `estimateEnrichment()` |
| `tl.check_sensitivity()`, `tl.check_composition_sensitivity()` | the shifts and the composition refitted under alternative covariate sets, with verdicts | `checkSensitivity()` |
| `tl.gene_programs(adata, formula, test)` | gene programs on the shift map's per-gene evidence (the map with `keep_genes`, then precision-weighted clustering of the genes' change profiles) | `estimateShiftMap(keep.genes = TRUE)` + `estimateGenePrograms(source = "shift.map")` |
| `tl.gene_program_split_test(adata, formula, test)` | the split-sample test of the programs: found on a random half of the samples, each tested on the other half by the shift map on its genes (exact p-values) | `splitTestGenePrograms()`, `cao$testGeneProgramsSplit()` |
| `tl.pseudobulk()`, `tl.sample_distances()`, `tl.sample_table()`, `tl.cell_type_counts()` | the inputs of the analyses | `getPseudobulk()`, ... |

`formula` and `test` follow the R package: `"~ treatment + age"`, `test = "treatment"` (two levels, or `"treatment: B vs A"`), a
numeric variable's slope, one grouping term `(1 | donor)`. The sample table comes from `adata.obs` (the columns constant within
a sample) or from `sample_meta`; the cell graph from `adata.obsp["connectivities"]`; the counts from `adata.X`, a layer or
`adata.raw`.

Modules below `tl`: `model` (designs), `plan` (relabeling plans and draws), `composition`, `pseudobulk`, `shifts` (the distance
model), `noise` (the sampling-noise model), `gsd`, `graph` (kNN units, heat kernel, diffusion neighborhoods), `shiftmap`,
`density`, `anndata`; `cacoa._core` is the extension itself.

## Build and test

The package is a nanobind extension built from `core/` with scikit-build-core, and a thin layer of numpy, pandas, scipy and
formulaic on top of it. The core receives numbers only (design matrices, contrasts, integer codes, relabelings); the model
layer, the relabeling plan, the tables and the AnnData adapter live here.


On cbe.next with the host's BLAS (`BLA_VENDOR=FlexiBLAS`), or against the OpenBLAS of the scipy-openblas32 wheel
(`-C cmake.define.CACOA_BLAS_VENDOR=scipy`, the wheel route):

```sh
source env/activate.sh
cd python && uv pip install --no-build-isolation \
  -C cmake.define.CACOA_ARMADILLO_INCLUDE=$HOME/R/cacoa451/RcppArmadillo/include \
  -C cmake.define.CACOA_EIGEN_INCLUDE=$HOME/R/cacoa451/RcppEigen/include -C cmake.define.BLA_VENDOR=FlexiBLAS .
python -m pytest tests                      # CACOA_PHASE0=<phase0 dir> adds the conformance tests against R
```

The tests check every analysis against R on the phase-0 fixtures: the designs and plans of ten models, the composition (observed
results equal, p-values within Monte Carlo error), the distance model, gsd, the shift map and the density map (results equal to
R's from the same seed on the sim fixture; `tests/data/*` holds R's results, written by the `env/dump_*.R` scripts of the
project). Not ported: the robust and weighted fits of the distance model, the imputation of absent samples, the whole-factor
term tests, the other DE tests of R (edgeR, limma-voom, resampling); the gene programs' clustering differs from R's PAM on z-scores (precision-weighted correlation, k-medoids).
