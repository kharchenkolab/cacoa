# cacoa (R)

Case-control analysis of single-cell data across the samples of two or more conditions: cell-type composition,
expression shifts per cell type, the cluster-free density and expression-shift maps, differential expression and
enrichment, with the sensitivity of each result to the samples and the covariates. The methods are described in the
preprint [Petukhov et al., 2022](https://doi.org/10.1101/2022.03.15.484475); the analyses of the paper are reproduced
in [cacoaAnalysis](https://github.com/kharchenkolab/cacoaAnalysis).

The package is the R interface of a C++ core shared with the [Python package](../python/); both draw the same
relabelings and neighborhoods from the same seed.

**Documentation: [kharchenkolab.github.io/cacoa/r](https://kharchenkolab.github.io/cacoa/r/)**: the
[quick start](https://kharchenkolab.github.io/cacoa/r/articles/quickstart.html) (a real data set downloaded on demand,
every analysis in order) and the [reference](https://kharchenkolab.github.io/cacoa/r/reference/index.html).

**Example notebooks** on complete data sets, in
[cacoaAnalysis/examples](https://github.com/kharchenkolab/cacoaAnalysis/tree/lm2/examples):
[pf](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/pf/pf_cacoa.md) (a covariate that cannot be
adjusted for; maps on two cell graphs),
[scc](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/scc/scc_cacoa.md) (a paired design),
[sle](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/sle/sle_cacoa.md) (covariates and a processing
cohort), [onek1k](https://github.com/kharchenkolab/cacoaAnalysis/blob/lm2/examples/onek1k/onek1k_cacoa.md) (a continuous
tested variable), and three more.

## Installation

From GitHub (the repository holds the core next to the package; `build = FALSE` installs from the checkout, where the
build finds it):

```r
install.packages("remotes")
remotes::install_github("kharchenkolab/cacoa", subdir = "r", build = FALSE)
```

The build needs a C++17 compiler and the headers of RcppArmadillo and RcppEigen (installed as dependencies). Optional
analyses need Bioconductor packages, installed on demand:

```r
BiocManager::install(c("DESeq2", "edgeR", "limma", "clusterProfiler", "DOSE", "enrichplot", "fgsea"))
```

A self-contained source tarball (`tools/sync_core.sh`, then `R CMD build r`) is what releases and CRAN use.

## One model, every analysis

A `Cacoa` object holds the data (a Seurat object, a Conos object or a count matrix), the cell annotation, the sample
of each cell and a sample table with the covariates. The model is one formula over the sample table and the variable
(or contrast) under test; it is set once and every analysis uses it, including the randomization of the samples that
gives the p-values (whole samples are relabeled, within the groups of a `(1 | group)` term if there is one).

```r
library(cacoa)
cao <- Cacoa$new(seu, sample.metadata = sample.meta, sample.per.cell = seu$sample, cell.groups = seu$celltype,
                 formula = ~ condition + age, test = "condition", graph.name = "RNA_nn", n.cores = 8)
```

Each analysis is one call that stores its result, and a paired plot:

```r
cao$estimateComposition()        # which cell types change in abundance
cao$plotComposition()
```

```r
cao$estimateExpressionShifts()   # how far each cell type's expression moves
cao$plotExpressionShifts()
```

```r
cao$estimateDensityMap()         # where cells of one condition are denser, on the cell graph
cao$plotDensityMap()
cao$estimateShiftMap()           # where expression moves
cao$plotShiftMap()
```

```r
cao$estimateDEPerCellType()      # DESeq2 on the pseudobulk, the same design
cao$plotDECounts()
```

```r
cao$checkSensitivity()           # the results under alternative adjustment sets and with each sample left out
cao$plotSensitivity()
```

`test` names a variable (`"condition"`), a comparison (`"condition: treated vs control"`) or the slope of a numeric
covariate (`"age"`); `formula` adds the covariates and grouping terms. Every `estimate*()` stores its result in
`cao$test.results`; the paired `plot*()` draws it.

### Inputs

| input | constructor |
|---|---|
| Seurat object `so` (raw counts in the `counts` layer, a cell graph for the maps) | `Cacoa$new(so, ..., graph.name = "RNA_nn", data.layer = "data")` |
| Conos object `con` (its joint graph and embedding serve the maps and the plots) | `Cacoa$new(con, ...)` |
| count matrix `cm` (genes x cells, raw counts) | `Cacoa$new(cm, ..., embedding = emb)`; the maps need a graph object |
| no expression data (composition only) | `Cacoa$new(NULL, ...)` |

All take `sample.metadata` (one row per sample), `sample.per.cell` and `cell.groups` (vectors named by cell), `formula`
and `test`; `embedding` (cells x 2) serves the plots.

## More

- `loadExampleData("ms")` downloads the quick start's data set (the cortex of Schirmer et al. 2019, multiple sclerosis
  lesions against control tissue, thinned); `data(sim_cohort)` is a small simulated cohort for the examples and the tests.
- `NEWS.md` lists the changes of this branch, including the renamed methods (the former names remain as aliases).

## Citation

Petukhov V, Igolkina A, Rydbirk R, Mei S, Christoffersen L, Khodosevich K, Kharchenko PV. Case-control analysis of
single-cell RNA-seq studies. bioRxiv 2022.03.15.484475; doi: https://doi.org/10.1101/2022.03.15.484475
