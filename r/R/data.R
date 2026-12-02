#' Small preprocessed conos panel
#'
#' Four pagoda2-processed samples (two control, two disease) used in the examples and tests.
#'
#' @format a list of four `Pagoda2` objects named by sample
#' @usage data(panel.preprocessed)
"panel.preprocessed"

#' A simulated cohort for the tutorials
#'
#' 1,200 cells of 9 cell types from 20 samples (10 treated, 10 control, with an age covariate), 800 genes, a cell embedding
#' and a cell graph: a thinned copy of the simulated data set of the package's quick start (six cell types differ in
#' abundance between the treatments, seven carry expression changes). The same data ship with the Python package
#' (`cacoa.datasets.sim_cohort()`), so both tutorials run on it and reach the same results.
#'
#' @format a list: `counts` (genes x cells sparse matrix of raw counts), `sample.meta` (data frame, one row per sample:
#'   `treatment`, `age`, ...), `sample.per.cell` and `cell.groups` (factors named by cell), `embedding` (cells x 2) and
#'   `graph` (cells x cells sparse 0/1 adjacency, symmetric)
#' @examples
#' data(sim_cohort)
#' cao <- Cacoa$new(sim_cohort$counts, sample.metadata = sim_cohort$sample.meta,
#'                  sample.per.cell = sim_cohort$sample.per.cell, cell.groups = sim_cohort$cell.groups,
#'                  embedding = sim_cohort$embedding, formula = ~ treatment + age,
#'                  test = "treatment", n.cores = 1)
#' cao$estimateComposition()
"sim_cohort"
