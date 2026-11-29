## A SingleCellExperiment as input: the counts, the colData columns, the reducedDim embedding and the colPair graph give the
## same object as the count-matrix route, and the same results.
test_that("a SingleCellExperiment gives the results of the count matrix", {
  skip_if_not_installed("SingleCellExperiment")
  data(sim_cohort, package = "cacoa", envir = environment())
  s <- sim_cohort; cells <- colnames(s$counts)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = s$counts),
                                                    colData = data.frame(sample = s$sample.per.cell[cells], cell_type = s$cell.groups[cells], row.names = cells))
  SingleCellExperiment::reducedDim(sce, "UMAP") <- s$embedding[cells, ]
  SingleCellExperiment::colPair(sce, "knn") <- methods::as(s$graph[cells, cells], "CsparseMatrix")
  a <- suppressMessages(Cacoa$new(sce, sample.metadata = s$sample.meta, sample.per.cell = "sample", cell.groups = "cell_type", verbose = FALSE))
  b <- suppressMessages(Cacoa$new(s$counts, sample.metadata = s$sample.meta, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups,
                                  embedding = s$embedding, graph = s$graph, verbose = FALSE))
  expect_equal(nrow(a$embedding), length(cells)); expect_false(is.null(a$graph))
  for (o in list(a, b)) { suppressMessages(o$setModel(~ treatment, test = "treatment", verbose = FALSE)); o$estimateComposition(n.permutations = 99, verbose = FALSE) }
  expect_equal(a$test.results$coda$contrast$loadings$obs, b$test.results$coda$contrast$loadings$obs)
  expect_equal(a$test.results$coda$contrast$per_cell$pval, b$test.results$coda$contrast$per_cell$pval)
  expect_error(suppressMessages(Cacoa$new(sce, sample.metadata = s$sample.meta, verbose = FALSE)), "give sample.per.cell and cell.groups")
})
