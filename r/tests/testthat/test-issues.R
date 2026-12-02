# Regressions of problems reported on GitHub (and found while reproducing them for the lm2 release).

simSeurat <- function(split.graph = TRUE) {   # sim_cohort as a Seurat object; RNA_nn only within cell types (one component each)
  skip_if_not_installed("SeuratObject")
  data(sim_cohort, envir = environment()); s <- sim_cohort; cells <- colnames(s$counts)
  so <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = s$counts))
  G <- methods::as(s$graph, "CsparseMatrix"); dimnames(G) <- list(cells, cells)
  same <- outer(as.character(s$cell.groups[cells]), as.character(s$cell.groups[cells]), "==")
  so[["RNA_nn"]] <- SeuratObject::as.Graph(Matrix::drop0(if (split.graph) G * same else G)); so[["AAA_snn"]] <- SeuratObject::as.Graph(G)
  nm <- s$counts %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(s$counts)); nm@x <- log1p(nm@x); dimnames(nm) <- dimnames(s$counts)
  so[["RNA"]]$data <- nm
  list(so = so, s = s)
}

test_that("a Seurat graph with several components is kept, and the maps run on it (#21)", {
  x <- simSeurat()
  expect_message(cao <- Cacoa$new(x$so, sample.metadata = x$s$sample.meta, sample.per.cell = x$s$sample.per.cell, cell.groups = x$s$cell.groups,
                                  embedding = x$s$embedding, graph.name = "RNA_nn", verbose = FALSE), "9 connected components")
  expect_equal(cao$data.object@misc$graph.name, "RNA_nn")
  cao$setOptions(n.permutations = 9, seed = 1); cao$setModel(~ treatment, test = "treatment", verbose = FALSE)
  expect_no_error(cao$estimateDensityMap(adjust.method = "max-t", verbose = FALSE))
  expect_no_error(cao$estimateShiftMap(verbose = FALSE))
})
