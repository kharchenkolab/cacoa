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

test_that("a sample table that does not match the cells: samples without a row are left out, rows without cells dropped (#28)", {
  data(sim_cohort); s <- sim_cohort
  meta.sub <- s$sample.meta[-(1:3), , drop = FALSE]   # three samples with cells but no row
  expect_warning(cao <- Cacoa$new(s$counts, sample.metadata = meta.sub, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups,
                                  embedding = s$embedding, verbose = FALSE), "have no row in sample.metadata; their cells are left out: S01, S02, S03")
  expect_equal(sum(is.na(cao$sample.per.cell)), sum(s$sample.per.cell %in% c("S01", "S02", "S03")))
  cao$setOptions(n.permutations = 9, seed = 1); cao$setModel(~ treatment, test = "treatment", verbose = FALSE)
  expect_no_error(cao$estimateComposition())
  meta.extra <- rbind(s$sample.meta, data.frame(treatment = c("control", "treated"), age = c(50, 60), row.names = c("X1", "X2")))
  expect_message(cao2 <- Cacoa$new(s$counts, sample.metadata = meta.extra, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups,
                                   embedding = s$embedding, graph = s$graph, formula = ~ treatment, test = "treatment", verbose = FALSE),
                 "no cells and are dropped: X1, X2")
  expect_false(any(c("X1", "X2") %in% rownames(cao2$sample.meta)))
  cao2$setOptions(n.permutations = 9, seed = 1)
  expect_no_error(cao2$estimateComposition()); expect_no_error(cao2$estimateDensityMap(verbose = FALSE))
  expect_error(Cacoa$new(s$counts, sample.metadata = data.frame(treatment = "a", row.names = "Z"), sample.per.cell = s$sample.per.cell,
                         cell.groups = s$cell.groups, verbose = FALSE), "none of the samples")
})

test_that("samples sharing no cell type are left out of the joint distance, not given impossible R2 (found with #51)", {
  data(sim_cohort); s <- sim_cohort   # few cells per sample and type: many pairs share no cell type
  cao <- Cacoa$new(s$counts, sample.metadata = s$sample.meta, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups,
                   embedding = s$embedding, verbose = FALSE)
  cao$setOptions(n.permutations = 19, seed = 1)
  expect_message(sc <- cao$screenCovariates(covariates = c("treatment", "age")), "left out of the joint expression distance")
  r <- sc$table; r <- r[r$celltype == "all cell types", ]
  expect_true(all(r$R2 <= 1 & r$R2 >= 0, na.rm = TRUE)); expect_true(all(r$R2.adj <= 1, na.rm = TRUE))
  D <- matrix(c(0, 1, NA, 1, 0, NA, NA, NA, 0), 3, dimnames = list(letters[1:3], letters[1:3]))
  expect_true(is.na(additiveCompletion(D)[1, 3]))   # no quadruple: missing, not -1
  expect_error(dropIncompleteSamples(additiveCompletion(D)), "too few samples")
})

test_that("a Seurat object without normalized data gives a clear error (#29)", {
  x <- simSeurat(split.graph = FALSE); so <- x$so
  so[["RNA"]]$data <- NULL
  cao <- Cacoa$new(so, sample.metadata = x$s$sample.meta, sample.per.cell = x$s$sample.per.cell, cell.groups = x$s$cell.groups,
                   embedding = x$s$embedding, graph.name = "RNA_nn", verbose = FALSE)
  expect_error(extractJointCountMatrix(cao$data.object, raw = FALSE), "NormalizeData")
})
