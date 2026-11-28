## The counts read from a Seurat object are the raw counts, whichever version of SeuratObject is installed (versions before 5 name the
## argument `slot` and return the normalized data when given `layer`).

test_that("raw counts of a Seurat object are read from the counts layer", {
  skip_if_not_installed("Seurat")
  set.seed(1)
  cnt <- Matrix::Matrix(matrix(rpois(40 * 30, 2), 40, 30, dimnames = list(paste0("g", 1:40), paste0("c", 1:30))), sparse = TRUE)
  so <- suppressWarnings(Seurat::NormalizeData(Seurat::CreateSeuratObject(cnt), verbose = FALSE))
  so$sample.per.cell <- rep(c("s1", "s2", "s3"), each = 10); so@misc$assay.name <- "RNA"; so@misc$data.layer <- "data"
  cms <- expect_silent(cacoa:::extractRawCountMatrices.Seurat(so, transposed = FALSE))
  expect_equal(sum(vapply(cms, sum, numeric(1))), sum(cnt))
  expect_equal(as.matrix(cms$s2), as.matrix(cnt[, 11:20]))
  jc <- cacoa:::extractJointCountMatrix.Seurat(so, raw = TRUE, transposed = FALSE)
  expect_equal(as.matrix(jc), as.matrix(cnt))
  nd <- cacoa:::extractJointCountMatrix.Seurat(so, raw = FALSE, transposed = FALSE)
  expect_false(isTRUE(all.equal(as.matrix(nd), as.matrix(cnt))))        # the normalized layer is a different matrix
  expect_lt(max(nd), max(cnt))
  # values that are not whole numbers in the counts layer are reported
  expect_warning(cacoa:::seuratAssayData(suppressWarnings(Seurat::CreateSeuratObject(cnt * 0.5)), "counts", assay = "RNA"), "not whole numbers")
})

test_that("Seurat 5: split counts layers are joined, variable features are read from either assay class, the default layer is 'data'", {
  skip_if_not_installed("Seurat"); skip_if(utils::packageVersion("SeuratObject") < "5.0.0")
  set.seed(2)
  cnt <- Matrix::Matrix(matrix(rpois(50 * 30, 3), 50, 30, dimnames = list(paste0("g", 1:50), paste0("c", 1:30))), sparse = TRUE)
  so <- suppressWarnings(Seurat::CreateSeuratObject(cnt)); so$sample.per.cell <- rep(c("s1", "s2", "s3"), each = 10); so@misc$assay.name <- "RNA"
  so[["RNA"]] <- split(so[["RNA"]], f = so$sample.per.cell)                             # split layers: counts.s1, counts.s2, counts.s3
  expect_gt(length(SeuratObject::Layers(so[["RNA"]], search = "counts")), 1)
  cms <- cacoa:::extractRawCountMatrices.Seurat(so, transposed = FALSE)
  expect_equal(as.matrix(cms$s2), as.matrix(cnt[, 11:20]))
  jc <- cacoa:::extractJointCountMatrix.Seurat(so, raw = TRUE, transposed = FALSE)
  expect_equal(as.matrix(jc[rownames(cnt), colnames(cnt)]), as.matrix(cnt))
  so <- SeuratObject::JoinLayers(so)                                                     # the variable features of the joint matrix, as the v3 assay computes them
  so <- suppressWarnings(Seurat::NormalizeData(so, verbose = FALSE)); so <- suppressWarnings(Seurat::FindVariableFeatures(so, nfeatures = 20, verbose = FALSE))
  od <- cacoa:::extractOdGenes.Seurat(so, 10); expect_length(od, 10); expect_true(all(od %in% rownames(cnt)))
  # a v3-style assay (meta.features) gives the same list
  old <- getOption("Seurat.object.assay.version"); options(Seurat.object.assay.version = "v3"); on.exit(options(Seurat.object.assay.version = old))
  so3 <- suppressWarnings(Seurat::CreateSeuratObject(cnt)); so3@misc$assay.name <- "RNA"
  so3 <- suppressWarnings(Seurat::FindVariableFeatures(suppressWarnings(Seurat::NormalizeData(so3, verbose = FALSE)), nfeatures = 20, verbose = FALSE))
  expect_true(inherits(so3[["RNA"]], "Assay")); expect_equal(cacoa:::extractOdGenes.Seurat(so3, 10), od)
  expect_error(cacoa:::extractOdGenes.Seurat(suppressWarnings(Seurat::CreateSeuratObject(cnt)) %>% {.@misc$assay.name <- "RNA"; .}), "variance info")
  # the Cacoa object from a Seurat object: no warning about the data layer; the normalized layer is 'data'
  meta <- data.frame(row.names = c("s1", "s2", "s3"), group = c("a", "b", "a"))
  cao <- expect_silent(suppressMessages(Cacoa$new(so, sample.metadata = meta, sample.per.cell = so$sample.per.cell, cell.groups = setNames(factor(rep(c("t1", "t2"), 15)), colnames(cnt)), verbose = FALSE)))
  expect_equal(cao$data.object@misc$data.layer, "data")
  expect_equal(unname(cacoa:::extractSampleGroups(so, "s1", "other")), c("s1", "other", "other"))
})

test_that("a normalized matrix is refused on the count paths", {
  m <- Matrix::Matrix(matrix(runif(30 * 20), 30, 20, dimnames = list(paste0("c", 1:30), paste0("g", 1:20))), sparse = TRUE)
  attr(m, "raw") <- FALSE; attr(m, "sample.per.cell") <- factor(rep(c("s1", "s2"), each = 15))
  expect_error(cacoa:::extractRawCountMatrices.dgCMatrix(m), "normalized")
  attr(m, "raw") <- TRUE; attr(m, "sample.per.cell") <- NULL
  expect_error(cacoa:::extractRawCountMatrices.dgCMatrix(m), "sample per cell")
})
