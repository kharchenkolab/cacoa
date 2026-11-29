# The functional layer: the generics give the methods' results, on a Cacoa object and on a count matrix with the constructor's arguments.

test_that("the generics equal the methods, on the object and from a count matrix", {
  cao <- makeToyCacoa(n.per.group = c(A = 4, B = 4), cells.per.sample = 30, n.genes = 60, n.cell.types = 3, shift = 1.5)
  r.m <- cao$estimateComposition(n.permutations = 49, verbose = FALSE)
  r.f <- estimateComposition(cao, n.permutations = 49, verbose = FALSE)
  expect_equal(r.f$contrast$loadings$obs, r.m$contrast$loadings$obs); expect_equal(r.f$contrast$per_cell$pval, r.m$contrast$per_cell$pval)
  cm <- Matrix::t(cao$data.object); attr(cm, "raw") <- NULL; attr(cm, "sample.per.cell") <- NULL   # genes x cells, as a user holds it
  r.x <- suppressMessages(estimateComposition(cm, sample.per.cell = cao$sample.per.cell, cell.groups = cao$cell.groups, sample.metadata = cao$sample.meta,
                                              contrast = c("group", "B", "A"), n.permutations = 49, verbose = FALSE))
  expect_equal(r.x$contrast$loadings$obs, r.m$contrast$loadings$obs)
  s.m <- cao$estimateExpressionShifts(n.permutations = 49, seed = 1, verbose = FALSE)
  s.f <- estimateExpressionShifts(cao, n.permutations = 49, seed = 1, verbose = FALSE)
  expect_equal(s.f$results$estimate, s.m$results$estimate)
  expect_true(inherits(asCacoa(cao), "Cacoa"))
  expect_error(suppressMessages(estimateComposition(cm)))
})

test_that("loadExampleData fetches from a file:// URL into the cache and reads the list; the cached copy is reused", {
  src <- Sys.getenv("CACOA_TUTORIAL_DATA", "/scratch/users/peter.kharchenko/cacoa-dev/examples/tutorial_data")
  skip_if_not(file.exists(file.path(src, "pf_tutorial.rds")), "pf_tutorial.rds not built")
  d <- tempfile("cache"); pf <- suppressMessages(loadExampleData("pf", dir = d, url = paste0("file://", src)))
  expect_true(file.exists(file.path(d, "pf_tutorial.rds"))); expect_setequal(names(pf), c("counts", "sample.meta", "sample.per.cell", "cell.groups", "embedding", "graph", "source"))
  expect_gt(ncol(pf$counts), 10000); expect_equal(nrow(pf$counts), 2000); expect_equal(nrow(pf$sample.meta), 22); expect_equal(colnames(pf$counts), names(pf$sample.per.cell))
  pf2 <- loadExampleData("pf", dir = d, url = "file:///nowhere"); expect_identical(dim(pf2$counts), dim(pf$counts))   # cached: no download
  expect_error(loadExampleData("pf", dir = tempfile(), url = "file:///nowhere"), "could not download|cannot open")
})
