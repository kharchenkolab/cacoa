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
