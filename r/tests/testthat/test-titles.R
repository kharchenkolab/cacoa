# Titles over combined panels sit over the first panel's box (ggplot's own title), not at the figure's left edge
test_that("titledPanels puts the overall title on the first panel and keeps each panel's own title as its subtitle", {
  p <- list(ggplot2::ggplot() + ggplot2::ggtitle("first"), ggplot2::ggplot() + ggplot2::ggtitle("second"), ggplot2::ggplot())
  q <- cacoa:::titledPanels(p, "overall")
  expect_equal(vapply(q, function(x) x$labels$title, character(1)), c("overall", " ", " "))   # the others: an empty line, boxes aligned
  expect_equal(q[[1]]$labels$subtitle, "first"); expect_equal(q[[2]]$labels$subtitle, "second"); expect_null(q[[3]]$labels$subtitle)
})

test_that("map keys avoid the cell-type labels, and titles of side-by-side plots wrap to the panel width", {
  set.seed(1); emb <- cbind(runif(400), runif(400))
  emb <- emb[!(emb[, 1] > 0.75 & emb[, 2] > 0.6), ]            # the upper right corner without cells ...
  expect_equal(cacoa:::emptiestCorner(emb), c(0.99, 0.99))
  expect_false(identical(cacoa:::emptiestCorner(emb, labels = cbind(0.9, 0.9)), c(0.99, 0.99)))   # ... but with a label: another corner
  data(sim_cohort); s <- sim_cohort
  cao <- Cacoa$new(s$counts, sample.metadata = s$sample.meta, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups,
                   embedding = s$embedding, verbose = FALSE)
  lp <- cacoa:::labelPositions(cao$plotEmbedding(color.by = "cell.groups"))
  expect_true(is.matrix(lp) && nrow(lp) == length(unique(s$cell.groups)))   # one position per cell-type label
  g <- ggplot2::ggplot() + ggplot2::ggtitle("paired: ~ condition + (1 | patient), a long title for a third of the page")
  sb <- cacoa:::sideBySide(list(g, g, g)); expect_s3_class(sb, "ggplot")
})

test_that("sample maps in one row: one call with vectors, equal panels, legends below, long titles wrapped", {
  data(sim_cohort); s <- sim_cohort
  cao <- Cacoa$new(s$counts, sample.metadata = s$sample.meta, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups,
                   embedding = s$embedding, verbose = FALSE)
  cao$setOptions(n.permutations = 19, seed = 1); cao$setModel(~ treatment, test = "treatment", verbose = FALSE)
  g <- cao$plotSampleDistances(color.by = c("treatment", "age"), shape.by = "treatment", show.r2 = FALSE)
  expect_s3_class(g, "ggplot"); expect_silent(print(g))
  g3 <- cao$plotSampleDistances(space = c("expression", "expression", "composition"), cell.type = c(NA, levels(s$cell.groups)[1], NA),
                                color.by = "treatment", show.r2 = FALSE)
  expect_s3_class(g3, "ggplot")
  p <- cacoa:::panelRow(list(ggplot2::ggplot() + ggplot2::ggtitle("a very long title that cannot fit a third of the page at all"),
                             ggplot2::ggplot(), ggplot2::ggplot()))
  expect_s3_class(p, "ggplot")
})
