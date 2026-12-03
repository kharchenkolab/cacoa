test_that("embedding panels: several color.by, the legend in the emptiest corner", {
  emb <- cbind(c(runif(200, 0, 0.5), runif(20, 0.8, 1), runif(20, 0.8, 1)), c(runif(200, 0.5, 1), runif(20, 0, 0.2), runif(20, 0.8, 1)))
  expect_equal(cacoa:::emptiestCorner(emb), c(0.01, 0.01))   # cells top left, top right and bottom right: bottom left is the empty corner
  emb2 <- cbind(runif(300), runif(300)); emb2 <- emb2[!(emb2[, 1] > 0.7 & emb2[, 2] > 0.75), ]           # top right empty
  expect_equal(cacoa:::emptiestCorner(emb2), c(0.99, 0.99))
  cao <- makeToyCacoa(n.per.group = c(A = 3, B = 3), cells.per.sample = 20, n.genes = 30)
  cao$embedding <- matrix(rnorm(2 * length(cao$cell.groups)), ncol = 2, dimnames = list(names(cao$cell.groups), NULL))
  expect_s3_class(cao$plotEmbedding(color.by = c("cell.groups", "group")), "ggplot")
  g <- cao$plotEmbedding(color.by = "group"); expect_s3_class(g, "ggplot")
  g <- cao$plotEmbedding(color.by = "cell.groups")   # labels as text with a white halo, no box
  lab <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), g$layers)
  expect_length(lab, 1); expect_equal(lab[[1]]$aes_params$bg.colour, "white")
  expect_false(any(vapply(g$layers, function(l) inherits(l$geom, "GeomLabelRepel"), logical(1))))
  expect_s3_class(ggplot2::ggplotGrob(g), "gtable")
})

test_that("labels move out of the corner of an inside key; nothing is added when the corner is free", {
  emb <- cbind(c(runif(300), 0.95), c(runif(300), 0.95))
  d <- data.frame(Group = factor(c("far", "corner")), x = c(0.5, 0.95), y = c(0.5, 0.95), Size = c(10, 10))
  g <- ggplot2::ggplot() + ggrepel::geom_text_repel(data = d, ggplot2::aes(x = .data$x, y = .data$y, label = .data$Group, size = .data$Size))
  g1 <- cacoa:::labelsAvoidCorner(g, emb, c(0.99, 0.99))   # the key in the upper right corner, over the label "corner"
  ld <- g1$layers[[1]]$data
  expect_gt(sum(ld$Group == ""), 50); expect_equal(sum(ld$Group != ""), 2)
  expect_true(all(ld$x[ld$Group == ""] > 0.7 & ld$y[ld$Group == ""] > 0.5))
  expect_identical(g1$layers[[1]]$geom_params$max.overlaps, Inf)
  expect_s3_class(ggplot2::ggplotGrob(g1), "gtable")
  g2 <- cacoa:::labelsAvoidCorner(g, emb, c(0.01, 0.01))   # lower left: no label there
  expect_equal(nrow(g2$layers[[1]]$data), 2)
})
