# the encoding of a sample-table variable decides how plots and models treat it, never the number of its values

test_that("variableKind follows the encoding", {
  expect_equal(cacoa:::variableKind(c(1L, 2L, 3L)), "continuous")
  expect_equal(cacoa:::variableKind(c(0.5, 1.5)), "continuous")
  expect_equal(cacoa:::variableKind(c("a", "b")), "categorical")
  expect_equal(cacoa:::variableKind(c(TRUE, FALSE)), "categorical")
  expect_equal(cacoa:::variableKind(factor(1:3)), "categorical")
  expect_equal(cacoa:::variableKind(factor(c("l", "h"), levels = c("l", "h"), ordered = TRUE)), "ordinal")
})

test_that("plotEmbedding: a number with few values is a color scale, an ordinal gets ordered colors, many levels no legend", {
  cao <- makeToyCacoa(n.per.group = c(A = 8, B = 8), cells.per.sample = 10, n.genes = 30)
  cao$embedding <- matrix(rnorm(2 * length(cao$cell.groups)), ncol = 2, dimnames = list(names(cao$cell.groups), NULL))
  s <- rownames(cao$sample.meta)
  cao$sample.meta$pool <- rep(1:3, length.out = length(s))
  cao$sample.meta$dose <- factor(rep(c("low", "mid", "high"), length.out = length(s)), levels = c("low", "mid", "high"), ordered = TRUE)
  cao$sample.meta$donor <- factor(sprintf("d%02d", seq_along(s)))
  cao$sample.meta$site <- factor(rep(c("z", "a"), length.out = length(s)), levels = c("z", "a"))
  b <- ggplot2::ggplot_build(cao$plotEmbedding(color.by = "pool"))
  expect_true(any(vapply(b$plot$scales$scales, function(sc) "colour" %in% sc$aesthetics && sc$is_discrete() == FALSE, logical(1))))
  g <- cao$plotEmbedding(color.by = "dose"); b <- ggplot2::ggplot_build(g)
  sc <- b$plot$scales$get_scales("colour"); expect_equal(sc$get_limits(), c("low", "mid", "high"))
  expect_equal(unname(sc$map(c("low", "high"))), unname(cacoa:::orderedColors(c("low", "mid", "high"))[c("low", "high")]))
  g <- cao$plotEmbedding(color.by = "site"); expect_equal(ggplot2::ggplot_build(g)$plot$scales$get_scales("colour")$get_limits(), c("z", "a"))
  g <- cao$plotEmbedding(color.by = "donor")                                           # 16 levels: no legend, the groups labeled
  expect_equal(g$theme$legend.position, "none"); expect_true(any(vapply(g$layers, function(l) inherits(l$geom, "GeomLabelRepel"), logical(1))))
})

test_that("plotSampleDistanceMatrix: a numeric shape is an error, many levels hide the legend", {
  set.seed(1); x <- matrix(rnorm(16 * 3), 16); rownames(x) <- sprintf("s%02d", 1:16)
  d <- as.matrix(dist(x)); n.cells <- setNames(rep(50, 16), rownames(x))
  expect_error(cacoa:::plotSampleDistanceMatrix(d, n.cells.per.samp = n.cells, shape.labels = setNames(rep(1:2, 8), rownames(x))),
               "shapes need categories")
  g <- cacoa:::plotSampleDistanceMatrix(d, n.cells.per.samp = n.cells, shape.labels = setNames(factor(rep(1:2, 8)), rownames(x)))
  expect_s3_class(g, "ggplot")
  g <- cacoa:::plotSampleDistanceMatrix(d, n.cells.per.samp = n.cells, sample.labels = setNames(factor(rownames(x)), rownames(x)))
  expect_null(ggplot2::get_guide_data(g, "colour"))                                    # 16 levels: no legend
  g <- cacoa:::plotSampleDistanceMatrix(d, n.cells.per.samp = n.cells, sample.labels = setNames(rep(1:3, length.out = 16), rownames(x)))
  expect_s3_class(ggplot2::ggplot_build(g)$plot$scales$get_scales("colour"), "ScaleContinuous")
})

test_that("designIssues: a note for a number with 3-5 values, none for two or a factor", {
  meta <- data.frame(dx = factor(rep(c("C", "D"), 10)), batch = rep(1:4, 5), two = rep(c(0, 1, 1, 0), 5), row.names = sprintf("s%02d", 1:20))
  iss <- buildCacoaModel(meta, formula = ~ dx + batch + two, test = "dx")$issues
  expect_true(any(grepl("'batch' is numeric with 4 values", iss$message)))
  expect_false(any(grepl("'two' is numeric", iss$message)))
  meta$batch <- factor(meta$batch)
  iss <- buildCacoaModel(meta, formula = ~ dx + batch, test = "dx")$issues
  expect_false(any(grepl("is numeric with", iss$message)))
})
