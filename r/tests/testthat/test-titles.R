# Titles over combined panels sit over the first panel's box (ggplot's own title), not at the figure's left edge
test_that("titledPanels puts the overall title on the first panel and keeps each panel's own title as its subtitle", {
  p <- list(ggplot2::ggplot() + ggplot2::ggtitle("first"), ggplot2::ggplot() + ggplot2::ggtitle("second"), ggplot2::ggplot())
  q <- cacoa:::titledPanels(p, "overall")
  expect_equal(vapply(q, function(x) x$labels$title, character(1)), c("overall", " ", " "))   # the others: an empty line, boxes aligned
  expect_equal(q[[1]]$labels$subtitle, "first"); expect_equal(q[[2]]$labels$subtitle, "second"); expect_null(q[[3]]$labels$subtitle)
})
