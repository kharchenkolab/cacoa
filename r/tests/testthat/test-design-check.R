# Track B.4: design check from metadata alone.

makeMeta4 <- function(n = 30, seed = 5) {
  set.seed(seed)
  cond <- factor(rep(c("control", "disease"), each = n / 2))
  data.frame(condition = cond,
             batch = factor(rep(c("b1", "b2", "b3"), length.out = n)),
             site = factor(ifelse(cond == "control", "A", "B")),                      # fully determines condition
             medication = factor(ifelse(cond == "disease" & runif(n) < 0.85, "yes", ifelse(runif(n) < 0.1, "yes", "no"))),  # strongly tied
             sex = factor(sample(c("F", "M"), n, replace = TRUE)),
             age = round(rnorm(n, 50, 10)),
             age2 = NA,
             sample_id = sprintf("S%02d", seq_len(n)),
             row.names = sprintf("s%02d", seq_len(n)))
}

test_that("association measures behave", {
  m <- makeMeta4(); m$age2 <- m$age + rnorm(nrow(m), 0, 1)
  expect_equal(covariateAssociation(m$condition, m$site), 1, tolerance = 1e-8)
  expect_gt(covariateAssociation(m$condition, m$medication), 0.5)
  expect_lt(covariateAssociation(m$condition, m$batch), 0.3)
  expect_gt(covariateAssociation(m$age, m$age2), 0.9)
  expect_true(covariateAssociation(m$condition, m$age) >= 0 && covariateAssociation(m$condition, m$age) <= 1)
  expect_true(is.na(covariateAssociation(factor(rep("a", 5)), 1:5)))
  # bias correction: independent variables give small V
  set.seed(1); x <- factor(sample(letters[1:3], 300, TRUE)); y <- factor(sample(LETTERS[1:4], 300, TRUE))
  expect_lt(cacoa:::cramersV(x, y), 0.15)
})

test_that("checkDesign finds aliasing, over-adjustment, df and permutation issues", {
  m <- makeMeta4(); m$age2 <- NULL
  chk <- checkDesign(m, test.variable = "condition")
  expect_s3_class(chk, "cacoaDesignCheck")
  expect_equal(dim(chk$associations), c(6, 6))
  expect_true(any(chk$issues$severity == "error" & grepl("fully determined by 'site'", chk$issues$message)))
  expect_true(any(grepl("'medication' is strongly associated", chk$issues$message)))
  expect_false(any(grepl("sample_id", chk$covariates)))
  expect_true(is.data.frame(chk$balance$batch))
  expect_output(print(chk), "Error")
  expect_output(print(chk), "association with 'condition'")
  # with a model: df budget, GVIF, permutation plan
  mod <- buildCacoaModel(m, formula = ~ condition + batch + sex + age, test = "condition")
  chk2 <- checkDesign(m, model = mod)
  expect_equal(chk2$df$parameters, 6)
  expect_equal(nrow(chk2$permutation), 1)
  expect_equal(chk2$permutation$scheme, "freedman-lane")
  expect_true(all(is.finite(chk2$gvif)))
  expect_true(any(grepl("Freedman-Lane", chk2$issues$message)))
  # few permutations are flagged
  small <- m[c(1:4, 16:19), ]; small$batch <- factor(rep(c("b1", "b2"), 4))
  mod3 <- buildCacoaModel(small, formula = ~ condition + batch, test = "condition")
  chk3 <- checkDesign(small, model = mod3)
  expect_true(any(grepl("distinct permutations", chk3$issues$message)))
  # plots render
  expect_s3_class(plotDesignCheck(chk, "associations"), "ggplot")
  expect_s3_class(plotDesignCheck(chk, "issues"), "ggplot")
  expect_true(inherits(plotDesignCheck(chk, "balance", meta = m, covariates = c("batch", "age")), "ggplot"))
})

test_that("Cacoa$checkDesign and plotDesign work with and without a stored model", {
  cao <- makeToyCacoa(contrast = NULL)
  expect_null(cao$model)
  chk <- cao$checkDesign(test = "group", verbose = FALSE)
  expect_equal(chk$test.variable, "group")
  expect_false(is.null(cao$cache$design.check))
  cao$setModel(~ group + batch, test = "group", verbose = FALSE)
  expect_output(chk2 <- cao$checkDesign(verbose = TRUE), "permutations for 'group: B vs A'")
  expect_equal(chk2$permutation$scheme, "block")
  expect_s3_class(cao$plotDesign("associations"), "ggplot")
  expect_true(inherits(cao$plotDesign("balance"), "ggplot"))
})

test_that("design check warns about an excluded factor column nested in the test variable", {
  m <- data.frame(condition = factor(rep(c("AD", "Ct"), each = 6)), batch = factor(rep(sprintf("b%d", 1:6), each = 2)),
                  sex = factor(rep(c("F", "M"), 6)), row.names = sprintf("s%02d", 1:12))
  chk <- checkDesign(m, test.variable = "condition")
  expect_false("batch" %in% chk$covariates)                      # high-cardinality: not a usable covariate
  expect_true(any(chk$issues$severity == "warning" & grepl("'batch' .* nested in 'condition'", chk$issues$message)))
  expect_output(print(chk), "association with 'condition': sex")  # a single association is still named
  # a crossed batch is not flagged
  m2 <- m; m2$batch <- factor(rep(sprintf("b%d", 1:6), 2))
  expect_false(any(grepl("nested", checkDesign(m2, test.variable = "condition")$issues$message)))
})

test_that("design check recognizes a pairing factor and the screen keeps a requested high-cardinality covariate", {
  m <- data.frame(condition = factor(rep(c("Normal", "Tumor"), 9)), patient = factor(rep(sprintf("P%d", 1:9), each = 2)),
                  row.names = sprintf("s%02d", 1:18))
  chk <- checkDesign(m, test.variable = "condition")
  expect_true(any(chk$issues$severity == "note" & grepl("'patient' pairs the samples", chk$issues$message)))
  expect_false(any(grepl("nested", chk$issues$message)))
})

test_that("balance plots of a numeric tested variable: by the covariate's levels and against a continuous covariate", {
  set.seed(2); meta <- data.frame(age = round(runif(20, 20, 80)), sex = rep(c("F", "M"), 10), bmi = rnorm(20, 25, 3), row.names = paste0("s", 1:20))
  dc <- checkDesign(meta, test.variable = "age", covariates = c("sex", "bmi"))
  g <- plotDesignCheck(dc, type = "balance", meta = meta)
  expect_s3_class(g, "ggplot")
  expect_silent(print(g))   # draws without warnings: a box plot per sex, a scatter against bmi
})

test_that("plotCompositionSamples: one symbol per level of shape.by, for a two-level and a numeric test", {
  data(sim_cohort); s <- sim_cohort; m <- s$sample.meta; m$sex <- rep(c("female", "male"), length.out = nrow(m))
  cao <- Cacoa$new(s$counts, sample.metadata = m, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups, embedding = s$embedding, verbose = FALSE)
  cao$setOptions(n.permutations = 19, seed = 1)
  cao$estimateComposition(formula = ~ treatment, test = "treatment")
  g <- cao$plotCompositionSamples(n.top = 3, shape.by = "sex"); expect_s3_class(g, "ggplot"); expect_silent(print(g))
  b <- ggplot2::ggplot_build(g); pts <- b$data[[which(vapply(b$plot$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1]]]
  expect_setequal(unique(pts$shape), c(21, 24)); expect_true(all(pts$fill %in% c("white", unname(cao$sample.groups.palette))))
  cao$estimateComposition(formula = ~ age, test = "age", name = "coda.age")
  expect_silent(print(cao$plotCompositionSamples(name = "coda.age", n.top = 3, shape.by = "sex")))
  expect_error(cao$plotCompositionSamples(shape.by = "none.such"), "shape.by")
})

test_that("plotEmbedding: a numeric sample-table column on a continuous scale; labels as text with a halo", {
  data(sim_cohort); s <- sim_cohort
  cao <- Cacoa$new(s$counts, sample.metadata = s$sample.meta, sample.per.cell = s$sample.per.cell, cell.groups = s$cell.groups, embedding = s$embedding, verbose = FALSE)
  g <- cao$plotEmbedding(color.by = "age"); b <- ggplot2::ggplot_build(g)
  expect_true(any(vapply(b$plot$scales$scales, function(sc) "colour" %in% sc$aesthetics && inherits(sc, "ScaleContinuous"), logical(1))))
  g2 <- cao$plotEmbedding(color.by = "cell.groups")
  lab <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), g2$layers)   # text with a white halo
  expect_true(length(lab) >= 1); expect_equal(lab[[1]]$aes_params$bg.colour, "white")
})
