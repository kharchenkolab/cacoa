test_that("composition sensitivity: alternative covariate sets, jackknife and leave-one-out ranges", {
  cao <- makeToyCacoa(n.per.group = c(A = 6, B = 6), cells.per.sample = 40, n.genes = 60, n.cell.types = 4, shift = 1.5)
  # the toy's cell types repeat in the same order in every sample (equal compositions, zero loadings): draw them per sample, with
  # the first cell type more frequent in group B, so that the loadings and their jackknife errors are not degenerate
  set.seed(7); spc <- cao$sample.per.cell; isB <- cao$sample.meta[as.character(spc), "group"] == "B"
  cg <- vapply(seq_along(spc), function(i) sample(paste0("ct", 1:4), 1, prob = if (isB[i]) c(0.4, 0.2, 0.2, 0.2) else rep(0.25, 4)), "")
  cao$cell.groups <- factor(setNames(cg, names(spc)))
  res <- suppressMessages(cao$estimateCellLoadings(n.permutations = 49, verbose = FALSE))
  # the leave-one-out refits use the F-space contrast of the ILR fit: at the full data it is the stored loading
  m <- res$model; co <- qr.coef(qr(m$F), res$ilr); co[is.na(co)] <- 0
  l.full <- as.numeric(res$psi %*% as.numeric(as.numeric(m$contrast.F) %*% co))
  expect_equal(l.full, unname(res$contrast$loadings$obs), tolerance = 1e-8)
  s <- suppressMessages(cao$checkSensitivity(analysis = "composition", covariate.sets = list(unadjusted = ~ group, `plus batch` = ~ group + batch),
                                             n.permutations = 49, verbose = FALSE))
  expect_s3_class(s, "cacoaSensitivity")
  expect_identical(s$analysis, "composition"); expect_identical(s$effect, "loading")
  expect_equal(levels(s$table$model), c("current", "plus batch"))      # the stored model is "current" whatever it is called
  expect_true(all(c("estimate", "se.jk", "loo.min", "loo.max", "p", "padj") %in% names(s$table)))
  expect_equal(nrow(s$table), 2 * 4)
  cur <- s$table[s$table$model == "current", ]
  expect_equal(cur$estimate, unname(res$contrast$loadings$obs[cur$celltype]) / log(2), tolerance = 1e-8)   # loadings in log2
  expect_equal(cur$padj, unname(res$contrast$per_cell$padj[cur$celltype]))                                 # the stored test, same seed
  expect_true(all(is.finite(s$table$se.jk) & s$table$se.jk > 0))                                           # jackknife under every model
  expect_true(all(s$table$loo.min <= s$table$estimate + 1e-8 & s$table$loo.max >= s$table$estimate - 1e-8))
  expect_true(all(c("celltype", "verdict.magnitude", "verdict.significance", "band.lo", "band.hi") %in% names(s$summary)))
  expect_equal(nrow(s$summary), 4)
  expect_true(all(is.finite(s$summary$band.lo)))                                                            # the stored result's permutation band
  expect_identical(s, cao$test.results$composition.sensitivity)
  expect_output(print(s), "loading")
  expect_s3_class(cao$plotSensitivity(analysis = "composition"), "ggplot")
  expect_s3_class(cao$plotSensitivity(analysis = "composition", interval = "none"), "ggplot")
  g2 <- cao$plotSensitivity(analysis = "composition", max.types = 2)   # at most max.types panels, the rest named in the subtitle
  expect_equal(nlevels(g2$data$celltype), 2); expect_match(g2$labels$subtitle, "2 of 4 cell types")
  expect_equal(nlevels(cao$plotSensitivity(analysis = "composition", max.types = NULL)$data$celltype), 4)
  expect_false(grepl("of 4 cell types", cao$plotSensitivity(analysis = "composition")$labels$subtitle))   # all fit: no note
  # without the jackknife: no intervals, same estimates
  s0 <- suppressMessages(cao$checkSensitivity(analysis = "composition", covariate.sets = list(unadjusted = ~ group, `plus batch` = ~ group + batch),
                                              n.permutations = 49, jackknife = FALSE, verbose = FALSE, name = "cs0"))
  expect_true(all(is.na(s0$table$se.jk)))
  expect_equal(s0$table$estimate, s$table$estimate)
  # direct call
  s2 <- checkCompositionSensitivity(res$cnts, res$model, cao$sample.meta, formulas = list(current = ~ group), n.permutations = 29, seed = 1)
  expect_equal(nrow(s2$table), 4)
})

test_that("expression-shift sensitivity: jackknife intervals and leave-one-out ranges for every model", {
  cao <- makeToyCacoa(n.per.group = c(A = 6, B = 6), cells.per.sample = 40, n.genes = 80, shift = 1.5)
  cao$estimateExpressionShiftMagnitudes(n.permutations = 29, verbose = FALSE)
  s <- suppressWarnings(cao$checkSensitivity(covariate.sets = list(unadjusted = ~ group, `plus batch` = ~ group + batch), n.permutations = 29, verbose = FALSE))
  expect_identical(s$analysis, "expression.shifts"); expect_true(isTRUE(s$settings$jackknife))
  d <- s$table[s$table$effect == "shift", ]
  expect_equal(nrow(d), 4)
  expect_true(all(is.finite(d$se.jk)))
  expect_true(all(is.finite(d$loo.min) & is.finite(d$loo.max) & d$loo.min <= d$loo.max))
  expect_s3_class(cao$plotSensitivity(), "ggplot")
  expect_s3_class(cao$plotSensitivity(interval = "none"), "ggplot")
  s0 <- suppressWarnings(cao$checkSensitivity(covariate.sets = list(unadjusted = ~ group, `plus batch` = ~ group + batch), n.permutations = 29,
                                              jackknife = FALSE, verbose = FALSE, name = "s0"))
  d0 <- s0$table[s0$table$effect == "shift", ]
  expect_true(all(is.finite(d0$loo.min[d0$model == "current"])))                                   # the stored influence of the current model
  expect_equal(d0$estimate[d0$model == "current"], d$estimate[d$model == "current"])
})

test_that("sensitivity models keep the grouping terms of the model, and drop each one on its own", {
  cao <- makeToyCacoa(n.per.group = c(A = 8, B = 8), cells.per.sample = 40, n.genes = 60, n.cell.types = 3, shift = 1, seed = 4)
  meta <- cao$sample.meta; meta$site <- rep(c("s1", "s2", "s3", "s4"), 4); meta$age <- seq(20, 80, length.out = 16); cao$sample.meta <- meta
  cao$setModel(~ group + age + (1 | site), test = "group", verbose = FALSE)
  f <- cacoa:::sensitivityFormulas(cao$model, NULL, cao$sample.meta)
  expect_equal(names(f), c("unadjusted", "current", "minus (1 | site)"))   # "minus age" is the unadjusted model here
  expect_equal(deparse(f[["unadjusted"]]), "~group + (1 | site)")
  expect_equal(deparse(f[["minus (1 | site)"]]), "~group + age")
  expect_equal(cacoa:::formulaKey(f[["current"]]), "age+group+|site")
  # the models are built with the relabeling within sites, except the one without the grouping term
  suppressMessages(cao$estimateCellLoadings(n.permutations = 29, verbose = FALSE))
  s <- suppressMessages(cao$checkSensitivity(analysis = "composition", n.permutations = 29, jackknife = FALSE, verbose = FALSE))
  expect_true(all(c("current", "minus (1 | site)") %in% levels(s$table$model)))
  expect_equal(s$dropped, character(0))
})

test_that("a cell type with a single labeling under the current model is reported as not testable", {
  sh <- data.frame(celltype = rep(c("A", "B"), each = 2), model = rep(c("current", "alt"), 2), effect = "shift",
                   estimate = c(0.2, 0.25, 0.1, 0.1), estimate.norm = c(0.2, 0.25, 0.1, 0.1), p = c(0.01, 0.02, NA, 0.3),
                   padj = c(0.02, 0.03, NA, 0.3), n.perm.distinct = c(140, 293930, 1, 293930), stringsAsFactors = FALSE)
  s <- cacoa:::sensitivitySummary(sh, NULL); rownames(s) <- s$celltype
  expect_match(s["B", "verdict.magnitude"], "^not testable"); expect_equal(s["B", "verdict.significance"], "not testable")
  expect_false(grepl("not testable", s["A", "verdict"]))
  expect_equal(cacoa:::shortMagnitudeVerdict("not testable (no relabeling)"), "not testable")
})
