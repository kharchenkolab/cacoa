# Package-level sanity: compiled entry points are registered and permutation code is deterministic.

test_that("compiled entry points are registered", {
  ns <- asNamespace("cacoa")
  for (f in c("fit_and_randomize", "estimateExpressionShiftsPairsLM", "clusterFreeGeneMat",
              "mapIds", "applyMedianFilterES", "adjustedZScoresMaxStat", "estimateCorrelationDistance")) {
    expect_true(exists(f, envir = ns, inherits = FALSE), info = f)
  }
  for (f in c("clusterFreeZScoreMat", "estimateClusterFreeExpressionShiftsC", "estimateClusterFreeExpressionShiftsInfo")) {
    expect_false(exists(f, envir = ns, inherits = FALSE), info = f)                   # not called from R; removed in lm2
  }
  expect_false(exists("fit_with_focusing", envir = ns, inherits = FALSE))
  expect_false(exists("fl_fwl_cpp", envir = ns, inherits = FALSE))                      # folded into fit_and_randomize (Z argument)
  expect_false(exists("pca_project", envir = ns, inherits = FALSE))
})

test_that("estimateCorrelationDistance matches 1 - cor", {
  set.seed(1); a <- rnorm(30); b <- rnorm(30)
  expect_equal(cacoa:::estimateCorrelationDistance(a, b, TRUE), 1 - cor(a, b))
  expect_equal(cacoa:::estimateCorrelationDistance(a, b, FALSE), 1 - sum(a * b) / sqrt(sum(a^2) * sum(b^2)))
})

test_that("fit_and_randomize is deterministic for a given permutation matrix and independent of thread count", {
  set.seed(2)
  n <- 24; X <- cbind(1, rep(0:1, each = n / 2), rnorm(n)); Y <- matrix(rnorm(n * 6), n, 6)
  ctr <- c(0, 1, 0)
  P1 <- replicate(99, sample.int(n)); P2 <- replicate(99, sample.int(n))
  run <- function(P, cores) cacoa:::fit_and_randomize(X, Y, ctr, n_randomizations = 99, return_sampled_stats = TRUE, n_cores = cores, perm_matrix = P)
  r1 <- run(P1, 1L); r4 <- run(P1, 4L); r2 <- run(P2, 1L)
  expect_equal(r1$sampled_stats, r4$sampled_stats)
  expect_equal(r1$p_value, r4$p_value)
  expect_false(isTRUE(all.equal(r1$sampled_stats, r2$sampled_stats)))
  expect_error(cacoa:::fit_and_randomize(X, Y, ctr, n_randomizations = 9), "perm_matrix is required")
  # OLS coefficients agree with lm
  expect_equal(unname(r1$coef[, 1]), unname(coef(lm(Y[, 1] ~ X - 1))), tolerance = 1e-10)
})

test_that("fit_and_randomize works with zero permutations and a non-empty nuisance matrix (B6)", {
  set.seed(3)
  n <- 20; X <- cbind(rep(0:1, each = n / 2)); Z <- cbind(1, rnorm(n)); Y <- matrix(rnorm(n * 3), n, 3)
  res <- cacoa:::fit_and_randomize(X, Y, contrast = 1, Z = Z, n_randomizations = 0, return_sampled_stats = TRUE)
  expect_length(res$stat, 3)
  expect_true(all(is.finite(res$stat)))
  expect_null(res$sampled_stats)
})

test_that("performLMPermutations honours set.seed through the seed argument", {
  set.seed(4)
  n <- 16; meta <- data.frame(group = factor(rep(c("A", "B"), each = n / 2)), row.names = paste0("s", 1:n))
  des <- cacoa:::buildDesignMatrices(meta, contrast = c("group", "B", "A"), formula = ~ group)
  Y <- matrix(rnorm(n * 4), n, 4)
  set.seed(5); r1 <- cacoa:::performLMPermutations(des, Y, perm.method = "block", n.permutations = 49)
  set.seed(5); r2 <- cacoa:::performLMPermutations(des, Y, perm.method = "block", n.permutations = 49)
  expect_equal(r1$pval, r2$pval)
  r3 <- cacoa:::performLMPermutations(des, Y, perm.method = "block", n.permutations = 49, seed = 7)
  r4 <- cacoa:::performLMPermutations(des, Y, perm.method = "block", n.permutations = 49, seed = 7)
  expect_equal(r3$stats.perm, r4$stats.perm)
})

test_that("pseudobulkFromCounts equals pseudobulkPerCellType on the split matrices", {
  set.seed(11); n.cells <- 300; n.genes <- 120
  cells <- paste0("c", seq_len(n.cells)); genes <- paste0("g", seq_len(n.genes))
  cm <- Matrix::rsparsematrix(n.cells, n.genes, density = 0.15, rand.x = function(k) rpois(k, 3) + 1); dimnames(cm) <- list(cells, genes)
  spc <- setNames(factor(sample(paste0("s", 1:6), n.cells, replace = TRUE)), cells)
  cg <- setNames(factor(sample(c("A", "B", "C"), n.cells, replace = TRUE, prob = c(0.5, 0.3, 0.2))), cells)
  cg <- cg[-(1:5)]                                   # cells outside cell.groups are not part of the pseudobulk
  samples <- c("s1", "s2", "s3", "s4", "s6")          # one sample left out, as when it is absent from the sample metadata
  cms <- lapply(sccore::sn(samples), function(s) cm[names(spc)[spc == s], , drop = FALSE])
  for (mc in c(10, 1, 0)) {
    a <- pseudobulkPerCellType(cms, cell.groups = cg, sample.per.cell = spc, min.cells.per.sample = mc, min.gene.frac = 0.05)
    b <- pseudobulkFromCounts(cm, cells.are.rows = TRUE, cell.groups = cg, sample.per.cell = spc, samples = samples, min.cells.per.sample = mc, min.gene.frac = 0.05)
    expect_identical(b$genes, a$genes); expect_identical(b$scale, a$scale); expect_equal(b$n.cells, a$n.cells)
    for (ct in names(a$cm.per.type)) expect_identical(b$cm.per.type[[ct]], a$cm.per.type[[ct]])
    expect_identical(b$det.frac, a$det.frac)
    bt <- pseudobulkFromCounts(Matrix::t(cm), cells.are.rows = FALSE, cell.groups = cg, sample.per.cell = spc, samples = samples, min.cells.per.sample = mc, min.gene.frac = 0.05)
    expect_identical(bt$cm.per.type, b$cm.per.type)
  }
  g2 <- c("g5", "g7", "absent"); a2 <- pseudobulkPerCellType(cms, cg, spc, genes = g2); b2 <- pseudobulkFromCounts(cm, TRUE, cg, spc, samples, genes = g2)
  for (ct in names(a2$cm.per.type)) expect_identical(b2$cm.per.type[[ct]], a2$cm.per.type[[ct]])
})

test_that("transposeCountsSubset equals the transpose, subset and extension of the matrix", {
  set.seed(12); cells <- paste0("c", 1:80); genes <- paste0("g", 1:50)
  cm <- Matrix::rsparsematrix(80, 50, density = 0.2, rand.x = function(k) rpois(k, 2) + 1); dimnames(cm) <- list(cells, genes)
  sel.cells <- sample(cells, 30); sel.genes <- c(sample(genes, 20), "absent1", "absent2")
  a <- cacoa:::transposeCountsSubset(cm, sel.cells, sel.genes)
  b <- methods::as(Matrix::t(sccore::extendMatrix(cm[sel.cells, intersect(sel.genes, genes), drop = FALSE], sel.genes)[, sel.genes, drop = FALSE]), "CsparseMatrix")
  expect_identical(a$cm@p, b@p); expect_identical(a$cm@i, b@i); expect_identical(a$cm@x, b@x); expect_identical(dimnames(a$cm), dimnames(b))
  expect_identical(a$lib, Matrix::rowSums(cm)[sel.cells])
  expect_error(cacoa:::transposeCountsSubset(cm, c(sel.cells, "nope"), sel.genes))
})


test_that("the core draws relabelings within the plan's cells and enumerates the distinct ones", {
  in.set <- c(1L, 1L, 1L, 1L, 1L, 0L); stratum <- c(0L, 0L, 0L, 1L, 1L, 0L); label <- c(0L, 1L, 1L, 0L, 1L, 0L); none <- integer(0)
  P <- cacoa:::draw_permutations_core(in.set, stratum, label, none, none, none, 30L, 7)
  expect_equal(dim(P), c(6L, 30L)); expect_true(all(P[6, ] == 6L))
  expect_true(all(apply(P[1:3, ], 2, function(p) setequal(p, 1:3)))); expect_true(all(apply(P[4:5, ], 2, function(p) setequal(p, 4:5))))
  expect_identical(P, cacoa:::draw_permutations_core(in.set, stratum, label, none, none, none, 30L, 7))
  E <- cacoa:::enumerate_permutations_core(in.set, stratum, label, none, none, none); expect_equal(ncol(E), 6L)
  expect_true(any(apply(E, 2, function(p) all(p == 1:6))))
})

test_that("the core engine draws relabelings of the plan: within its cells, whole levels as wholes, the same enumeration as R's", {
  set.seed(4); n <- 12
  meta <- data.frame(row.names = paste0("s", 1:n), cond = rep(c("A", "B"), each = 6), donor = rep(paste0("d", 1:6), 2), x = rnorm(n))
  m <- buildCacoaModel(meta, formula = ~ cond + (1 | donor), test = "cond")
  pl <- permutationPlan(m$tests[[1]]$design, meta, scheme = "auto", block.vars = "donor", n.permutations = 50, draws = "core")
  P <- drawPermutations(pl, 50, seed = 7); expect_equal(dim(P), c(n, 50L)); expect_identical(P, drawPermutations(pl, 50, seed = 7))
  cells <- split(which(pl$in.set), droplevels(pl$strata[pl$in.set]))
  for (b in 1:50) for (idx in cells) expect_true(setequal(P[idx, b], idx))
  pr <- withSeed(1, drawPermutations(pl, 50, engine = "r")); for (idx in cells) expect_true(setequal(pr[idx, 1], idx))
  # an exhaustive plan: the same set of distinct relabelings from both engines
  meta2 <- data.frame(row.names = paste0("s", 1:6), cond = c("A", "A", "B", "B", "A", "B"))
  m2 <- buildCacoaModel(meta2, formula = ~ cond, test = "cond"); d2 <- m2$tests[[1]]$design
  pe <- permutationPlan(d2, meta2, scheme = "block", n.permutations = 999, draws = "core"); expect_true(pe$exhaustive)
  E <- drawPermutations(pe); R <- drawPermutations(pe, engine = "r")
  key <- function(M) sort(apply(M, 2, function(p) paste(meta2$cond[p], collapse = "")))
  expect_equal(ncol(E), ncol(R)); expect_equal(key(E), key(R))
  mp <- modelPermutations(m2$tests[[1]]$design, scheme = "block", n.permutations = 999, seed = 1, draws = "core"); expect_equal(ncol(mp$P), ncol(E))
})
