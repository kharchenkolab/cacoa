# The sparse path of the gene programs (correlation from a cross-product, FastPAM, trimmed means in one sort) against the
# former dense one: cor(as.matrix(z)), the original PAM swap and apply(mean, trim).
test_that("gene programs: the sparse path equals the dense one", {
  set.seed(1); n <- 3000; G <- 120
  z <- Matrix::rsparsematrix(n, G, density = 0.1, rand.x = function(k) rnorm(k, sd = 2))
  z[, 7] <- 0; z[c(5, 40), 3] <- NA
  dimnames(z) <- list(paste0("c", seq_len(n)), paste0("g", seq_len(G)))
  zs <- dropCellsWithNA(z); zd <- stats::na.omit(as.matrix(z))
  expect_s4_class(zs, "dgCMatrix"); expect_equal(dim(zs), dim(zd)); expect_equal(rownames(zs), rownames(zd))
  r0 <- suppressWarnings(stats::cor(zd)); r1 <- columnCorrelation(zs)
  expect_equal(is.na(r1), is.na(r0)); expect_equal(r1[!is.na(r0)], r0[!is.na(r0)], tolerance = 1e-12)
  r2 <- columnCorrelation(zs, max.sparse.density = 0, block.size = 5000)   # the dense path, in blocks of cells
  expect_equal(is.na(r2), is.na(r0)); expect_equal(r2[!is.na(r0)], r0[!is.na(r0)], tolerance = 1e-12)
  r3 <- columnCorrelation(zd); expect_equal(r3[!is.na(r0)], r0[!is.na(r0)], tolerance = 1e-12)
  d <- 1 - r0; d[is.na(d)] <- 1
  expect_identical(estimateGeneClustersPam(zs, 6), cluster::pam(d, k = 6, diss = TRUE)$clustering)
  m <- zd[, 1:23]; expect_equal(trimmedRowMeans(m), apply(m, 1, mean, trim = 0.1))
  expect_equal(trimmedRowMeans(m[, 1:2]), apply(m[, 1:2], 1, mean, trim = 0.1))
  cl <- estimateGeneClustersPam(zs, 6)
  a <- geneProgramInfoByCluster(cl, zs); b <- geneProgramInfoByCluster(cl, zd)
  expect_equal(a$program.scores, b$program.scores); expect_equal(a$sim.scores, b$sim.scores); expect_equal(a$loading.scores, b$loading.scores)
})

test_that("effect-based gene programs: weighted correlation, planted programs recovered, ordered by localization", {
  set.seed(3); n <- 600; G <- 60; region <- rep(1:3, each = n / 3)
  B <- matrix(rnorm(n * G, sd = 0.3), n, G, dimnames = list(paste0("c", 1:n), paste0("g", 1:G)))
  f <- rnorm(n, sd = 0.5); B[, 1:20] <- B[, 1:20] + 1.5 + f   # up everywhere, with a shared modulation over the cells (as real global changes)
  B[region == 1, 21:40] <- B[region == 1, 21:40] + 2    # up in region 1 only
  B[region == 3, 41:60] <- B[region == 3, 41:60] - 2    # down in region 3 only
  W <- matrix(rgamma(n * G, 4, 1), n, G); W[region == 2, ] <- W[region == 2, ] * 10   # region 2: high power everywhere (z large there)
  W[sample(length(W), 0.1 * length(W))] <- 0
  # the matrix form equals the gene-by-gene definition
  ref <- matrix(NA_real_, G, G); S <- sqrt(W)
  for (g in 1:G) for (h in 1:G) { w <- S[, g] * S[, h]; if (sum(w) <= 0) next; mg <- sum(w * B[, g]) / sum(w); mh <- sum(w * B[, h]) / sum(w)
    ref[g, h] <- sum(w * (B[, g] - mg) * (B[, h] - mh)) / sqrt(sum(w * (B[, g] - mg)^2) * sum(w * (B[, h] - mh)^2)) }
  Bt <- B; Bt[W <= 0] <- 0
  expect_equal(unname(weightedColumnCorrelation(Bt, W)), (ref + t(ref)) / 2, tolerance = 1e-8)
  z <- Matrix::Matrix(ifelse(W > 0, B * sqrt(W), 0), sparse = TRUE); dimnames(z) <- dimnames(B)
  for (m in c("pam", "ward")) {
    pr <- effectGenePrograms(z, Matrix::Matrix(W, sparse = TRUE, dimnames = dimnames(B)), n.programs = 3, method = m, min.change.frac = 0)
    truth <- rep(c("all", "r1", "r3"), each = 20); tab <- table(truth, pr$clusters[colnames(B)])
    expect_true(all(apply(tab, 1, max) >= 18), info = m)                    # each planted group in one program
    expect_true(all(diff(pr$localization) <= 1e-12))                         # numbered from the most localized
    expect_equal(names(which.max(tab["all", ])), as.character(pr$n.progs))   # the global program last
  }
})
