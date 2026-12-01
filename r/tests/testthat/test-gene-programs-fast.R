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
