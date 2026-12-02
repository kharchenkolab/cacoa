#' @importFrom sccore checkPackageInstalled
NULL

#' @keywords internal
estimateGeneClustersPam <- function(z.scores, n.programs) {
  checkPackageInstalled(c("cluster"), cran=TRUE)
  p.dists <- 1 - columnCorrelation(z.scores)
  p.dists[is.na(p.dists)] <- 1
  pam.res <- cluster::pam(p.dists, k=n.programs, diss=TRUE, pamonce=3)   # FastPAM1: the swaps of the original PAM, faster (4-6 can end elsewhere)
  return(pam.res$clustering)
}

#' Pearson correlation between the columns of a (sparse or dense) matrix without NAs, from cross-products: equals
#' `cor(as.matrix(z))` (stats::cor runs a single-threaded loop, hours for 1e5 cells x 1e4 genes). A sparse matrix (under
#' `max.sparse.density` nonzero) is multiplied as such; a denser one in dense blocks of cells by BLAS, so the whole matrix is never
#' dense at once.
#' @keywords internal
columnCorrelation <- function(z, max.sparse.density = 0.05, block.size = 1e8) {
  n <- nrow(z); G <- ncol(z); mu <- Matrix::colMeans(z)
  sparse <- methods::is(z, "sparseMatrix")
  if (sparse && length(z@x) / (as.numeric(n) * G) < max.sparse.density) {
    cp <- as.matrix(Matrix::crossprod(z))
  } else if (sparse) {
    zt <- Matrix::t(z); step <- max(1L, floor(block.size / max(G, 1))); cp <- matrix(0, G, G)
    for (s0 in seq(1L, n, by = step)) {
      idx <- s0:min(n, s0 + step - 1L); cp <- cp + crossprod(t(as.matrix(zt[, idx, drop = FALSE])))
    }
  } else cp <- crossprod(z)
  cv <- (cp - n * tcrossprod(mu)) / (n - 1)
  s <- sqrt(pmax(diag(cv), 0)); r <- cv / tcrossprod(s)
  r[s == 0, ] <- NA; r[, s == 0] <- NA; diag(r) <- 1   # as stats::cor: a constant column correlates NA with the others, 1 with itself
  dimnames(r) <- list(colnames(z), colnames(z)); r
}

#' Row-wise trimmed means, as `apply(m, 1, mean, trim = trim)` in one sort
#' @keywords internal
trimmedRowMeans <- function(m, trim = 0.1) {
  k <- ncol(m); if (k == 0) return(rep(NA_real_, nrow(m)))
  lo <- floor(k * trim) + 1; hi <- k + 1 - lo
  if (lo == 1) return(rowMeans(m))
  s <- matrix(m[order(row(m), m)], ncol = k, byrow = TRUE)
  stats::setNames(rowMeans(s[, lo:hi, drop = FALSE]), rownames(m))
}

#' Gene z-scores prepared for the programs: sparse, cells with a missing value dropped (as `na.omit(as.matrix(z))` without the
#' dense copy)
#' @keywords internal
dropCellsWithNA <- function(z) {
  z <- methods::as(z, "CsparseMatrix"); if (!anyNA(z@x)) return(z)
  bad <- unique(z@i[is.na(z@x)] + 1L); z[-bad, , drop = FALSE]
}

#' @keywords internal
geneProgramSimilarityScores <- function(program.scores, gene.scores) {
  apply(gene.scores, 2, estimateCorrelationDistance, program.scores, centered=FALSE) %>%
      {1 - .} %>% sort(decreasing=TRUE)
}

#' @keywords internal
geneProgramLoadingScores <- function(program.scores, gene.scores, min.score=0.05) {
  cell.subs <- which(abs(program.scores) > min.score) %>% names()
  scores <- gene.scores[cell.subs,, drop=FALSE] %>% abs() %>% colSums() %>% sort(decreasing=TRUE)
  return(scores)
}

#' @keywords internal
geneProgramInfoByCluster <- function(clusters, z.scores, min.score=0.05, verbose=FALSE) {
  genes.per.clust <- clusters %>% {split(names(.), .)}
  dense <- lapply(genes.per.clust, function(ns) as.matrix(z.scores[, ns, drop=FALSE]))   # one program at a time: never the whole matrix
  program.scores <- lapply(dense, trimmedRowMeans, trim=0.1) %>%
    do.call(rbind, .) %>% set_colnames(rownames(z.scores))

  sim.scores <- lapply(1:nrow(program.scores), function(pid) {
    geneProgramSimilarityScores(program.scores[pid,], gene.scores=dense[[pid]])
  })

  loading.scores <- lapply(1:nrow(program.scores), function(pid) {
    geneProgramLoadingScores(program.scores[pid,], dense[[pid]], min.score=min.score)
  })

  return(list(program.scores=program.scores, genes.per.clust=genes.per.clust, clusters=clusters,
              sim.scores=sim.scores, loading.scores=loading.scores, n.progs=nrow(program.scores)))
}

#' Estimate cluster-free differential expression using linear model and permutations
#' @param genes        vector of gene names to analyze
#' @param de.inp       list with elements:
#'                      - cm: dgCMatrix (cells x genes) count matrix
#'                      - nns.per.cell: list of integer neighbor indices per cell
#' @param sample.per.cell vector/factor of sample IDs for each cell (length = nrow(cm))
#' @param design       output of buildDesignPairMatrices (must include $X, $F, $contrast.X, $contrast.F)
#' @param perm.method   "freedman-lane" or "block"
#' @param robust.method "none","huber","winsor"
#' @param na.mode       "drop" or "impute_weak"
#' @param alternative   "two-sided","greater","less"
#' @param n.permutations number of permutations to perform
#' @param max.z         maximum absolute z-score to store
#' @param min.n.obs.per.samp  minimum number of observed cells per sample to include in response
#' @param min.n.samp.per.cond minimum number of samples per condition to include response column
#' @param lfc.pseudocount pseudocount to add when computing log-fold changes
#' @param keep.means    logical; if TRUE, compute and return per-gene means per condition
#' @param return.residuals logical; if TRUE, return residuals per gene
#' @param verbose       logical
#' @param n.cores       number of cores for parallel processing
#' @keywords internal
estimateClusterFreeDE_LM <- function(genes, de.inp, sample.per.cell, design, perm.method = c("block","freedman-lane"),
                                     robust.method  = c("none","huber","winsor"), na.mode = c("drop","impute_weak"),
                                     alternative = c("two-sided","greater","less"), n.permutations = 1000, max.z = 20, 
                                     min.n.obs.per.samp  = 2, min.n.samp.per.cond = 2, lfc.pseudocount = 1e-5, 
                                     keep.means = FALSE, return.residuals = FALSE, verbose = TRUE, 
                                     n.cores = 1, ...) {
  perm.method   <- match.arg(perm.method)
  robust.method <- match.arg(robust.method)
  na.mode       <- match.arg(na.mode)
  alternative   <- match.arg(alternative)

  cm  <- if (inherits(de.inp$cm, "dgCMatrix")) de.inp$cm else Matrix::Matrix(de.inp$cm, sparse = TRUE)
  nns <- de.inp$nns.per.cell

  ## align cells -> samples; 0-based ids for C++
  idx <- match(rownames(cm), names(sample.per.cell))
  if (any(is.na(idx))) stop("Could not align ", sum(is.na(idx)),
                            " cell(s) between cm rownames and names(sample.per.cell).")
  sample.vec <- sample.per.cell[idx]
  sample.ids <- as.integer(as.factor(sample.vec)) - 1L

  cm.genes <- colnames(cm)
  overlap  <- intersect(genes, cm.genes)
  missing  <- setdiff(genes, cm.genes)
  if (length(missing) && verbose) {
    message("Dropped ", length(missing), " gene(s) not present in count matrix: ",
            paste(utils::head(missing, 10L), collapse = ", "),
            if (length(missing) > 10L) " ..." else "")
  }
  if (!length(overlap)) stop("No requested genes are present in the matrix.")

  ## contrast-aware group membership (binary vs continuous)
   tol <- 1e-8

  ## contrast score per sample on the full design (the scheme only affects the permutations)
  A <- design$F
  g.act <- as.numeric(design$F %*% matrix(design$contrast.F, ncol = 1L))

  ## Determine whether g.act is effectively binary (two unique values up to tolerance)
  g.act.round <- round(g.act / tol) * tol
  u <- sort(unique(g.act.round[is.finite(g.act.round)]))
  contrast.is.binary <- length(u) == 2L

  ## Default: unknown membership
  is.ref  <- rep(FALSE, length(g.act))
  is.targ <- rep(FALSE, length(g.act))

  if (contrast.is.binary) {
    ## Try endpoints first (preferred)
    end <- design$contrast_endpoints_F
    
      num.hat <- as.numeric(A %*% matrix(end$num, ncol = 1L))
      den.hat <- as.numeric(A %*% matrix(end$den, ncol = 1L))

      is.targ <- (num.hat - den.hat) > tol
      is.ref  <- (den.hat - num.hat) > tol

      ## If endpoints produce no split, fall back to low/high unique values
      if (!(any(is.ref) && any(is.targ))) {
        lo <- u[1]; hi <- u[2]
        is.ref  <- abs(g.act.round - lo) < tol
        is.targ <- abs(g.act.round - hi) < tol
      }
    
    ## Sanity: ensure disjoint
    both <- is.ref & is.targ
    if (any(both)) {
      is.ref[both]  <- FALSE
      is.targ[both] <- FALSE
    }
  }

  ## Apply min.n.samp.per.cond only when the contrast is binary
  apply.min.per.cond <- (min.n.samp.per.cond > 0L) && contrast.is.binary

  ## triplets for z/stat and optional means
  i.z <- integer(0); j.z <- integer(0); x.z <- numeric(0)
  i.s <- integer(0); j.s <- integer(0); x.s <- numeric(0)
  i.r <- integer(0); j.r <- integer(0); x.r <- numeric(0)
  i.t <- integer(0); j.t <- integer(0); x.t <- numeric(0)

  ## optional residuals per gene
  res.list <- if (return.residuals) setNames(vector("list", length(overlap)), overlap) else NULL
  res.list.pearson <- if (return.residuals) setNames(vector("list", length(overlap)), overlap) else NULL

  g2col <- match(overlap, cm.genes) - 1L

  for (gk in seq_along(overlap)) {
    gene <- overlap[gk]
    gi <- g2col[gk]  # 0-based gene index

    ## samples × focal-cells response
    Y <- clusterFreeGeneMat(count_mat = cm, sample_per_cell = sample.ids, nn_ids = nns,
                            min_n_obs_per_samp = as.integer(min.n.obs.per.samp), gi = gi)

    ## per-column power / feasibility check
    for (ci in seq_len(ncol(Y))) {
      yy <- Y[, ci]

      if (apply.min.per.cond) {
        ## Binary contrast: require enough samples per side among non-missing yy
        n.ref  <- sum(!is.na(yy) & is.ref)
        n.targ <- sum(!is.na(yy) & is.targ)

        if (min(n.ref, n.targ) < min.n.samp.per.cond) {
          Y[, ci] <- NA_real_
          next
        }
      } else if (min.n.samp.per.cond > 0L && !contrast.is.binary) {
        ## Continuous contrast: disable min.n.samp.per.cond (ill-defined).
        ## Instead require enough usable rows and enough contrast variation.
        ok <- !is.na(yy) & is.finite(g.act)

        ## need at least (number of coefficients in F) + 2 rows to fit stably
        min.rows <- ncol(design$F) + 2L

        if (sum(ok) < min.rows) {
          Y[, ci] <- NA_real_
          next
        }
        if (stats::sd(g.act[ok]) < tol) {
          Y[, ci] <- NA_real_
          next
        }
      }
    }

    
    fit <- performLMPermutations(x = design, y = Y, perm.method = perm.method, robust.method = robust.method,
                                 na.mode = na.mode, alternative = alternative, n.permutations = n.permutations, 
                                 n.cores = n.cores, return.residuals = return.residuals, return.sampled.stats = FALSE, 
                                 return.sampled.fits = FALSE, ...)

    z.vec <- as.numeric(fit$z.score)
    if (!length(z.vec)) z.vec <- rep(NA_real_, ncol(Y))
    s.vec <- as.numeric(fit$effect)                 # contrast effect (not the test statistic)

    if (return.residuals) {
      # fit$residuals is (used rows) × (focal cells). Row names already map to used rows.
      res.list[[gk]] <- fit$residuals
      res.list.pearson[[gk]] <- fit$residuals.pearson
      names(res.list)[gk] <- gene
      names(res.list.pearson)[gk] <- gene
    }

    ## optional means
    if (keep.means) {
    m.ref <- m.targ <- rep(NA_real_, ncol(Y))

    if (contrast.is.binary) {
       idx.ref  <- which(is.ref)
        idx.targ <- which(is.targ)
        if (length(idx.ref))  m.ref  <- colMeans(Y[idx.ref,  , drop = FALSE], na.rm = TRUE)
        if (length(idx.targ)) m.targ <- colMeans(Y[idx.targ, , drop = FALSE], na.rm = TRUE)
      } else {
        ## Continuous contrast: "reference/target means" are not well-defined.
        ## Leave as NA rather than reporting misleading values.
      }
    }

    ## keep mask; use same mask for z/stat/means
    keep <- which(is.na(z.vec) | abs(z.vec) >= 1e-3)
    if (length(keep)) {
      ## z
      i.z <- c(i.z, keep - 1L)
      j.z <- c(j.z, rep.int(gi, length(keep)))
      x.z <- c(x.z, pmax(-max.z, pmin(max.z, z.vec[keep])))

      ## stat.obs
      i.s <- c(i.s, keep - 1L)
      j.s <- c(j.s, rep.int(gi, length(keep)))
      x.s <- c(x.s, s.vec[keep])

      if (keep.means) {
        i.r <- c(i.r, keep - 1L); j.r <- c(j.r, rep.int(gi, length(keep))); x.r <- c(x.r, m.ref [keep])
        i.t <- c(i.t, keep - 1L); j.t <- c(j.t, rep.int(gi, length(keep))); x.t <- c(x.t, m.targ[keep])
      }
    }
  }

  ## build sparse outputs (cells × genes)
  z.mat <- Matrix::sparseMatrix(i = i.z + 1L, j = j.z + 1L, x = x.z, dims = dim(cm), dimnames = dimnames(cm))
  stat.mat <- Matrix::sparseMatrix(i = i.s + 1L, j = j.s + 1L, x = x.s, dims = dim(cm), dimnames = dimnames(cm))

  if (keep.means) {
    ref.mat <- Matrix::sparseMatrix(i = i.r + 1L, j = j.r + 1L, x = x.r, dims = dim(cm), dimnames = dimnames(cm))
    targ.mat<- Matrix::sparseMatrix(i = i.t + 1L, j = j.t + 1L, x = x.t, dims = dim(cm), dimnames = dimnames(cm))

    if (length(ref.mat@x) && length(targ.mat@x) &&
        (min(ref.mat@x, na.rm = TRUE) < 0 || min(targ.mat@x, na.rm = TRUE) < 0)) {
      if (verbose) message("LFC: detected negative means; using difference (target - reference).")
      lfc.mat <- targ.mat
      lfc.mat@x <- targ.mat@x - ref.mat@x
    } else {
      lfc.mat <- ref.mat
      rx <- pmax(ref.mat@x, 0); tx <- pmax(targ.mat@x, 0)
      lfc.mat@x <- log2(tx + lfc.pseudocount) - log2(rx + lfc.pseudocount)
    }
  }

  out <- list(z = z.mat, stat.obs = stat.mat)
  if (keep.means) out <- c(out, list(reference = ref.mat, target = targ.mat, lfc = lfc.mat))
  if (return.residuals) out$residuals <- res.list   # named list: one matrix per gene
  if (return.residuals) out$residuals.pearson <- res.list.pearson

  out
}

#' Precision-weighted correlation between the columns of an effect matrix: for each pair of genes, the correlation of their
#' effects over the cells, each cell weighted by sqrt(w_g w_h) (the precisions of the two estimates). From five cross-products.
#' @param B cells x genes matrix of effects
#' @param W cells x genes matrix of precisions (0: no estimate)
#' @keywords internal
weightedColumnCorrelation <- function(B, W) {
  S <- sqrt(W); SB <- S * B; SB2 <- SB * B
  ws <- crossprod(S); ws[ws <= 0] <- NA
  mg <- crossprod(SB, S) / ws                                    # [g, h]: the pair's weighted mean of gene g
  cv <- crossprod(SB) - mg * t(mg) * ws
  v <- crossprod(SB2, S) - mg^2 * ws; v[!(v > 1e-10 * abs(crossprod(SB2, S)))] <- NA   # a variance at rounding level: undefined
  r <- cv / sqrt(v * t(v)); r[!is.finite(r)] <- 0; r <- (r + t(r)) / 2; diag(r) <- 1
  dimnames(r) <- list(colnames(B), colnames(B)); r
}

#' Gene programs of the shift map's per-gene evidence: the genes' effects (beta = z / sqrt(prec), clipped at their 99.5 %
#' quantile) clustered on their precision-weighted correlation over the cells (PAM or Ward), each program scored per cell by the
#' precision-weighted mean effect of its genes, the programs numbered from the most to the least localized (localization: the
#' share of a score's mean square over the cells that is variation rather than a uniform level; 1 - mean^2 / mean square).
#' Clustering the effects rather than the z-scores keeps the statistical power, which is shared by all genes of a region, out of
#' the similarity: on z-scores, genes changed in the same direction look alike wherever the power is high.
#' @param z cells x genes sparse matrix of z-scores; @param prec cells x genes precisions (the same dimnames)
#' @param n.programs integer: number of programs; @param method "pam" or "ward"
#' @param min.z,min.change.frac genes changed (|z| >= min.z) in fewer than min.change.frac of the cells are dropped
#' @param verbose logical
#' @return list: program.scores (programs x cells), genes.per.clust, clusters, sim.scores, loading.scores, n.progs, localization,
#'   input ("effect")
#' @keywords internal
effectGenePrograms <- function(z, prec, n.programs = 10, method = c("pam", "ward"), min.z = 0.5, min.change.frac = 0.01, verbose = FALSE) {
  method <- match.arg(method); checkPackageInstalled("cluster", cran = TRUE)
  z <- methods::as(z, "CsparseMatrix"); prec <- methods::as(prec, "CsparseMatrix")[rownames(z), colnames(z), drop = FALSE]
  if (min.change.frac > 0) { ch <- Matrix::colMeans(abs(z) >= min.z, na.rm = TRUE); keep <- ch >= min.change.frac; z <- z[, keep, drop = FALSE]; prec <- prec[, keep, drop = FALSE] }
  if (ncol(z) < n.programs + 1) stop(sprintf("only %d genes pass the filter; fewer programs or a looser filter", ncol(z)))
  W <- as.matrix(prec); W[!is.finite(W) | W < 0] <- 0
  Z <- as.matrix(z); Z[!is.finite(Z)] <- 0
  B <- ifelse(W > 0, Z / sqrt(pmax(W, 1e-300)), 0)
  cap <- stats::quantile(abs(B[W > 0]), 0.995, names = FALSE); if (is.finite(cap) && cap > 0) B <- pmin(pmax(B, -cap), cap)
  R <- weightedColumnCorrelation(B, W); D <- 1 - R
  cl <- if (method == "pam") cluster::pam(D, k = n.programs, diss = TRUE, pamonce = 3)$clustering
        else stats::cutree(stats::hclust(stats::as.dist(D), method = "ward.D2"), k = n.programs)
  names(cl) <- colnames(B)
  scoreOf <- function(i) { s <- rowSums(B[, i, drop = FALSE] * W[, i, drop = FALSE]) / rowSums(W[, i, drop = FALSE]); s[!is.finite(s)] <- NA; s }
  sc <- vapply(split(seq_along(cl), cl), scoreOf, numeric(nrow(B)))
  loc <- apply(sc, 2, function(s) { s <- s[is.finite(s)]; ms <- mean(s^2); if (ms > 0) 1 - mean(s)^2 / ms else 0 })
  ord <- order(-loc); relab <- stats::setNames(seq_along(ord), as.character(sort(unique(cl)))[ord])   # program 1: the most localized
  cl <- stats::setNames(as.integer(relab[as.character(cl)]), names(cl)); sc <- sc[, ord, drop = FALSE]; loc <- loc[ord]
  genes.per.clust <- split(names(cl), cl)
  program.scores <- t(sc); dimnames(program.scores) <- list(names(genes.per.clust), rownames(B))
  B0 <- B; B0[W <= 0] <- NA
  sim.scores <- lapply(seq_along(genes.per.clust), function(p) {   # the gene's correlation with its program's score (over the cells with an estimate)
    s <- program.scores[p, ]; g <- genes.per.clust[[p]]
    r <- vapply(g, function(gn) { ok <- is.finite(B0[, gn]) & is.finite(s); if (sum(ok) > 2) stats::cor(B0[ok, gn], s[ok]) else NA_real_ }, numeric(1))
    sort(r, decreasing = TRUE) })
  loading.scores <- lapply(seq_along(genes.per.clust), function(p) geneProgramLoadingScores(program.scores[p, ], B[, genes.per.clust[[p]], drop = FALSE]))
  list(program.scores = program.scores, genes.per.clust = genes.per.clust, clusters = cl, sim.scores = sim.scores, loading.scores = loading.scores,
       n.progs = length(genes.per.clust), localization = stats::setNames(loc, names(genes.per.clust)), input = "effect", clustering = method)
}
