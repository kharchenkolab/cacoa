## Expression shifts on the pairwise-effects engine (Track B.5): pseudobulk per cell type, distance
## matrices, per-test inference (contrast tests via testPairwiseEffects(), term tests via
## testTermEffects()), the long results table of the API note (§4.7), adjusted distances and influence.

# ---- pseudobulk ----------------------------------------------------------------------------------

#' Pseudobulk expression per cell type and sample
#'
#' Sums counts per (cell type, sample), drops (cell type, sample) cells with fewer than
#' `min.cells.per.sample` cells, keeps genes detected (count > 0) in at least `min.gene.frac` of the cells
#' of at least 10% of the samples, and transforms to `log10(scale * count / N + 1)`, with `N` the summed library
#' sizes of the (cell type, sample) cells over all genes and `scale` the median library size of the cells (the same
#' profiles as the cluster-free shift map, so that the pseudocount is about one count in a typical cell).
#'
#' @param cms list of sparse count matrices (cells x genes, dgCMatrix), one per sample (named by sample)
#' @param cell.groups factor named by cell: cell type of each cell
#' @param sample.per.cell factor named by cell: sample of each cell
#' @param min.cells.per.sample integer: minimum cells for a (cell type, sample) entry (default 10)
#' @param min.gene.frac numeric in (0, 1): gene filter (see above)
#' @param genes character vector or NULL: optional explicit gene set (skips the gene filter)
#' @param normalization character string: `"library"` (default): normalize by the full library sizes, as above; `"selected"`: the
#'   previous normalization, by the total over the selected genes with `scale = 1e3`
#' @param scale character string `"median"` or numeric: transform scale, `"median"` (default with `"library"`: the median per-cell
#'   library size) or a number
#' @return list: `cm.per.type` (per cell type: sample x gene matrix, absent samples as `NA` rows),
#'   `n.cells` (cell type x sample table of cell counts), `genes`, `det.frac` (cell type x gene: fraction of the type's
#'   cells, over all samples, in which the gene is detected; the basis of the per-type gene sets, see [typeGeneSets()]),
#'   `scale`, `normalization`
#' @export
pseudobulkPerCellType <- function(cms, cell.groups, sample.per.cell, min.cells.per.sample = 10, min.gene.frac = 0.01, genes = NULL,
                                  normalization = c("library", "selected"), scale = if (match.arg(normalization) == "library") "median" else 1e3) {
  stopifnot(is.list(cms), length(cms) > 0)
  normalization <- match.arg(normalization)
  cell.groups <- droplevels(as.factor(cell.groups))
  all.samples <- names(cms)
  cms <- lapply(cms, function(cm) cm[intersect(rownames(cm), names(cell.groups)), , drop = FALSE])
  if (identical(scale, "median")) scale <- stats::median(unlist(lapply(cms, function(cm) if (nrow(cm)) Matrix::rowSums(cm) else numeric(0))))
  scale <- as.numeric(scale); if (length(scale) != 1 || !is.finite(scale) || scale <= 0) stop("scale must be 'median' or a positive number")
  if (is.null(genes)) {
    genes <- lapply(cms, function(cm) {
      if (!nrow(cm)) return(character(0))
      cm@x <- as.numeric(cm@x > 0)
      names(which(Matrix::colMeans(cm) > min.gene.frac))
    }) %>% unlist() %>% table() %>% {. / length(cms) > 0.1} %>% which() %>% names()
  }
  if (!length(genes)) stop("no genes pass the expression filter")
  collapsed <- lapply(cms, function(cm) {
    if (!nrow(cm)) return(NULL)
    x <- sccore::collapseCellsByType(cm, groups = cell.groups, min.cell.count = min.cells.per.sample)
    lib <- Matrix::rowSums(x)   # summed library sizes of the (cell type, sample) cells, over all genes
    x <- sccore::extendMatrix(x, genes)[, genes, drop = FALSE]
    b <- sccore::extendMatrix(cm, genes)[, genes, drop = FALSE]; b@x <- as.numeric(b@x > 0)   # detection counts per type, all cells
    d <- sccore::collapseCellsByType(b, groups = cell.groups, min.cell.count = 1)
    list(x = as.matrix(x), lib = lib, det = as.matrix(d))
  })
  n.cells <- table(cell.groups, factor(as.character(sample.per.cell[names(cell.groups)]), levels = all.samples))
  types <- levels(cell.groups)
  cm.per.type <- lapply(sccore::sn(types), function(ct) {
    mat <- matrix(NA_real_, length(all.samples), length(genes), dimnames = list(all.samples, genes)); N <- setNames(rep(NA_real_, length(all.samples)), all.samples)
    for (s in all.samples) { x <- collapsed[[s]]; if (!is.null(x) && ct %in% rownames(x$x)) { mat[s, ] <- x$x[ct, ]; N[s] <- x$lib[[ct]] } }
    tot <- if (normalization == "library") N else rowSums(mat, na.rm = TRUE)
    tot <- pmax(1, tot); tot[rowSums(!is.na(mat)) == 0] <- NA
    log10(mat / tot * scale + 1)
  })
  det <- matrix(0, length(types), length(genes), dimnames = list(types, genes))
  for (x in collapsed) if (!is.null(x)) { k <- intersect(rownames(x$det), types); det[k, ] <- det[k, ] + x$det[k, , drop = FALSE] }
  det.frac <- det / pmax(1, as.numeric(rowSums(n.cells)[types]))
  list(cm.per.type = cm.per.type, n.cells = n.cells, genes = genes, det.frac = det.frac, scale = scale, normalization = normalization)
}

#' Per-cell-type gene sets
#'
#' The genes of each cell type: those of the common list detected in at least `type.gene.frac` of the type's cells (pooled
#' over all samples). The same rule selects the genes of the cell-type gsd test, of the cell-type sample distances (shift
#' magnitudes, covariate screen, variance partition, sample maps) and, per neighbourhood, of the cluster-free maps.
#' @param pb list: result of [pseudobulkPerCellType()]
#' @param type.gene.frac numeric between 0 and 1: detection threshold (default 0.05; 0: every gene of the common list)
#' @return named list (per cell type) of gene names
#' @export
typeGeneSets <- function(pb, type.gene.frac = 0.05) {
  if (is.null(pb$det.frac) || !(type.gene.frac > 0)) return(lapply(sccore::sn(names(pb$cm.per.type)), function(ct) pb$genes))
  lapply(sccore::sn(names(pb$cm.per.type)), function(ct) colnames(pb$det.frac)[pb$det.frac[ct, ] >= type.gene.frac])
}

# ---- term tests (K-level factors) ------------------------------------------------------------------

# Term-level effects for one cell type: location F / R2 for the term's columns (full vs reduced design),
# dispersion F for the term in the dispersion model, partial R^2 per term and the model-implied pairwise
# table over the term's levels.
termEffectsFromDesign <- function(D, design, meta, dispersion.formula = NULL, dist = c("cor", "l2", "l1"), min.samp.per.level = 3,
                                  robust = "none", na.mode = "drop", robust.k = 1.345) {
  dist <- match.arg(dist)
  skip <- function(reason) list(ok = FALSE, reason = reason)
  samples <- intersect(rownames(design$F), rownames(D))
  if (length(samples) < 3) return(skip("fewer than 3 samples with this cell type"))
  v <- design$term.variable
  present <- samples; w <- NULL
  D2 <- asSquaredDistance(D[samples, samples], dist)
  if (identical(na.mode, "impute_weak")) {
    all.s <- intersect(rownames(design$F), rownames(meta))
    if (length(samples) < length(all.s)) { imp <- imputeAbsentSamples(D2, samples, all.s); D2 <- imp$D2; w <- imp$w; samples <- all.s }
  }
  weighted <- !is.null(w) || !identical(robust, "none")
  G <- gowerCenter(D2)
  F <- design$F[samples, , drop = FALSE]
  keep <- colSums(abs(F)) > 1e-12
  Xf <- F[, keep, drop = FALSE]
  g <- as.character(meta[present, v]); tb <- table(g)
  if (sum(tb >= min.samp.per.level) < 2) return(skip(sprintf("fewer than 2 levels of %s with at least %d samples", v, min.samp.per.level)))
  # reduced model: the full design without the level differences of the levels present (reference first)
  levs.present <- intersect(design$term.levels %||% names(tb), names(tb))
  if (length(levs.present) < 2) return(skip("no level of the tested term varies in this cell type"))
  Ck <- termContrastMatrix(design$F, meta[samples, , drop = FALSE], v, levs.present, design$numeric_ref_used)[keep, , drop = FALSE]
  if (!all(apply(Ck, 2, function(cv) isEstimable(Xf, cv)))) return(skip("term contrasts not estimable for this cell type's design"))
  Xr <- Xf %*% nullBasis(Ck); colnames(Xr) <- paste0("r", seq_len(ncol(Xr))); rownames(Xr) <- rownames(Xf)
  if (qr(Xf)$rank >= nrow(Xf)) return(skip("no residual degrees of freedom"))
  if (is.null(dispersion.formula)) dispersion.formula <- stats::as.formula(paste("~", v))
  Zf.full <- buildFullDesign(dispersion.formula, meta[samples, , drop = FALSE])
  zk <- colSums(abs(Zf.full)) > 1e-12; Zf <- Zf.full[, zk, drop = FALSE]
  zassign <- attr(Zf.full, "assign")[zk]; ztl <- attr(attr(Zf.full, "terms"), "term.labels")
  zin <- vapply(ztl, function(t) v %in% all.vars(str2lang(t)), logical(1))
  zcols <- colnames(Zf)[zassign %in% which(zin)]
  Zr <- Zf[, setdiff(colnames(Zf), zcols), drop = FALSE]
  if (!ncol(Zr)) Zr <- matrix(1, nrow(Zf), 1, dimnames = list(rownames(Zf), "(Intercept)"))
  loc <- termTestGower(G, Xf, Xr)
  disp <- if (length(zcols)) dispersionTermTest(G, Xf, Zf, Zr) else c(F.disp = NA_real_, p.disp = NA_real_, df.disp = 0, nu.disp = NA_real_)
  base.w <- w %||% rep(1, nrow(Xf)); w.final <- base.w
  if (weighted) {                                            # weighted / robust statistics (R2 and the analytic p stay unweighted)
    wt <- weightedTermStats(G, Xf, Xr, Zf, Zr, w = base.w, robust = robust, k = robust.k)
    loc["F"] <- wt$F; loc["p.analytic"] <- NA_real_; if (length(zcols)) disp["F.disp"] <- wt$F.disp; w.final <- wt$w
  }
  names(base.w) <- names(w.final) <- rownames(Xf)
  disp.r2 <- if (length(zcols)) dispersionR2(G, Xf, Zf, Zr) else NA_real_
  # pairwise table over levels: shift_ab = (x_a - x_b)' M (x_a - x_b), with M bias-corrected
  hi <- hatInfo(Xf); n <- nrow(Xf); R <- diag(n) - hi$H
  r <- rowSums((R %*% G) * R)
  gamma <- fitDispersion(R, Zf, r); s <- drop(Zf %*% gamma)
  M <- hi$A %*% G %*% t(hi$A) - hi$A %*% (s * t(hi$A))
  levs <- names(tb)[tb >= 1]
  one <- function(Fm, at) .oneRowFromFormula(attr(Fm, "terms"), attr(Fm, "xlevels"), attr(Fm, "contrasts"), colnames(Fm),
                                             meta[samples, , drop = FALSE], at, design$numeric_ref_used)
  Xrows <- t(sapply(levs, function(l) one(design$F, setNames(list(l), v))[colnames(F)][keep]))
  Zrows <- t(sapply(levs, function(l) one(Zf.full, setNames(list(l), v))[zk]))
  if (length(levs) == 1) { Xrows <- matrix(Xrows, 1); Zrows <- matrix(Zrows, 1) }
  rownames(Xrows) <- rownames(Zrows) <- levs
  cell.table <- impliedCellTable(M, gamma, Xrows, Zrows)
  s.lev <- drop(Zrows %*% gamma); names(s.lev) <- levs
  pairs <- utils::combn(levs, 2)
  pair.table <- data.frame(a = pairs[1, ], b = pairs[2, ],
                           shift = apply(pairs, 2, function(ab) { d <- Xrows[ab[1], ] - Xrows[ab[2], ]; drop(crossprod(d, M %*% d)) }),
                           var = apply(pairs, 2, function(ab) 2 * (s.lev[ab[1]] - s.lev[ab[2]])), stringsAsFactors = FALSE)
  pair.table$total <- pair.table$shift + pair.table$var / 2
  list(ok = TRUE, kind = "term", variable = v, G = G, X = Xf, Xr = Xr, Z = Zf, Zr = Zr, samples = samples, n = n,
       location = loc, dispersion = disp, R2.disp.adj = disp.r2, cell.table = cell.table, pair.table = pair.table, s.level = s.lev,
       gamma = gamma, M = M, n.per.level = tb, dispersion.formula = dispersion.formula,
       weighted = weighted, base.w = base.w, w = w.final, robust = robust, robust.k = robust.k, na.mode = na.mode, present = present)
}

# chance-corrected R^2 of the dispersion regression sqrt(v) ~ Zf vs Zr
dispersionR2 <- function(G, Xloc, Zf, Zr) {
  n <- nrow(G); hi <- hatInfo(Xloc); R <- diag(n) - hi$H
  r <- rowSums((R %*% G) * R); ok <- hi$h < 0.99
  y <- sqrt(pmax(r[ok], 0) / (1 - hi$h[ok])); m <- sum(ok)
  Zf <- as.matrix(Zf)[ok, , drop = FALSE]; Zr <- as.matrix(Zr)[ok, , drop = FALSE]
  rss <- function(Z) { H <- hatInfo(Z)$H; sum(((diag(m) - H) %*% y)^2) }
  df <- qr(Zf)$rank - qr(Zr)$rank; nu <- m - qr(Zf)$rank
  if (df <= 0 || nu <= 0) return(NA_real_)
  rf <- rss(Zf); rr <- rss(Zr)
  (rr - rf - df * rf / nu) / (rr + rf / nu)
}

# hat matrices, ranks and degrees of freedom of a term test, as the C++ kernel needs them
termKernelInputs <- function(Xf, Xr, Zf, Zr, n) {
  hf <- hatInfo(Xf); hr <- hatInfo(Xr)
  Zf <- as.matrix(Zf); Zr <- as.matrix(Zr)
  list(Hf = hf$H, Hr = hr$H, Zf = Zf, Zr = Zr, df = hf$rank - hr$rank, nu = n - hf$rank, qZf = qr(Zf)$rank, qZr = qr(Zr)$rank)
}

# permutation statistics for a term test: F (location) and F.disp under relabelings
termPermutationStats <- function(eff, plan, P) {
  G <- eff$G; Xf <- eff$X; Xr <- eff$Xr; Zf <- eff$Z; Zr <- eff$Zr
  obs <- c(F = unname(eff$location["F"]), F.disp = unname(eff$dispersion["F.disp"]))
  B <- ncol(P); perm <- matrix(NA_real_, B, 2, dimnames = list(NULL, c("F", "F.disp")))
  if (B == 0) return(list(obs = obs, perm = perm))
  need.disp <- is.finite(obs["F.disp"])
  storage.mode(P) <- "integer"
  if (isTRUE(eff$weighted)) {                   # weighted / robust path (C++; R reference: weightedTermStats())
    code <- c(none = 0L, huber = 1L, winsor = 2L)[[eff$robust]]
    perm[, ] <- permuted_term_stats_w(G, Xf, Xr, Zf, Zr, eff$base.w, P, plan$scheme == "freedman-lane", eff$w, need.disp, code, eff$robust.k, 5L)
    return(list(obs = obs, perm = perm))
  }
  # C++ kernel (R references: termTestGower() / dispersionTermTest(), looped per relabeling)
  k <- termKernelInputs(Xf, Xr, Zf, Zr, nrow(G))
  perm[, ] <- if (plan$scheme == "block") {
    permuted_term_stats(G, k$Hf, k$Hr, k$Zf, k$Zr, k$df, k$nu, k$qZf, k$qZr, P, need.disp)
  } else {   # freedman-lane on the reduced location model
    parts <- flGowerParts(G, Xr)
    permuted_term_stats_fl(parts$K1, parts$K2, parts$K3, parts$K4, k$Hf, k$Hr, k$Zf, k$Zr, k$df, k$nu, k$qZf, k$qZr, P, need.disp)
  }
  list(obs = obs, perm = perm)
}

#' Permutation tests of term-level effects (K-level factor) for a set of cell types
#'
#' Companion of [testPairwiseEffects()] for tests of a whole factor: location (PERMANOVA-type F with
#' chance-corrected R^2) and dispersion (F of the per-sample dispersion on the factor), with permutations
#' shared across cell types for the max-statistic combination.
#'
#' @inheritParams testPairwiseEffects
#' @param dispersion.formula formula or NULL: dispersion formula (NULL, the default: the tested variable)
#' @param dist character string, `"cor"` (default), `"l2"` or `"l1"`: distance type of the matrices
#' @param min.samp.per.level integer: minimum samples per level of the tested factor
#' @return list like [testPairwiseEffects()]: `results` (one row per cell type: `R2`, `R2.adj`, `R2.partial`,
#'   `F`, `df`, `r.eff`, `p.location`, `F.disp`, `R2.disp.adj`, `p.dispersion`, adjusted p-values, ...),
#'   `global`, `fits`, `skipped`, `plan`, `notes`, `call.info`
#' @export
#' @param robust character string: robust fit, `"none"` (default), `"huber"` or `"winsor"`
#' @param na.mode character string: treatment of samples absent from a cell type, `"drop"` (default) or `"impute_weak"`
#' @param robust.k numeric: robust tuning constant
testTermEffects <- function(D.list, design, meta, dispersion.formula = NULL, dist = c("cor", "l2", "l1"),
                            permutation = c("auto", "block", "freedman-lane"), n.permutations = 999,
                            block.vars = NULL, min.samp.per.level = 3, seed = NULL, alpha = 0.05, n.cores = 1,
                            return.perm.stats = FALSE, verbose = FALSE, robust = c("none", "huber", "winsor"), na.mode = c("drop", "impute_weak"), robust.k = 1.345,
                            draws = c("core", "r")) {
  dist <- match.arg(dist); permutation <- match.arg(permutation); robust <- match.arg(robust); na.mode <- match.arg(na.mode); draws <- match.arg(draws)
  block.vars <- block.vars %||% design$block.vars   # the model's permutation strata unless overridden
  if (is.null(names(D.list))) names(D.list) <- paste0("CT", seq_along(D.list))
  all.samples <- intersect(rownames(design$F), rownames(meta))
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  gplan <- permutationPlan(design, meta, all.samples, scheme = permutation, block.vars = block.vars, n.permutations = n.permutations, draws = draws)   # enumerated when small
  P.global <- drawSeeded(gplan, n.permutations, seed)
  fits <- lapply(D.list, function(D) termEffectsFromDesign(D, design, meta, dispersion.formula = dispersion.formula, dist = dist,
                                                          min.samp.per.level = min.samp.per.level, robust = robust, na.mode = na.mode, robust.k = robust.k))
  ok <- vapply(fits, function(f) isTRUE(f$ok), logical(1))
  skipped <- data.frame(celltype = names(fits)[!ok], reason = vapply(fits[!ok], function(f) f$reason, character(1)), stringsAsFactors = FALSE, row.names = NULL)
  runOne <- function(ct) {
    eff <- fits[[ct]]
    plan <- permutationPlan(design, meta, eff$samples, scheme = gplan$scheme, block.vars = block.vars, n.permutations = n.permutations)
    sub <- match(eff$samples, all.samples)
    P.ind <- apply(P.global, 2, inducePermutation, sub = sub, sub.plan = plan, plan = gplan)
    if (!is.matrix(P.ind)) P.ind <- matrix(P.ind, ncol = ncol(P.global))          # a single permutation
    st.c <- termPermutationStats(eff, plan, P.ind)
    st.p <- if (plan$exhaustive) termPermutationStats(eff, plan, drawPermutations(plan)) else st.c
    list(plan = plan, obs = st.c$obs, perm.coupled = st.c$perm, perm = st.p$perm)
  }
  cts <- names(fits)[ok]
  runs <- if (n.cores > 1 && length(cts) > 1) sccore::plapply(cts, runOne, n.cores = n.cores, progress = verbose, fail.on.error = TRUE) else lapply(cts, runOne)
  names(runs) <- cts
  rows <- lapply(cts, function(ct) {
    r <- runs[[ct]]; e <- fits[[ct]]; ex <- r$plan$exhaustive; L <- e$location
    data.frame(celltype = ct, R2 = unname(L["R2"]), R2.adj = unname(L["R2.adj"]), R2.partial = unname(L["R2.partial"]),
               F = unname(L["F"]), df = unname(L["df"]), nu = unname(L["nu"]), r.eff = unname(L["r.eff"]),
               p.location = permutationPValue(r$obs["F"], r$perm[, "F"], "greater", ex),
               F.disp = unname(e$dispersion["F.disp"]), R2.disp.adj = e$R2.disp.adj,
               p.dispersion = permutationPValue(r$obs["F.disp"], r$perm[, "F.disp"], "greater", ex),
               n = e$n, scheme = r$plan$scheme, n.perm = nrow(r$perm), n.perm.distinct = r$plan$n.distinct, exhaustive = ex,
               p.floor = r$plan$p.floor, stringsAsFactors = FALSE, row.names = NULL)
  })
  results <- do.call(rbind, rows); if (is.null(results)) results <- data.frame()
  global <- data.frame(effect = c("location", "dispersion"), p = NA_real_, stringsAsFactors = FALSE)
  if (nrow(results)) {
    results$padj.location <- stats::p.adjust(results$p.location, "BH"); results$padj.dispersion <- stats::p.adjust(results$p.dispersion, "BH")
    for (eff in c("location", "dispersion")) {
      col <- if (eff == "location") "F" else "F.disp"
      obs <- vapply(runs, function(r) unname(r$obs[col]), numeric(1))
      perm <- sapply(runs, function(r) r$perm.coupled[, col]); if (!is.matrix(perm)) perm <- matrix(perm, ncol = length(runs))
      mu <- colMeans(perm, na.rm = TRUE); sdv <- apply(perm, 2, stats::sd, na.rm = TRUE); sdv[!is.finite(sdv) | sdv == 0] <- NA
      z.obs <- (obs - mu) / sdv; z.perm <- sweep(sweep(perm, 2, mu), 2, sdv, "/")
      usable <- is.finite(z.obs)
      if (any(usable)) {
        mx <- apply(z.perm[, usable, drop = FALSE], 1, max, na.rm = TRUE)
        add1 <- as.numeric(!gplan$exhaustive)
        global$p[global$effect == eff] <- (sum(mx >= max(z.obs[usable]) - 1e-12) + add1) / (length(mx) + add1)
        results[[paste0("p.fwer.", eff)]] <- ifelse(usable, (vapply(z.obs, function(z) sum(mx >= z - 1e-12), numeric(1)) + add1) / (length(mx) + add1), NA_real_)
      } else results[[paste0("p.fwer.", eff)]] <- NA_real_
    }
    results$flags <- vapply(seq_len(nrow(results)), function(i) {
      f <- character(0); r <- results[i, ]
      if (r$p.floor > alpha / 10) f <- c(f, "few-permutations")
      if (r$scheme == "freedman-lane") f <- c(f, "approximate-scheme")
      if (is.finite(r$r.eff) && r$scheme == "freedman-lane" && r$r.eff > r$n) f <- c(f, "large-effective-dimension")
      paste(f, collapse = ";")
    }, character(1))
    results <- results[order(results$R2.adj, decreasing = TRUE), ]; rownames(results) <- NULL
  }
  # notes of the cell types' own plans, one line per kind of note with the cell types that share it
  ct.notes <- unlist(lapply(names(runs), function(ct) setNames(runs[[ct]]$plan$notes, rep(ct, length(runs[[ct]]$plan$notes)))))
  notes <- unique(c(gplan$notes, groupNotes(ct.notes)))
  list(results = results, global = global, fits = fits, skipped = skipped, plan = gplan, notes = notes,
       perm.stats = if (return.perm.stats) lapply(runs, `[[`, "perm") else NULL,
       call.info = list(dist = dist, permutation = permutation, n.permutations = n.permutations, seed = seed,
                        dispersion.formula = dispersion.formula, block.vars = block.vars))
}

# ---- adjusted distances and influence ------------------------------------------------------------

# Sample distances with the nuisance part of the design removed: G_adj = R_Z G R_Z (a proper Gram matrix),
# returned on the scale of the input distance (`cor`/`l1`: squared form as is, `l2`: square root).
adjustedDistanceMatrix <- function(G, Z, dist) {
  n <- nrow(G)
  Ga <- if (is.null(Z) || !ncol(Z)) G else { R <- diag(n) - hatInfo(Z)$H; R %*% G %*% R }
  D2 <- uncenterGower(Ga)
  if (dist == "l2") sqrt(D2) else D2
}

nuisanceColumns <- function(eff, design) {
  if (identical(eff$kind, "term")) return(eff$Xr)
  X <- eff$X; cvec <- eff$contrast
  N <- contrastNullBasis(cvec)
  if (is.null(N) || !ncol(N)) return(NULL)
  Zn <- X %*% N
  Zn[, colSums(abs(Zn)) > 1e-12, drop = FALSE]
}

# ---- results assembly ----------------------------------------------------------------------------

effectRowsContrast <- function(res, test.label, test.id) {
  w <- res$results
  if (!nrow(w)) return(NULL)
  z <- stats::qnorm(0.975)
  one <- function(eff) {
    stat <- if (eff == "shift") w$F else w[[eff]]
    se <- w[[paste0("se.", eff)]]
    data.frame(test = test.label, test.id = test.id, celltype = w$celltype, effect = eff,
               estimate = w[[eff]], estimate.norm = w[[paste0(eff, ".norm")]], se.jk = se,
               ci.low = w[[eff]] - z * se, ci.high = w[[eff]] + z * se,
               statistic = stat, p = w[[paste0("p.", eff)]], padj = w[[paste0("padj.", eff)]], p.fwer = w[[paste0("p.fwer.", eff)]],
               n = w$n, n.ref = w$n.ref, n.alt = w$n.alt, scheme = w$scheme, n.perm = w$n.perm, n.perm.distinct = w$n.perm.distinct,
               p.floor = if (eff == "total" && !is.null(w$p.floor.total)) w$p.floor.total else w$p.floor, flags = w$flags, stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(c("shift", "var", "total"), one))
}

effectRowsTerm <- function(res, test.label, test.id) {
  w <- res$results
  if (!nrow(w)) return(NULL)
  mk <- function(eff, est, stat, p, padj, pf) data.frame(test = test.label, test.id = test.id, celltype = w$celltype, effect = eff,
    estimate = est, estimate.norm = est, se.jk = NA_real_, ci.low = NA_real_, ci.high = NA_real_, statistic = stat, p = p, padj = padj, p.fwer = pf,
    n = w$n, n.ref = NA_integer_, n.alt = NA_integer_, scheme = w$scheme, n.perm = w$n.perm, n.perm.distinct = w$n.perm.distinct,
    p.floor = w$p.floor, flags = w$flags, stringsAsFactors = FALSE)
  rbind(mk("location", w$R2.adj, w$F, w$p.location, w$padj.location, w$p.fwer.location),
        mk("dispersion", w$R2.disp.adj, w$F.disp, w$p.dispersion, w$padj.dispersion, w$p.fwer.dispersion))
}

#' Expression-shift tests for every test of a model
#'
#' Runs [testPairwiseEffects()] (contrast tests) or [testTermEffects()] (term tests) per test of a
#' `cacoaModel` on per-cell-type sample distance matrices and assembles the long results table.
#'
#' @param D.list list of sample x sample distance matrices, one per cell type (named by cell type)
#' @param model `cacoaModel` from [buildCacoaModel()] (or `cao$model`): the model whose tests are run
#' @param dist character string, `"cor"` (default), `"l2"` or `"l1"`: distance type of the matrices
#' @param permutation character string, `"auto"` (default), `"block"` or `"freedman-lane"`: permutation scheme, passed to the
#'   engine
#' @param n.permutations integer: number of relabelings of the samples for the p-values
#' @param block.vars character vector or NULL: metadata columns defining permutation strata (default: the model's
#'   `block.vars`)
#' @param bias.correct,influence logical: passed to the engine (see [testPairwiseEffects()])
#' @param min.samp.per.level integer: minimum samples per level, passed to the engine
#' @param seed integer or NULL: seed of the relabelings (NULL: taken from R's random stream)
#' @param alpha numeric in (0, 1): significance level, passed to the engine
#' @param n.cores integer: number of cores
#' @param verbose logical: print progress
#' @param n.cells table or matrix (cell types x samples) of cell counts, or NULL: optional (attached to the distance matrices)
#' @return list: `results` (long table: one row per test x cell type x effect), `wide` (per test, the engine's
#'   table), `global` (per test x effect), `fits`, `skipped`, `adjusted.distances` (per test, per cell type),
#'   `influence` (per test: samples x cell types matrix of the change in shift when the sample is left out),
#'   `distances`, `model`, `notes`, `settings`
#' @export
#' @param robust character string: robust fit, `"none"` (default), `"huber"` or `"winsor"`; recorded in `settings`
#' @param na.mode character string: treatment of samples absent from a cell type, `"drop"` (default) or `"impute_weak"`;
#'   recorded in `settings`
#' @param robust.k numeric: robust tuning constant; recorded in `settings`
#' @param cell.number.adjust logical: per-sample 1 / n.cells term in the dispersion design, `var` at equal cell numbers (default
#'   TRUE; needs the `n.cells` attribute of the distance matrices)
#' @param residual.scale character string or NULL: see [testPairwiseEffects()]
#' @param draws character string, `"core"` (default) or `"r"`: see [testPairwiseEffects()]
expressionShiftsForModel <- function(D.list, model, dist = "cor", permutation = "auto", n.permutations = 999, block.vars = model$block.vars,
                                     bias.correct = TRUE, influence = TRUE, min.samp.per.level = 3, seed = NULL, alpha = 0.05,
                                     n.cores = 1, verbose = FALSE, n.cells = NULL, robust = "none", na.mode = "drop", robust.k = 1.345, cell.number.adjust = TRUE,
                                     residual.scale = NULL, draws = c("core", "r")) {
  draws <- match.arg(draws)
  meta <- model$meta
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  per.test <- lapply(model$tests, function(t) {
    if (t$kind == "contrast") {
      r <- testPairwiseEffects(D.list, t$design, meta, dispersion.formula = model$dispersion.formula, dist = dist, permutation = permutation,
                               n.permutations = n.permutations, block.vars = block.vars, bias.correct = bias.correct, influence = influence,
                               min.samp.per.level = min.samp.per.level, seed = seed, alpha = alpha, n.cores = n.cores, verbose = verbose,
                               robust = robust, na.mode = na.mode, robust.k = robust.k, cell.number.adjust = cell.number.adjust, residual.scale = residual.scale, draws = draws)
      r$rows <- effectRowsContrast(r, t$label, t$id)
    } else {
      r <- testTermEffects(D.list, t$design, meta, dispersion.formula = model$dispersion.formula, dist = dist, permutation = permutation,
                           n.permutations = n.permutations, block.vars = block.vars, min.samp.per.level = min.samp.per.level, seed = seed,
                           alpha = alpha, n.cores = n.cores, verbose = verbose, robust = robust, na.mode = na.mode, robust.k = robust.k, draws = draws)
      r$rows <- effectRowsTerm(r, t$label, t$id)
    }
    r$global$test <- t$label; r$global$test.id <- t$id
    # adjusted distances and influence per cell type
    r$adjusted.distances <- Map(function(e, ct) if (isTRUE(e$ok)) {
      M <- adjustedDistanceMatrix(e$G, nuisanceColumns(e, t$design), dist)
      if (!is.null(n.cells) && ct %in% rownames(n.cells)) attr(M, "n.cells") <- setNames(as.numeric(n.cells[ct, rownames(M)]), rownames(M))
      M } else NULL, r$fits, names(r$fits))
    r$adjusted.distances <- Filter(Negate(is.null), r$adjusted.distances)
    if (t$kind == "contrast" && influence) {
      ok <- Filter(function(e) isTRUE(e$ok) && !is.null(e$influence), r$fits)
      if (length(ok)) {
        samples <- rownames(meta)
        infl <- lapply(c("shift", "var", "total"), function(eff) {
          m <- matrix(NA_real_, length(samples), length(ok), dimnames = list(samples, names(ok)))
          for (ct in names(ok)) { e <- ok[[ct]]; m[rownames(e$influence$effects), ct] <- e$influence$effects[, eff] - e[[eff]] }
          m
        })
        names(infl) <- c("shift", "var", "total"); r$influence <- infl
      }
    }
    r
  })
  names(per.test) <- vapply(model$tests, `[[`, character(1), "label")
  results <- do.call(rbind, Filter(Negate(is.null), lapply(per.test, `[[`, "rows")))
  if (is.null(results)) results <- data.frame()
  rownames(results) <- NULL
  global <- do.call(rbind, lapply(per.test, `[[`, "global")); rownames(global) <- NULL
  skipped <- do.call(rbind, Map(function(r, nm) if (nrow(r$skipped)) cbind(test = nm, r$skipped) else NULL, per.test, names(per.test)))
  if (is.null(skipped)) skipped <- data.frame(test = character(0), celltype = character(0), reason = character(0))
  rownames(skipped) <- NULL
  list(results = results, wide = lapply(per.test, `[[`, "results"), global = global, fits = lapply(per.test, `[[`, "fits"),
       skipped = skipped, adjusted.distances = lapply(per.test, `[[`, "adjusted.distances"), influence = lapply(per.test, `[[`, "influence"),
       distances = D.list, model = model, notes = unique(unlist(lapply(per.test, `[[`, "notes"))),
       settings = list(dist = dist, permutation = permutation, n.permutations = n.permutations, seed = seed, block.vars = block.vars,
                       bias.correct = bias.correct, influence = influence, min.samp.per.level = min.samp.per.level, alpha = alpha,
                       robust = robust, na.mode = na.mode, robust.k = robust.k, cell.number.adjust = cell.number.adjust))
}

# short settings key for caches
settingsKey <- function(...) {
  x <- list(...)
  if (requireNamespace("rlang", quietly = TRUE) && exists("hash", asNamespace("rlang"))) rlang::hash(x) else paste(deparse(x), collapse = "")
}

# p-values rounded to 2 significant digits for display, with one more digit where rounding would carry a value below
# `alpha` up to it (0.0497 is shown as 0.0497, not 0.05)
signifBelow <- function(p, alpha = 0.05, digits = 2) ifelse(is.finite(p) & p < alpha & signif(p, digits) >= alpha, signif(p, digits + 1), signif(p, digits))

#' @exportS3Method base::print
print.cacoaExpressionShifts <- function(x, digits = 2, ...) {
  s <- x$settings; alpha <- s$alpha %||% 0.05
  if (is.null(x$results) || !nrow(x$results)) { cat("Expression shifts: no cell type could be tested\n"); return(invisible(x)) }
  for (t in unique(x$results$test.id)) {
    d <- fillColumns(x$results[x$results$test.id == t, ], c("estimate.norm", "n"))
    effs <- intersect(effectOrder, unique(d$effect))
    prov <- permutationPhrase(modelProvenance(x$model, t, extra = if (identical(s$statistic, "gsd") && !any(d$effect %in% c("location", "dispersion"))) "statistic gsd" else sprintf("distance %s", s$dist)), d)
    cat(sprintf("Expression shifts: %s\n", prov))
    cts <- unique(d$celltype)
    tab <- data.frame(celltype = cts, n = d$n[match(cts, d$celltype)], stringsAsFactors = FALSE)
    r0 <- d[d$effect %in% c("shift", "location"), ]
    if ("n.gsd" %in% names(d) && any(is.finite(r0$n.gsd))) {   # gsd run: samples of the test, and of the magnitudes (more cells per sample)
      tab$n.mag <- tab$n; tab$n <- r0$n.gsd[match(cts, r0$celltype)] }
    # small effects (a numeric tested variable per unit, e.g. per year) keep significant digits instead of rounding to 0
    rnd <- function(v) { m <- suppressWarnings(max(abs(v), na.rm = TRUE)); if (is.finite(m) && m > 0 && m < 0.1) signif(v, digits) else round(v, digits) }
    for (e in effs) {
      r <- d[d$effect == e, ]; i <- match(cts, r$celltype)
      tab[[e]] <- rnd(r$estimate.norm[i]); tab[[paste0("padj.", e)]] <- signifBelow(r$padj[i], alpha)
    }
    r1 <- d[d$effect == effs[1], ]; pa <- r1$padj[match(cts, r1$celltype)]   # counted unrounded
    o <- order(-r1$estimate.norm[match(cts, r1$celltype)], na.last = TRUE); tab <- tab[o, ]; pa <- pa[o]; rownames(tab) <- NULL
    print(tab, row.names = FALSE)
    g <- x$global[x$global$test.id == t, ]
    cat(sprintf("  %d of %d cell types with a significant %s (BH %.0f%%); global p: %s\n", sum(!is.na(pa) & pa < alpha), nrow(tab), effs[1],
                100 * alpha, paste(sprintf("%s %.3g", g$effect, g$p), collapse = ", ")))
  }
  xr <- fillColumns(x$results, "estimate.norm")
  nm <- unique(xr$celltype[xr$effect %in% c("shift", "location") & !is.finite(xr$estimate.norm) & is.finite(xr$p)])
  if (length(nm)) cat(sprintf("  tested without a magnitude (fewer than %s samples per level with >= %s cells): %s\n", s$gsd$min.samp.per.level %||% 2,
                              s$min.cells.magnitude %||% 10, paste(nm, collapse = ", ")))
  nt <- if (!is.null(x$skipped) && nrow(x$skipped)) setdiff(unique(x$skipped$celltype), x$results$celltype) else character(0)
  if (length(nt)) cat(sprintf("  not tested: %s\n", paste(nt, collapse = ", ")))
  cat("  (normalized effects; full tables in $results and $wide)\n")
  invisible(x)
}

# replace the model-level permutation phrase of a provenance string by what the results actually used
permutationPhrase <- function(prov, d) {
  np <- max(d$n.perm, na.rm = TRUE)
  exact <- all(abs(d$n.perm - d$n.perm.distinct) < 0.5, na.rm = TRUE)
  prov <- sub(" \\(floor [^)]*\\)", "", prov)
  # cell types with a single possible labeling (no relabeling within the blocks) are reported apart, not as a floor of 1
  none <- is.finite(d$n.perm.distinct) & d$n.perm.distinct < 1.5
  fl <- if (any(!none & is.finite(d$p.floor))) range(d$p.floor[!none], na.rm = TRUE) else c(1, 1)
  fl.txt <- if (diff(fl) > 1e-12) sprintf("%.2g-%.2g", fl[1], fl[2]) else sprintf("%.2g", fl[1])
  n.none <- length(unique(d$celltype[none]))
  if (n.none) fl.txt <- sprintf("%s; %d cell type%s with no relabeling", fl.txt, n.none, if (n.none > 1) "s" else "")
  sub("([a-z-]+) permutations", sprintf("%s %s\\1 permutations (smallest p %s)", if (exact && length(unique(d$n.perm)) > 1) paste0("up to ", np) else np, if (exact) "exact " else "", fl.txt), prov)
}

#' Distance of each sample from its fitted position, per cell type
#'
#' The residual of the distance model: for every cell type, how far each sample's expression profile lies from the position the
#' model fits for it (the squared residual distance, corrected for the sample's leverage), relative to the typical (median)
#' sample of that cell type, as a log2 ratio: 0 = a typical sample, 1 = twice as far from the fit as typical.
#'
#' @param D.list list of sample x sample distance matrices, one per cell type (named by cell type)
#' @param model `cacoaModel` from [buildCacoaModel()] (or `cao$model`): the design of its first (or `test`-th) test is used
#' @param dist character string, `"cor"` (default), `"l2"` or `"l1"`: distance type of the matrices
#' @param test integer: index of the test
#' @return samples x cell types matrix (NA: sample not in the cell type)
#' @export
shiftSampleResiduals <- function(D.list, model, dist = "cor", test = 1) {
  Fm <- model$tests[[test]]$design$F %||% model$F; samples <- rownames(Fm)
  out <- matrix(NA_real_, length(samples), length(D.list), dimnames = list(samples, names(D.list)))
  for (ct in names(D.list)) {
    D <- D.list[[ct]]; sm <- intersect(samples, rownames(D)); if (length(sm) < 4) next
    X <- Fm[sm, , drop = FALSE]; X <- X[, colSums(abs(X)) > 1e-12, drop = FALSE]
    hi <- tryCatch(hatInfo(X), error = function(e) NULL); if (is.null(hi) || length(sm) - hi$rank < 2) next
    G <- gowerCenter(asSquaredDistance(D[sm, sm], dist)); R <- diag(length(sm)) - hi$H
    r <- rowSums((R %*% G) * R); ok <- hi$h < 1 - 1e-8; v <- rep(NA_real_, length(sm)); v[ok] <- pmax(r[ok], 0) / (1 - hi$h[ok])
    md <- stats::median(v, na.rm = TRUE); if (is.finite(md) && md > 0) out[sm, ct] <- 0.5 * log2(pmax(v, md * 1e-3) / md)   # ratio of distances (square roots)
  }
  out
}

# Notes named by cell type, one line per kind of note: notes that differ only in their numbers are merged, the numbers given as ranges
# ("B, NK (2 cell types): 7-30 of the 7-32 levels ...")
groupNotes <- function(x) {
  if (!length(x)) return(character(0))
  tmpl <- gsub("[0-9]+(\\.[0-9]+)?", "%s", unname(x))
  vapply(split(seq_along(x), factor(tmpl, levels = unique(tmpl))), function(ix) {
    cts <- unique(names(x)[ix]); txt <- unname(x[ix])
    if (length(ix) == 1) return(sprintf("%s: %s", cts, txt))
    nums <- regmatches(txt, gregexpr("[0-9]+(\\.[0-9]+)?", txt))
    k <- length(nums[[1]])
    rng <- vapply(seq_len(k), function(j) { v <- as.numeric(vapply(nums, `[`, character(1), j)); if (min(v) == max(v)) format(min(v)) else sprintf("%s-%s", format(min(v)), format(max(v))) }, character(1))
    body <- if (k) do.call(sprintf, c(list(gsub("%(?!s)", "%%", tmpl[ix[1]], perl = TRUE)), as.list(rng))) else txt[1]
    sprintf("%s (%d cell types): %s", paste(cts, collapse = ", "), length(cts), body)
  }, character(1), USE.NAMES = FALSE)
}

#' Pseudobulk expression per cell type and sample from one count matrix
#'
#' The same result as [pseudobulkPerCellType()] (the same gene filter, transform and tables), computed in one pass over the joint
#' count matrix in compiled code instead of per-sample slices: the counts are summed per (cell type, sample, gene) with the
#' detection counts, library sizes and cell counts, and the R code only filters and transforms them.
#'
#' @param cm matrix of counts (genes x cells, or cells x genes with `cells.are.rows`; sparse dgCMatrix accepted) with cell and
#'   gene names
#' @param cells.are.rows logical: whether the cells are the rows of `cm`
#' @param samples character vector: the samples to use, in order (the samples of the metadata)
#' @inheritParams pseudobulkPerCellType
#' @return as [pseudobulkPerCellType()]
#' @export
pseudobulkFromCounts <- function(cm, cells.are.rows, cell.groups, sample.per.cell, samples, min.cells.per.sample = 10, min.gene.frac = 0.01, genes = NULL,
                                 normalization = c("library", "selected"), scale = if (match.arg(normalization) == "library") "median" else 1e3) {
  normalization <- match.arg(normalization)
  cell.groups <- droplevels(as.factor(cell.groups)); types <- levels(cell.groups); all.samples <- samples
  cells <- if (cells.are.rows) rownames(cm) else colnames(cm); gene.names <- if (cells.are.rows) colnames(cm) else rownames(cm)
  if (is.null(cells) || is.null(gene.names)) stop("cm needs cell and gene names")
  in.groups <- cells %in% names(cell.groups)
  sc <- match(as.character(sample.per.cell[cells]), all.samples); sc[!in.groups] <- NA     # cells of the pseudobulk: in cell.groups and in a used sample
  tc <- match(as.character(cell.groups[cells]), types)
  cm <- methods::as(methods::as(methods::as(cm, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  r <- pseudobulk_sums(cm, cells.are.rows, as.integer(sc), as.integer(tc), length(all.samples), length(types))
  used <- !is.na(sc)
  if (identical(scale, "median")) scale <- stats::median(r$lib[used])
  scale <- as.numeric(scale); if (length(scale) != 1 || !is.finite(scale) || scale <= 0) stop("scale must be 'median' or a positive number")
  if (is.null(genes)) {
    genes <- lapply(seq_along(all.samples), function(j) if (r$n_sample[j] > 0) gene.names[r$det_sample[, j] / r$n_sample[j] > min.gene.frac] else character(0)) %>%
      unlist() %>% table() %>% {. / length(all.samples) > 0.1} %>% which() %>% names()
  }
  if (!length(genes)) stop("no genes pass the expression filter")
  gi <- match(genes, gene.names)   # genes absent from the matrix count as zero (sccore::extendMatrix())
  pick <- function(M, cols) { out <- matrix(0, length(genes), length(cols), dimnames = list(genes, NULL)); ok <- !is.na(gi); out[ok, ] <- M[gi[ok], cols, drop = FALSE]; out }
  nt <- length(types)
  cm.per.type <- lapply(sccore::sn(types), function(ct) {
    t <- match(ct, types)
    mat <- matrix(NA_real_, length(all.samples), length(genes), dimnames = list(all.samples, genes)); N <- setNames(rep(NA_real_, length(all.samples)), all.samples)
    pres <- which(r$n_sample > 0 & r$ncells[t, ] >= min.cells.per.sample)
    if (length(pres)) { mat[pres, ] <- t(pick(r$sums, t + (pres - 1) * nt)); N[pres] <- r$N[t, pres] }
    tot <- if (normalization == "library") N else rowSums(mat, na.rm = TRUE)
    tot <- pmax(1, tot); tot[rowSums(!is.na(mat)) == 0] <- NA
    log10(mat / tot * scale + 1)
  })
  n.cells <- table(cell.groups, factor(as.character(sample.per.cell[names(cell.groups)]), levels = all.samples))
  det <- t(pick(r$det_type, seq_len(nt))); dimnames(det) <- list(types, genes)
  det.frac <- det / pmax(1, as.numeric(rowSums(n.cells)[types]))
  list(cm.per.type = cm.per.type, n.cells = n.cells, genes = genes, det.frac = det.frac, scale = scale, normalization = normalization)
}

# genes x cells counts (a dgCMatrix) of the given cells and genes from a cells x genes matrix, with the cells' library sizes over
# all genes: the transpose, subset and column extension (genes absent from the matrix as empty rows) in one compiled pass
transposeCountsSubset <- function(cm, cells, genes) {
  cm <- methods::as(methods::as(methods::as(cm, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  r <- sparse_transpose_subset(cm, match(cells, rownames(cm)), match(genes, colnames(cm)))
  out <- methods::new("dgCMatrix", i = r$i, p = r$p, x = r$x, Dim = c(r$nrow, r$ncol), Dimnames = list(genes, cells))
  list(cm = out, lib = stats::setNames(r$lib, cells))
}
