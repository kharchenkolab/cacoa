## The split-sample test of gene programs (plans/GENE_PROGRAMS_PLAN.md, D): programs found on a random half of the samples,
## each tested on the other half by the shift map on its genes alone, so that the test half never took part in choosing the genes.

#' Split the samples into a discovery half and a test half
#'
#' A random half of the samples per level of the tested variable (the discovery half) and the rest (the test half).
#' @param meta data.frame, one row per sample (row names = sample ids): sample table
#' @param test character string: the tested variable, as given to the analyses (`"var"` or `"var: B vs A"`)
#' @param seed integer: seed of the split, drawn from the core's generator: the same seed gives the same split in R and Python
#'   (the R generator is not used)
#' @param samples character vector of sample ids: the samples to split (default: all rows of `meta`)
#' @return list: `discovery` and `test`, two vectors of sample names
#' @export
splitSamples <- function(meta, test, seed = 1, samples = rownames(meta)) {
  var <- trimws(strsplit(test, ":", fixed = TRUE)[[1]][1]); if (!var %in% colnames(meta)) stop(sprintf("'%s' is not a column of the sample table", var))
  samples <- sort(intersect(samples, rownames(meta)), method = "radix"); lev <- as.character(meta[samples, var])   # byte order, as Python, whatever the table's order
  disc <- character(0); levels <- sort(unique(lev), method = "radix")   # byte order, as Python's sorted()
  for (k in seq_along(levels)) {   # per level a random half (the core's generator); an odd count's extra sample by a coin of the same generator
    ids <- samples[lev == levels[k]]; ids <- ids[random_order_core(length(ids), as.numeric(seed) + k - 1)]
    n <- length(ids) %/% 2 + if (length(ids) %% 2 == 1 && random_order_core(2L, as.numeric(seed) + 7919 * k)[1] == 2L) 1L else 0L
    disc <- c(disc, ids[seq_len(n)])
  }
  disc <- sort(disc, method = "radix"); list(discovery = disc, test = setdiff(samples, disc))
}

#' Split-sample test of gene programs
#'
#' Programs are found on the discovery half of the samples (the shift map with its per-gene evidence, `keep.genes = TRUE`,
#' then the clustering of [Cacoa]'s `estimateGenePrograms()`: the `n.top.genes` genes changed in the most cells, PAM), and
#' each program is tested on the other half by the shift map on the program's genes alone, at the same scale, under
#' relabelings of the test half only. The test half took no part in choosing the genes, so its p-values are exact.
#' @param cm sparse matrix (dgCMatrix, genes x cells) of counts of the tested genes (as [scanShiftScales()])
#' @param sample.per.cell factor or character vector named by cell: sample of each cell
#' @param graph `igraph` cell graph (vertex names = cell ids) over the columns of `cm`
#' @param sample.meta data.frame, one row per sample (row names = sample ids): sample table
#' @param formula formula or character string: the model's location formula, as in [buildCacoaModel()] (built per half)
#' @param test character string: what to test, as in [buildCacoaModel()] (`"var"` or `"var: B vs A"`)
#' @param block.vars character vector or NULL: metadata columns defining permutation strata, as in [buildCacoaModel()]
#' @param discovery character vector of sample ids or NULL: the discovery samples (default: [splitSamples()] with `split.seed`)
#' @param split.seed integer: seed of the split
#' @param scale numeric in (0, 1): the neighbourhood scale (share of the cells; one value)
#' @param n.permutations integer: relabelings of each shift map
#' @param seed integer: seed of the relabelings of each shift map
#' @param n.programs integer: number of programs
#' @param method character string: `"pam"` (default) or `"ward"`: the clustering of the genes' effects (see `effectGenePrograms()`)
#' @param n.top.genes integer: genes clustered: those changed (|z| >= `min.z`) in the most cells of the discovery map (default
#'   1000)
#' @param min.z numeric: a gene counts as changed in a cell at |z| >= min.z (the gene selection and `min.change.frac`; default 2,
#'   as `estimateGenePrograms(changed.z = 2)` and Python `z_min`)
#' @param max.z numeric: unused (the programs cluster the genes' effects; kept for compatibility)
#' @param min.change.frac numeric in [0, 1): the gene filter of `estimateGenePrograms()` (share of the cells with a nonzero z)
#' @param alpha numeric in (0, 1): the FDR level of the calls counted in `summary`
#' @param groups factor named by cell or NULL: optional cell groups (the group-level test per program)
#' @param lib numeric vector named by cell, or NULL: library sizes of the cells (default: the column sums of `cm`; given when `cm`
#'   holds a gene subset)
#' @param n.cores integer: threads
#' @param verbose logical: progress messages
#' @param ... further named arguments of [scanShiftScales()]
#' @return list: `discovery.samples`, `test.samples`, `programs` (as `estimateGenePrograms()`: `genes.per.clust`, `program.scores`
#'   over the discovery cells, ...), `discovery` (the discovery scan), `tests` (per program the scan of the test half on its genes:
#'   `q`, `p`, `Z`, `group.test`), `test.all` (the test half on all genes, whose noise curves the program maps use), `summary` (per program: genes, cells tested, share called at `alpha`, median z, the smallest
#'   group p-value) and `settings`
#' @export
splitTestGenePrograms <- function(cm, sample.per.cell, graph, sample.meta, formula, test, block.vars = NULL, discovery = NULL, split.seed = 1, scale = 0.05,
                                  n.permutations = 199, seed = 1, n.programs = 10, method = c("pam", "ward"), n.top.genes = 1000, min.z = 2, max.z = 5, min.change.frac = 0.01, alpha = 0.1,
                                  groups = NULL, lib = NULL, n.cores = 1, verbose = FALSE, ...) {
  method <- match.arg(method); cells <- colnames(cm); spc <- stats::setNames(as.character(sample.per.cell[cells]), cells)
  if (anyNA(spc)) stop("every column of cm needs a sample"); if (length(scale) != 1) stop("scale: one value")
  if (is.null(lib)) lib <- Matrix::colSums(cm); lib <- stats::setNames(as.numeric(lib[cells]), cells)
  present <- intersect(rownames(sample.meta), unique(spc))
  sp <- if (is.null(discovery)) splitSamples(sample.meta, test, split.seed, present) else list(discovery = intersect(present, discovery), test = setdiff(present, discovery))
  if (length(sp$discovery) < 2 || length(sp$test) < 2) stop("each half needs at least two samples")
  half <- function(samples) {
    cl <- cells[spc %in% samples]; g <- igraph::induced_subgraph(graph, cl); g <- igraph::permute(g, match(igraph::V(g)$name, cl))
    list(cells = cl, graph = g, model = buildCacoaModel(sample.meta[samples, , drop = FALSE], formula = formula, test = test, block.vars = block.vars),
         spc = stats::setNames(droplevels(factor(spc[cl], levels = samples)), cl), lib = lib[cl], groups = if (is.null(groups)) NULL else groups[cl])
  }
  hd <- half(sp$discovery); ht <- half(sp$test)
  run <- function(h, genes, keep, nc = NULL) scanShiftScales(cm[genes, h$cells, drop = FALSE], h$spc, h$graph, h$model, h$model$meta, scale = scale, n.permutations = n.permutations, seed = seed,
                                                  n.cores = n.cores, verbose = verbose, keep.genes = keep, lib = h$lib, groups = h$groups, noise.curves = nc, ...)
  if (verbose) message(sprintf("discovery: %d samples, %d cells; test: %d samples, %d cells", length(sp$discovery), length(hd$cells), length(sp$test), length(ht$cells)))
  sd <- run(hd, rownames(cm), TRUE)
  z <- Matrix::drop0(sd$genes[[1]]$z); pz <- sd$genes[[1]]$prec   # the programs of the discovery half, as estimateGenePrograms(source = "shift.map")
  if (is.finite(n.top.genes) && n.top.genes < ncol(z)) { frac <- Matrix::colMeans(abs(z) >= min.z); z <- z[, names(sort(frac, decreasing = TRUE))[seq_len(n.top.genes)], drop = FALSE] }
  pr <- tryCatch(effectGenePrograms(z, pz[rownames(z), colnames(z), drop = FALSE], n.programs = n.programs, method = method, min.z = min.z,
                                    min.change.frac = min.change.frac, verbose = verbose),
                 error = function(e) stop(sub("genes pass the filter", "genes pass the filter on the discovery half", conditionMessage(e)), call. = FALSE))
  st0 <- run(ht, rownames(cm), FALSE)   # the test half on all genes: its noise curves serve the per-program maps (a program's genes alone are too few to fit them)
  tests <- lapply(pr$genes.per.clust, function(gs) run(ht, gs, FALSE, st0$noise.curves[[1]]))
  summary <- do.call(rbind, lapply(names(tests), function(p) {
    s <- tests[[p]]; q <- s$q; fin <- is.finite(q); gt <- s$group.test[[1]]
    data.frame(program = p, n.genes = length(pr$genes.per.clust[[p]]), n.cells.tested = sum(fin), called = if (any(fin)) mean(q[fin] < alpha) else NA_real_,
               median.z = stats::median(s$Z[, 1], na.rm = TRUE), group.p.min = if (!is.null(gt) && any(is.finite(gt$p.perm))) min(gt$p.perm, na.rm = TRUE) else NA_real_,
               row.names = p, stringsAsFactors = FALSE)
  }))
  list(discovery.samples = sp$discovery, test.samples = sp$test, programs = pr, discovery = sd, test.all = st0, tests = tests, summary = summary,
       settings = list(scale = scale, n.permutations = n.permutations, alpha = alpha, split.seed = split.seed, seed = seed, n.top.genes = n.top.genes))
}
