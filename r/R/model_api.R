## Workflow API layer (Track B): options, test grammar, reference-level heuristics, the stored model
## object (`cacoaModel`) and the metadata audit (`describeMetadata`).
##
## Vocabulary used everywhere: a *test* is one question about the design. A test is either a
## "contrast" (two settings of the design are compared: alt vs ref, or a numeric step) and reports
## shift / var / total, or a "term" (a K-level factor tested as a whole) and reports location /
## dispersion / any difference.

# ---- options -------------------------------------------------------------------------------------

#' Default analysis options
#'
#' Options used by every analysis method of a `Cacoa` object unless the call sets the argument explicitly
#' (explicit argument > `setOptions()` > these defaults). See `Cacoa$setOptions()`.
#'
#' @return named list
#' @export
cacoaDefaultOptions <- function() {
  list(
    n.permutations = 999,          # permutations for every permutation test
    seed = 1,                      # integer seed; NULL draws from R's RNG
    alpha = 0.05,                  # significance level for flags and plot marks
    p.adjust.method = "BH",        # adjustment across cell types within a test
    n.cores = 1,
    verbose = TRUE,
    plot.provenance = FALSE,       # provenance subtitle on result plots (the model and permutations; off: the plots stay clean)
    min.samp.per.level = 3,        # minimum samples at each contrasted level per cell type
    dist = "cor",                  # expression distance: gene-centred cosine
    permutation = "auto",          # permutation scheme: auto / block / freedman-lane
    numeric.step = 1,              # step for numeric tests (per unit); per-SD is reported as well
    robust = "none",               # robust fit of the distance model: none / huber / winsor (samples with outlying residual distances)
    na.mode = "drop",              # samples absent from a cell type: drop (fit on the present ones) / impute_weak (kept with a near-zero weight)
    robust.k = 1.345,              # robust tuning constant (robust standard deviations of the residual sizes)
    type.gene.frac = 0.05          # per cell type: the genes detected in >= this fraction of its cells (gsd test and sample distances)
  )
}

checkOptionValues <- function(opts) {
  chk <- function(cond, msg) if (!cond) stop(msg, call. = FALSE)
  if (!is.null(opts$n.permutations)) chk(is.numeric(opts$n.permutations) && opts$n.permutations >= 1, "n.permutations must be a positive number")
  if (!is.null(opts$seed)) chk(is.numeric(opts$seed) && length(opts$seed) == 1, "seed must be a single number or NULL")
  chk(is.numeric(opts$alpha) && opts$alpha > 0 && opts$alpha < 1, "alpha must be in (0, 1)")
  chk(opts$p.adjust.method %in% stats::p.adjust.methods, "unknown p.adjust.method")
  chk(is.numeric(opts$n.cores) && opts$n.cores >= 1, "n.cores must be >= 1")
  if (!is.null(opts$type.gene.frac)) chk(is.numeric(opts$type.gene.frac) && length(opts$type.gene.frac) == 1 && opts$type.gene.frac >= 0 && opts$type.gene.frac < 1,
                                         "type.gene.frac must be in [0, 1)")
  chk(is.logical(opts$verbose), "verbose must be logical")
  chk(is.logical(opts$plot.provenance), "plot.provenance must be logical")
  chk(is.numeric(opts$min.samp.per.level) && opts$min.samp.per.level >= 2, "min.samp.per.level must be >= 2")
  chk(opts$dist %in% c("cor", "l2", "l1"), "dist must be one of cor, l2, l1")
  chk(opts$permutation %in% c("auto", "block", "freedman-lane"), "unknown permutation scheme")
  chk(is.numeric(opts$numeric.step) && opts$numeric.step != 0, "numeric.step must be a non-zero number")
  chk(opts$robust %in% c("none", "huber", "winsor"), "robust must be one of none, huber, winsor")
  chk(opts$na.mode %in% c("drop", "impute_weak"), "na.mode must be drop or impute_weak")
  chk(is.numeric(opts$robust.k) && opts$robust.k > 0, "robust.k must be positive")
  invisible(opts)
}

# ---- metadata audit (B.2) -------------------------------------------------------------------------

idLikeName <- function(nm) grepl("(^|[._ ])(sample|donor|library|lib|patient|subject|individual|id|ids|barcode|run)([._ ]|$)|_id$|^id$|ids?$",
                                 tolower(nm))

#' Describe sample metadata columns
#'
#' Classifies every column of a sample metadata table by type and by its usefulness as a covariate
#' (`role`). Used by `Cacoa$new()` for the startup summary and by `screenCovariates()` /
#' `checkDesign()` to choose default covariate sets.
#'
#' @param meta data.frame, one row per sample (row names = sample ids): sample metadata
#' @param max.missing.frac numeric in (0, 1): columns with more missing values than this fraction get role `mostly-missing`
#' @param max.levels.frac numeric in (0, 1): factors with more than `max.levels.frac * n` levels get role `high-cardinality`
#' @return data.frame with columns `column`, `type` (factor / numeric / logical / character / date / other),
#'   `n.levels`, `min.level.size`, `n.missing`, `role` (`usable` / `id-like` / `constant` /
#'   `high-cardinality` / `mostly-missing`) and `notes`
#' @export
describeMetadata <- function(meta, max.missing.frac = 0.3, max.levels.frac = 1/3) {
  stopifnot(is.data.frame(meta))
  n <- nrow(meta)
  rows <- lapply(names(meta), function(v) {
    x <- meta[[v]]
    type <- if (is.factor(x)) "factor" else if (is.logical(x)) "logical" else if (is.numeric(x)) "numeric"
            else if (is.character(x)) "character" else if (inherits(x, c("Date", "POSIXt"))) "date" else "other"
    miss <- sum(is.na(x)); xx <- x[!is.na(x)]
    isDiscrete <- type %in% c("factor", "logical", "character")
    nlev <- if (isDiscrete) length(unique(as.character(xx))) else length(unique(xx))
    minlev <- if (isDiscrete && nlev) min(table(as.character(xx))) else NA_integer_
    notes <- character(0)
    role <- "usable"
    if (nlev <= 1) role <- "constant"
    else if (miss > max.missing.frac * n) role <- "mostly-missing"
    else if (isDiscrete && nlev == length(xx) && length(xx) > 2) role <- "id-like"
    else if (isDiscrete && idLikeName(v) && nlev > 2 * length(xx) / 3) role <- "id-like"   # name says ID and nearly one level per sample
    else if (isDiscrete && nlev > max(2, n * max.levels.frac)) role <- "high-cardinality"
    else if (type == "numeric" && idLikeName(v) && nlev == length(xx)) role <- "id-like"
    if (role == "usable") {
      if (isDiscrete && !is.na(minlev) && minlev < 3) notes <- c(notes, sprintf("smallest level has %d sample%s", minlev, if (minlev == 1) "" else "s"))
      if (type == "numeric" && nlev > 5) {
        sk <- skewness(xx)
        if (is.finite(sk) && abs(sk) > 2 && all(xx > 0)) notes <- c(notes, sprintf("skewed (|skew| = %.1f): consider log", abs(sk)))
      }
      if (type == "numeric" && nlev <= 5 && nlev >= 2) notes <- c(notes, sprintf("numeric with %d distinct values: treat as factor?", nlev))
    }
    if (miss > 0 && role != "mostly-missing") notes <- c(notes, sprintf("%d missing", miss))
    data.frame(column = v, type = type, n.levels = nlev, min.level.size = minlev, n.missing = miss, role = role,
               notes = paste(notes, collapse = "; "), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) out <- data.frame(column = character(0), type = character(0), n.levels = integer(0), min.level.size = integer(0),
                                      n.missing = integer(0), role = character(0), notes = character(0))
  rownames(out) <- NULL
  out
}

skewness <- function(x) { x <- x[is.finite(x)]; if (length(x) < 3) return(NA_real_); m <- mean(x); s <- stats::sd(x); if (s == 0) return(0); mean(((x - m) / s)^3) }

# compact one-screen summary used by Cacoa$new()
formatMetadataSummary <- function(desc, meta, max.show = 8) {
  n <- nrow(meta)
  usable <- desc[desc$role == "usable", , drop = FALSE]
  one <- function(i) {
    r <- usable[i, ]; x <- meta[[r$column]]
    if (r$type == "numeric") sprintf("%s [num, %s-%s]", r$column, format(min(x, na.rm = TRUE), digits = 3), format(max(x, na.rm = TRUE), digits = 3))
    else if (r$n.levels <= 3) { tb <- table(as.character(x)); sprintf("%s [%s]", r$column, paste(sprintf("%s %d", names(tb), as.integer(tb)), collapse = ", ")) }
    else sprintf("%s [%d levels]", r$column, r$n.levels)
  }
  lines <- sprintf("Sample metadata: %d samples, %d columns", n, ncol(meta))
  if (nrow(usable)) {
    shown <- vapply(seq_len(min(nrow(usable), max.show)), one, character(1))
    if (nrow(usable) > max.show) shown <- c(shown, "...")
    lines <- c(lines, sprintf("  usable (%d): %s", nrow(usable), paste(shown, collapse = ", ")))
  }
  excl <- desc[desc$role != "usable", , drop = FALSE]
  if (nrow(excl)) lines <- c(lines, sprintf("  excluded from screening (%d): %s", nrow(excl),
                                            paste(sprintf("%s (%s)", excl$column, excl$role), collapse = ", ")))
  miss <- desc[desc$n.missing > 0, , drop = FALSE]
  if (nrow(miss)) lines <- c(lines, sprintf("  missing values: %s", paste(sprintf("%s (%d)", miss$column, miss$n.missing), collapse = ", ")))
  paste(lines, collapse = "\n")
}

# ---- reference level (D24) ------------------------------------------------------------------------

controlLikeNames <- function() c("control", "controls", "ctrl", "ctl", "con", "healthy", "hc", "normal", "nl", "wt", "wildtype",
                                 "wild-type", "untreated", "vehicle", "veh", "mock", "baseline", "pre", "none", "no",
                                 "neg", "negative", "0", "false", "sham", "placebo", "ref", "reference")

#' Choose the reference level of a factor for a two-group test
#'
#' Rules (in order): 1) the factor's first level when the level order was set explicitly (not alphabetical);
#' 2) the unique level whose name looks like a control (`control`, `ctrl`, `healthy`, `wt`, `untreated`,
#' `vehicle`, `baseline`, `0`, `FALSE`, ...); 3) the most frequent level.
#'
#' @param x factor, character vector or logical vector: values of the test variable (one per sample)
#' @return list with `level`, `reason` (one of `explicit-order`, `control-like`, `most-frequent`) and `levels`
#' @export
chooseReferenceLevel <- function(x) {
  xx <- x[!is.na(x)]
  levs <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(xx)))
  if (is.logical(x)) return(list(level = "FALSE", reason = "control-like", levels = c("FALSE", "TRUE")))
  if (length(levs) < 2) stop("the test variable needs at least two observed levels")
  if (is.factor(x) && !identical(levs, sort(levs))) return(list(level = levs[1], reason = "explicit-order", levels = levs))
  hit <- levs[tolower(levs) %in% controlLikeNames()]
  if (length(hit) == 1) return(list(level = hit, reason = "control-like", levels = levs))
  tb <- table(factor(as.character(xx), levels = levs))
  list(level = names(tb)[which.max(tb)], reason = "most-frequent", levels = levs)
}

referenceReason <- function(reason) switch(reason,
  "explicit-order" = "first level of the factor as set",
  "control-like"   = "matched a control-like name",
  "most-frequent"  = "most frequent level",
  "user"           = "as requested", reason)

# ---- test grammar (D23, §4.4) ---------------------------------------------------------------------

# "condition: IPF vs control" -> list(var = "condition", alt = "IPF", ref = "control");
# "stage: all" -> list(var = "stage", term = TRUE) (whole-factor test); NULL when not of either form
parseTestString <- function(s) {
  m <- regmatches(s, regexec("^\\s*([^:]+?)\\s*:\\s*(.+?)\\s+vs\\.?\\s+(.+?)\\s*$", s))[[1]]
  if (length(m) == 4) return(list(var = m[2], alt = m[3], ref = m[4], term = FALSE))
  m <- regmatches(s, regexec("^\\s*([^:]+?)\\s*:\\s*(all|any|term)\\s*$", s, ignore.case = TRUE))[[1]]
  if (length(m) == 3) return(list(var = m[2], alt = NA, ref = NA, term = TRUE))
  NULL
}

mainEffectTerms <- function(formula, meta) {
  tl <- attr(stats::terms(stats::as.formula(formula), data = meta), "term.labels")
  tl <- tl[!grepl(":", tl, fixed = TRUE)]
  vars <- unique(unlist(lapply(tl, function(t) all.vars(str2lang(t)))))
  intersect(vars, names(meta))
}

#' Resolve what to test from the `test` / `contrast` grammar
#'
#' @param test character string or character vector, or list (structured contrast), or NULL: variable name(s), `"all"`, `"var: alt
#'   vs ref"`, `"var: all"` (whole-factor test of a multi-level factor), a `c(var, alt, ref)` triple, or a structured contrast
#'   list (see [buildDesignMatrices()]). A two-level factor or a numeric variable is tested by name; a factor with more than two
#'   levels needs the comparison (`"stage: II vs I"`) or `"stage: all"`.
#' @param contrast character vector (a `c(var, alt, ref)` triple) or list (structured contrast) or NULL: expert synonym of
#'   `test`; either may be given
#' @param meta data.frame, one row per sample (row names = sample ids): sample metadata
#' @param formula formula or character string or NULL: the location formula (needed for `"all"` and to check variables)
#' @param numeric.step numeric: step for numeric variables (per unit of the variable)
#' @return list of test specifications: each has `id`, `kind` (`contrast` / `term`), `variable`, `contrast`
#'   (a specification accepted by [buildDesignMatrices()], or `NULL` for terms), `levels` (`ref`, `alt`),
#'   `step`, `label`, `reference.reason`, `interpretation`
#' @export
resolveTests <- function(test = NULL, contrast = NULL, meta, formula = NULL, numeric.step = 1) {
  if (is.null(test) && is.null(contrast)) return(list())
  if (!is.null(test) && !is.null(contrast)) stop("give either `test` or `contrast`, not both")
  spec <- if (!is.null(test)) test else contrast
  out <- list()
  add <- function(t) { t$id <- length(out) + 1L; out[[length(out) + 1L]] <<- t }
  fromVariable <- function(v, ref = NULL, alt = NULL, term = FALSE) {
    if (!v %in% names(meta)) stop(sprintf("test variable '%s' is not a column of the sample metadata", v))
    x <- meta[[v]]
    if (is.numeric(x) && !is.matrix(x)) {
      if (term) stop(sprintf("'%s' is numeric: a whole-factor test needs a factor; test = \"%s\" tests its slope", v, v))
      xx <- x[!is.na(x)]; m <- mean(xx); step <- numeric.step
      if (!is.null(ref) || !is.null(alt)) { ref <- as.numeric(ref); alt <- as.numeric(alt); step <- alt - ref; m <- ref }
      return(list(kind = "contrast", variable = v, step = step, sd = stats::sd(xx),
                  contrast = list(type = "simple", term = v, num = m + step, den = m, at = list(), plain = TRUE),
                  levels = c(ref = format(m, digits = 4), alt = format(m + step, digits = 4)),
                  label = sprintf("%s: per %s unit%s", v, format(step, digits = 3), if (step == 1) "" else "s"),
                  reference.reason = NA_character_))
    }
    if (is.logical(x)) x <- factor(x, levels = c("FALSE", "TRUE"))
    levs <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x[!is.na(x)])))
    if (!is.null(ref) && !is.null(alt)) {
      bad <- setdiff(c(ref, alt), levs)
      if (length(bad)) stop(sprintf("level(s) %s not found in '%s' (levels: %s)", paste(sQuote(bad), collapse = ", "), v, paste(levs, collapse = ", ")))
      return(list(kind = "contrast", variable = v, contrast = c(v, alt, ref), levels = c(ref = ref, alt = alt),
                  label = sprintf("%s: %s vs %s", v, alt, ref), reference.reason = "user"))
    }
    if (length(levs) < 2) stop(sprintf("'%s' has fewer than two observed levels", v))
    r <- chooseReferenceLevel(x)
    if (length(levs) == 2 && !term) {
      alt <- setdiff(levs, r$level)
      if (r$reason == "most-frequent")   # in a subset the most frequent level can change, and with it the sign of every effect
        message(sprintf("'%s': reference level '%s' chosen as the most frequent level (contrast %s vs %s); set the factor's level order or give test = \"%s: %s vs %s\" to fix the direction",
                        v, r$level, alt, r$level, v, alt, r$level))
      return(list(kind = "contrast", variable = v, contrast = c(v, alt, r$level), levels = c(ref = r$level, alt = alt),
                  label = sprintf("%s: %s vs %s", v, alt, r$level), reference.reason = r$reason))
    }
    if (!term) {                                   # more than two levels and no comparison given: ask rather than guess
      alt <- setdiff(levs, r$level)[1]
      stop(sprintf(paste0("'%s' has %d levels (%s). Say which comparison to test, e.g. test = \"%s: %s vs %s\" ",
                          "(reference '%s': %s), or test = \"%s: all\" for a whole-factor test (location and dispersion)."),
                   v, length(levs), paste(levs, collapse = ", "), v, alt, r$level, r$level, referenceReason(r$reason), v), call. = FALSE)
    }
    list(kind = "term", variable = v, contrast = NULL, levels = c(ref = r$level, alt = NA), n.levels = length(levs),
         all.levels = levs, label = sprintf("%s (%d levels)", v, length(levs)), reference.reason = r$reason)
  }
  if (is.list(spec) && !is.data.frame(spec)) {                       # structured contrast (expert)
    if (!is.null(spec$type)) {
      sp <- normalizeContrastSpec(spec)
      v <- switch(sp$type, simple = parseTermVars(sp$term)[1], marginal = sp$term, coef = NA_character_)
      add(list(kind = "contrast", variable = v, contrast = spec, levels = c(ref = as.character(sp$den %||% NA), alt = as.character(sp$num %||% NA)),
               label = contrastLabel(sp), reference.reason = "user"))
    } else {
      for (s in spec) out <- c(out, resolveTests(s, NULL, meta, formula, numeric.step))
      for (i in seq_along(out)) out[[i]]$id <- i
    }
  } else if (is.numeric(spec) && !is.null(names(spec))) {              # coefficient weights
    add(list(kind = "contrast", variable = NA_character_, contrast = spec, levels = c(ref = NA, alt = NA),
             label = paste(sprintf("%+g*%s", spec, names(spec)), collapse = " "), reference.reason = "user"))
  } else if (is.character(spec)) {
    if (length(spec) == 1 && identical(spec, "all")) {               # every main effect; multi-level factors as whole-factor tests
      if (is.null(formula)) stop("test = \"all\" needs a formula")
      for (v in mainEffectTerms(formula, meta)) {
        x <- meta[[v]]; nl <- if (is.numeric(x)) 2L else length(unique(as.character(x[!is.na(x)])))
        add(fromVariable(v, term = nl > 2))
      }
    } else if (length(spec) == 3 && spec[1] %in% names(meta) && !all(spec %in% names(meta))) {
      add(fromVariable(spec[1], ref = spec[3], alt = spec[2]))         # c(var, alt, ref)
    } else {
      for (s in spec) {
        p <- parseTestString(s)
        if (is.null(p)) add(fromVariable(trimws(s)))
        else if (isTRUE(p$term)) add(fromVariable(p$var, term = TRUE))
        else add(fromVariable(p$var, ref = p$ref, alt = p$alt))
      }
    }
  } else stop("unsupported `test` specification")
  for (i in seq_along(out)) { out[[i]]$id <- i; out[[i]]$interpretation <- testInterpretation(out[[i]]) }
  out
}

contrastLabel <- function(sp) {
  switch(sp$type,
         simple = sprintf("%s: %s vs %s%s", sp$term, sp$num, sp$den,
                          if (length(sp$at)) sprintf(" at %s", paste(sprintf("%s = %s", names(sp$at), unlist(sp$at)), collapse = ", ")) else ""),
         marginal = sprintf("%s: %s vs %s (averaged over %s)", sp$term, sp$num, sp$den, paste(sp$over, collapse = ", ")),
         coef = paste(sprintf("%+g*%s", sp$coefs, names(sp$coefs)), collapse = " "))
}

# plain-language meaning of the three effects for a test
testInterpretation <- function(t) {
  if (t$kind == "term") {
    return(c(location = sprintf("location: the levels of %s differ in where their samples sit (a common direction per level), beyond within-level variability", t$variable),
             dispersion = sprintf("dispersion: the levels of %s differ in how spread out their samples are", t$variable),
             any = sprintf("any difference: samples from different levels of %s are farther apart than samples from the same level", t$variable)))
  }
  if (!is.null(t$step)) {
    return(c(shift = sprintf("shift > 0: samples move in a common direction as %s increases (per %s unit%s)", t$variable, format(t$step, digits = 3), if (t$step == 1) "" else "s"),
             var = sprintf("var > 0: samples become more heterogeneous as %s increases", t$variable),
             total = sprintf("total > 0: samples farther apart in %s are farther apart in expression", t$variable)))
  }
  a <- t$levels[["alt"]]; r <- t$levels[["ref"]]
  if (is.na(a) || is.na(r)) return(c(shift = "shift > 0: the compared settings differ in a common direction, beyond within-group variability",
                                     var = "var > 0: samples at the target setting are more heterogeneous than at the reference setting",
                                     total = "total > 0: samples at the two settings are farther apart than samples at the reference setting are from each other"))
  c(shift = sprintf("shift > 0: %s samples differ from %s samples in a common direction, beyond within-group variability", a, r),
    var = sprintf("var > 0: %s samples are more heterogeneous than %s samples", a, r),
    total = sprintf("total > 0: %s samples are farther from %s samples than %s samples are from each other", a, r, r))
}

# ---- the model object (D22) -----------------------------------------------------------------------

#' Build the stored model object
#'
#' Resolves the tests, builds the design for every test with [buildDesignMatrices()], determines the
#' permutation plan per test and collects design issues. The returned object also carries the primary
#' (first) test's design fields at the top level (`F`, `X`, `Z`, `contrast.F`, `contrast_spec`, ...), so
#' code that expects a `buildDesignMatrices()` result keeps working.
#'
#' @param meta data.frame, one row per sample (row names = sample ids): sample metadata
#' @param formula formula or character string or NULL: location formula, may contain grouping terms `(1 | g)` (NULL:
#'   `~ <test variables> + <block.vars>`)
#' @param test character string or character vector or list, or NULL: what to test (see [resolveTests()])
#' @param contrast character vector (triple) or list (structured contrast) or NULL: expert synonym of `test` (see
#'   [resolveTests()])
#' @param dispersion.formula formula or character string or NULL: dispersion formula (NULL: main effects of the test
#'   variables)
#' @param block.vars character vector or NULL: metadata columns defining permutation strata
#' @param numeric.ref character string `"auto"` or named list (names = numeric covariates): anchors for numeric covariates
#' @param numeric.step numeric: step for numeric tests
#' @param permutation character string: permutation scheme (`"auto"`, `"block"`, `"freedman-lane"`)
#' @param n.permutations integer: number of permutations the plan is made for
#' @param verbosity character string, `"none"`, `"warn"`, `"info"` or `"debug"`: passed to [buildDesignMatrices()]
#' @return object of class `cacoaModel`
#' @export
buildCacoaModel <- function(meta, formula = NULL, test = NULL, contrast = NULL, dispersion.formula = NULL, block.vars = NULL,
                            numeric.ref = "auto", numeric.step = 1, permutation = "auto", n.permutations = 999,
                            verbosity = "none") {
  stopifnot(is.data.frame(meta))
  # grouping terms `(1 | g)`: taken out of the formula; they define how the samples are relabeled (and, where an analysis supports it,
  # a random intercept in the fit)
  formula.full <- NULL; random.vars <- NULL
  if (!is.null(formula)) { sp <- splitGroupingTerms(formula); if (length(sp$groups)) { formula.full <- sp$full; formula <- sp$formula; random.vars <- sp$groups } }
  miss.g <- setdiff(random.vars, names(meta)); if (length(miss.g)) stop("grouping variable(s) not found in sample metadata: ", paste(miss.g, collapse = ", "))
  tests <- resolveTests(test, contrast, meta, formula, numeric.step)
  test.vars <- unique(stats::na.omit(vapply(tests, function(t) t$variable %||% NA_character_, character(1))))
  if (is.null(formula)) {
    if (!length(test.vars)) stop("cannot build a default formula: give `formula` (and `test`)")
    formula <- stats::as.formula(paste("~", paste(unique(c(test.vars, block.vars)), collapse = " + ")))
    formula.default <- TRUE
  } else {
    formula <- stats::as.formula(checkFormula(formula)); formula.default <- FALSE
  }
  if (!length(tests)) stop("no test given: use `test` (a variable name) or `contrast`")
  random.info <- NULL
  if (length(random.vars)) {
    random.info <- groupingStructure(meta, random.vars, test.vars)
    # labels are relabeled within the levels of a grouping variable where the tested variable varies within them; levels that hold one
    # value of it (several samples per donor) are exchanged as wholes among the levels with the same make-up (permutationPlan(),
    # wholeUnitCells()); when nothing can be exchanged the analyses stop (see groupingBetweenMessage())
    block.vars <- unique(c(block.vars, random.info$group))
  }
  fvars <- all.vars(formula)
  miss <- setdiff(fvars, names(meta))
  if (length(miss)) stop("variable(s) not found in sample metadata: ", paste(miss, collapse = ", "))
  dup <- intersect(random.vars, fvars)
  if (length(dup)) stop(sprintf("'%s' is in the model both as a covariate and as a grouping term '(1 | %s)': use one of the two (a covariate is fitted, a grouping term only restricts the relabeling to within its levels)", dup[1], dup[1]), call. = FALSE)
  desc <- describeMetadata(meta)
  idlike <- intersect(fvars, desc$column[desc$role == "id-like"])
  if (length(idlike)) stop(sprintf("column '%s' has a unique value per sample and cannot be a covariate", idlike[1]))
  # listwise deletion (D29)
  used.vars <- unique(c(fvars, if (!is.null(dispersion.formula)) all.vars(stats::as.formula(dispersion.formula)), block.vars))
  used.vars <- intersect(used.vars, names(meta))
  complete <- stats::complete.cases(meta[, used.vars, drop = FALSE])
  dropped <- rownames(meta)[!complete]
  meta.used <- droplevels(meta[complete, , drop = FALSE])   # levels without samples (e.g. after excludeSamples()) would give empty design columns
  if (is.null(dispersion.formula)) {
    dvars <- intersect(test.vars, names(meta))
    dispersion.formula <- if (length(dvars)) stats::as.formula(paste("~", paste(dvars, collapse = " + "))) else ~ 1
  } else dispersion.formula <- stats::as.formula(checkFormula(dispersion.formula))

  # per-test designs
  for (i in seq_along(tests)) {
    t <- tests[[i]]
    if (t$kind == "contrast") {
      d <- buildDesignMatrices(meta.used, contrast = t$contrast, formula = formula, numericRef = numeric.ref,
                               blockVars = block.vars, verbosity = verbosity)
    } else {   # term: design with an all-zero contrast on the term's columns marks the tested columns
      d <- buildTermDesign(meta.used, formula, t$variable, numeric.ref, block.vars, ref = t$levels[["ref"]])
    }
    t$design <- d
    plan <- tryCatch(permutationPlan(d, meta.used, scheme = permutation, block.vars = block.vars, n.permutations = n.permutations, max.enumerate = 0),
                     error = function(e) NULL)
    t$permutation <- if (!is.null(plan)) {
      # samples that can change their value under relabeling: those in a cell (stratum x permuted set) with more than one distinct label
      cells <- split(which(plan$in.set), droplevels(plan$strata[plan$in.set]))
      n.ex <- sum(vapply(cells, function(ix) if (length(unique(plan$labels[ix])) > 1) length(ix) else 0L, integer(1)))
      nd <- plan$n.distinct
      list(scheme = plan$scheme, n.distinct = nd, p.floor = if (is.finite(nd) && nd <= n.permutations) (1 + isTRUE(plan$label.swap)) / nd else 1 / (n.permutations + 1), label.swap = isTRUE(plan$label.swap),
           n.strata = nlevels(plan$strata), n.exchange = n.ex, n.samples = length(plan$in.set), n.whole = length(unique(plan$unit[plan$unit > 0])), notes = plan$notes)
    } else NULL
    tests[[i]] <- t
  }
  issues <- designIssues(tests, meta.used, formula, dropped)
  issues <- rbind(issues, groupingIssues(random.info, tests))
  m <- list(formula = formula, formula.default = formula.default, dispersion.formula = dispersion.formula, tests = tests,
            block.vars = block.vars, numeric.ref = numeric.ref, numeric.step = numeric.step, permutation = permutation,
            samples = list(used = rownames(meta.used), dropped = dropped), issues = issues, meta = meta.used,
            formula.full = formula.full, random.vars = random.vars, random.info = random.info)
  # primary design at top level (backward compatibility with buildDesignMatrices() consumers)
  prim <- tests[[1]]$design
  for (nm in names(prim)) m[[nm]] <- prim[[nm]]
  m$primary <- 1L
  class(m) <- c("cacoaModel", "list")
  m
}

# Design for a term test: the tested factor coded as level means (reference first), the K - 1 level-difference
# contrasts `term.contrast` (main effect at the reference setting of the other covariates), and the split
# X = F C (C'C)^-1 (coefficients = the level differences), Z = F N (everything the term does not test).
buildTermDesign <- function(meta, formula, variable, numeric.ref = "auto", block.vars = NULL, ref = NULL) {
  formula <- stats::as.formula(checkFormula(formula))
  formula_used <- pruneFormulaByData(formula, meta)
  x <- meta[[variable]]
  levs <- if (is.logical(x)) c("FALSE", "TRUE") else if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x[!is.na(x)])))
  if (is.null(ref) || !ref %in% levs) ref <- levs[1]
  levs <- c(ref, setdiff(levs, ref))
  coding <- designCoding(formula_used, meta, tested = variable, ref = ref)
  F <- buildFullDesign(coding$formula, meta, baselines = coding$baselines)
  if (!any(attr(stats::terms(coding$formula, data = meta), "term.labels") == variable) &&
      !any(vapply(attr(stats::terms(coding$formula, data = meta), "term.labels"), function(t) variable %in% all.vars(str2lang(t)), logical(1))))
    stop(sprintf("'%s' is not a term of the formula", variable))
  numRef <- if (is.list(numeric.ref)) numeric.ref else list()
  C <- termContrastMatrix(F, meta, variable, levs, numRef)
  X <- F %*% C %*% solve(crossprod(C)); colnames(X) <- colnames(C); rownames(X) <- rownames(F)
  N <- nullBasis(C); Z <- if (ncol(N)) F %*% N else NULL
  if (!is.null(Z)) { colnames(Z) <- paste0("nuisance", seq_len(ncol(Z))); rownames(Z) <- rownames(F) }
  cF <- stats::setNames(as.numeric(rowSums(abs(C)) > 1e-12), colnames(F))      # marks the columns the term's contrasts involve
  list(F = F, X = X, Z = Z, contrast.F = cF, contrast.X = NULL, meta = meta,
       formula_used = formula_used, formula_coded = coding$formula,
       contrast_spec = list(type = "term", term = variable), term.contrast = C, term.variable = variable, term.levels = levs,
       numeric_ref_used = numRef, contrast_endpoints_F = NULL, contrast_endpoints_at = NULL,
       contrast_label = sprintf("%s (term)", variable), contrast_endpoint_labels = NULL,
       tested.variable = variable, reference = ref, notes = character(0))
}

# Issues of a model: structural (aliasing of the test term), warnings (small levels, df budget, permutation
# floor, missing samples) and notes. Returned as a data.frame(severity, message, suggestion).
designIssues <- function(tests, meta, formula, dropped = character(0)) {
  iss <- list()
  add <- function(sev, msg, sug = "") iss[[length(iss) + 1L]] <<- data.frame(severity = sev, message = msg, suggestion = sug, stringsAsFactors = FALSE)
  n <- nrow(meta)
  if (length(dropped)) add("warning", sprintf("%d sample(s) dropped for missing covariate values: %s", length(dropped), paste(dropped, collapse = ", ")),
                           "complete the metadata or remove the covariate")
  F <- tests[[1]]$design$F
  q <- qr(F)$rank
  if (q < ncol(F)) add("warning", sprintf("design is rank-deficient (rank %d < %d columns)", q, ncol(F)), "remove redundant covariates")
  else {
    sv <- svd(F, nu = 0, nv = 0)$d; kappa <- if (length(sv) && min(sv) > 0) max(sv) / min(sv) else Inf
    if (kappa > 1e4) add("note", sprintf("design is ill-conditioned (condition number %.2g)", kappa), "check for nearly collinear covariates (cao$checkDesign())")
  }
  for (v in intersect(all.vars(formula), names(meta))) {   # a number with few values is fitted as a trend: say so (codes of batches are a common case)
    x <- meta[[v]]
    if (variableKind(x) == "continuous" && length(unique(stats::na.omit(x))) %in% 3:5)   # two values: a trend and a factor are the same fit
      add("note", sprintf("'%s' is numeric with %d values: it is fitted as a linear trend", v, length(unique(stats::na.omit(x)))),
          sprintf("if its values are labels (e.g. batches), make it a factor (factor(%s))", v))
  }
  if (n - q < 10) add(if (n - q < 1) "error" else "warning", sprintf("only %d residual degrees of freedom (n = %d, %d parameters)", n - q, n, q),
                      "fewer covariates, or restrict to the test variable")
  for (t in tests) {
    d <- t$design
    if (!is.null(d$Z) && ncol(d$Z) && !is.null(d$X)) {
      Xr <- qr.resid(qr(d$Z), as.matrix(d$X))
      # the share of the tested variable's variation that the other columns leave: measured around its mean when the model has an intercept
      # (the uncentered size made a variable far from zero, such as an age, look collinear with the intercept alone)
      X0 <- as.matrix(d$X); one <- rep(1, nrow(X0)); if (sum(qr.resid(qr(d$Z), one)^2) < 1e-10 * length(one)) X0 <- sweep(X0, 2, colMeans(X0))
      rel <- sqrt(colSums(Xr^2)) / (sqrt(colSums(X0^2)) + 1e-15)
      if (any(rel < 1e-8)) {
        culprit <- aliasingCulprit(t, meta, formula)
        add("error", sprintf("'%s' is fully determined by %s: its effect cannot be separated from the adjustment", t$variable %||% t$label, culprit),
            "remove the aliased covariate or test it instead")
      } else if (any(rel < 0.3)) add("warning", sprintf("'%s' is strongly collinear with the other covariates (only %.0f%% of its variance is independent of them)",
                                                        t$variable %||% t$label, 100 * min(rel)^2), "check cao$checkDesign() for the association")
      else if (any(rel < 0.5)) add("note", sprintf("'%s' is partly determined by the other covariates: %.0f%% of its variance is independent of them, and its effect is estimated from that part",
                                                  t$variable %||% t$label, 100 * min(rel)^2), "check cao$checkDesign() for the association")
    }
    if (!is.null(t$variable) && !is.na(t$variable) && t$variable %in% names(meta) && !is.numeric(meta[[t$variable]]))   # continuous covariates outside the range of a level
      for (v in setdiff(all.vars(formula), t$variable)) if (v %in% names(meta) && is.numeric(meta[[v]]) && !isDiscreteVar(meta[[v]])) {
        ro <- rangeOverlapIssue(meta[[v]], meta[[t$variable]], v, t$variable); if (!is.null(ro)) add(ro$severity, sprintf("test '%s': %s", t$label, ro$message), ro$suggestion) }
    if (t$kind == "contrast" && !is.null(t$variable) && !is.na(t$variable) && !is.numeric(meta[[t$variable]])) {
      tb <- table(as.character(meta[[t$variable]]))[c(t$levels[["ref"]], t$levels[["alt"]])]
      tb <- tb[!is.na(tb)]
      if (length(tb) && min(tb) < 3) add("warning", sprintf("'%s' has only %d sample(s) at level %s", t$variable, min(tb), names(tb)[which.min(tb)]),
                                         "cell types with fewer than min.samp.per.level samples per level are skipped")
    }
    for (nt in d$notes %||% character(0)) add("note", sprintf("test '%s': %s", t$label, nt))
    if (!is.null(t$permutation)) {
      if (is.finite(t$permutation$n.distinct) && t$permutation$n.distinct < 200)
        add("warning", sprintf("test '%s': only %d distinct permutations; the smallest attainable p-value is %.3g%s", t$label,
                               round(t$permutation$n.distinct), t$permutation$p.floor, if (isTRUE(t$permutation$label.swap)) " (each relabeling and the one that exchanges the two labels give the same statistic)" else ""), "fewer strata (block.vars), or more samples")
      for (nt in t$permutation$notes) if (!grepl("distinct permutations", nt)) add("note", sprintf("test '%s': %s", t$label, nt))
    }
  }
  out <- if (length(iss)) do.call(rbind, iss) else data.frame(severity = character(0), message = character(0), suggestion = character(0), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

aliasingCulprit <- function(t, meta, formula) {
  v <- t$variable; if (is.null(v) || is.na(v)) return("the other covariates")
  others <- setdiff(all.vars(formula), v)
  hits <- Filter(function(o) { tb <- table(meta[[v]], meta[[o]]); all(rowSums(tb > 0) <= 1) || all(colSums(tb > 0) <= 1) }, others)
  if (length(hits)) sprintf("'%s' (each %s contains one %s)", hits[1], hits[1], v) else "the other covariates"
}

#' @exportS3Method base::print
print.cacoaModel <- function(x, ...) {
  cat(format(x, ...), sep = "\n"); invisible(x)
}

#' @exportS3Method base::format
format.cacoaModel <- function(x, ...) {
  fm <- function(f) paste(deparse(f), collapse = "")
  lines <- sprintf("Model: %s%s      dispersion: %s", fm(x$formula.full %||% x$formula), if (isTRUE(x$formula.default)) " (default)" else "", fm(x$dispersion.formula))
  if (length(x$random.vars)) lines <- c(lines, sprintf("       grouping term%s %s: not fitted; the tested variable is exchanged within %s levels%s", if (length(x$random.vars) > 1) "s" else "",
                                                       paste(sprintf("(1 | %s)", x$random.vars), collapse = ", "), if (length(x$random.vars) > 1) "their" else "its",
                                                       if (any((vapply(x$tests, function(t) t$permutation$n.whole %||% 0L, numeric(1))) > 0)) "; levels that hold one value of it are exchanged as wholes" else ""))
  for (t in x$tests) {
    adj <- setdiff(all.vars(x$formula), t$variable)
    pl <- t$permutation
    perm.txt <- if (is.null(pl)) "" else sprintf("permutations: %s%s%s%s", pl$scheme,
                                                   if (pl$scheme == "block" && pl$n.strata > 1) sprintf(" within %d strata", pl$n.strata) else "",
                                                   if (is.finite(pl$n.distinct)) sprintf(" (%s distinct)", if (pl$n.distinct < 1e7) format(round(pl$n.distinct), big.mark = ",") else "> 10 million") else "",
                                                   if (!is.null(pl$n.exchange)) sprintf("; %d of %d samples can change their value; smallest p-value %.2g", pl$n.exchange, pl$n.samples, pl$p.floor) else "")
    guessed <- !is.null(t$reference.reason) && !is.na(t$reference.reason) && t$kind == "contrast" && is.null(t$step) && t$reference.reason != "user"
    ref.txt <- if (!is.null(t$reference.reason) && !is.na(t$reference.reason) && t$kind == "contrast" && is.null(t$step))
      sprintf("  (reference '%s': %s%s)", t$levels[["ref"]], referenceReason(t$reference.reason),
              if (guessed) sprintf("; to change: test = \"%s: %s vs %s\"", t$variable, t$levels[["ref"]], t$levels[["alt"]]) else "") else ""
    lines <- c(lines, sprintf("Test%s: %s%s", if (length(x$tests) > 1) sprintf(" %d", t$id) else "", t$label, ref.txt))
    lines <- c(lines, sprintf("       %s%s", if (length(adj)) sprintf("adjusted for %s; ", paste(adj, collapse = ", ")) else "unadjusted; ", perm.txt))
    lines <- c(lines, paste0("       ", t$interpretation[1]))
    for (nt in t$design$notes %||% character(0)) lines <- c(lines, paste0("       note: ", nt))
  }
  dr <- x$samples$dropped
  iss <- x$issues
  cnt <- table(factor(iss$severity, levels = c("error", "warning", "note")))
  iss.txt <- if (!nrow(iss)) "none" else paste(sprintf("%d %s%s", cnt, names(cnt), ifelse(cnt == 1, "", "s"))[cnt > 0], collapse = ", ")
  lines <- c(lines, sprintf("Samples: %d used%s.   Issues: %s", length(x$samples$used),
                            if (length(dr)) sprintf(", %d dropped (%s)", length(dr), paste(dr, collapse = ", ")) else "", iss.txt))
  design.notes <- unlist(lapply(x$tests, function(t) t$design$notes))        # already printed under their test
  for (i in seq_len(nrow(iss))) {
    if (length(design.notes) && any(endsWith(iss$message[i], design.notes))) next
    lines <- c(lines, sprintf("  %s: %s%s", iss$severity[i], iss$message[i], if (nzchar(iss$suggestion[i])) paste0(" -> ", iss$suggestion[i]) else ""))
  }
  lines
}

#' @exportS3Method base::summary
summary.cacoaModel <- function(object, ...) {
  print(object)
  if (nrow(object$issues)) { cat("\nIssues:\n"); for (i in seq_len(nrow(object$issues))) cat(sprintf("  [%s] %s%s\n", object$issues$severity[i], object$issues$message[i],
                                                                                              if (nzchar(object$issues$suggestion[i])) paste0(" -> ", object$issues$suggestion[i]) else "")) }
  invisible(object)
}

# index of a test within a model: by position, by label ("Group: Group2 vs Group1", "Group (4 levels)") or by variable name
matchModelTest <- function(model, test = NULL) {
  if (is.null(test)) return(1L)
  labels <- vapply(model$tests, `[[`, character(1), "label")
  if (is.numeric(test)) { if (any(test < 1 | test > length(labels))) stop("test index out of range (", length(labels), " tests)"); return(as.integer(test)) }
  vars <- vapply(model$tests, function(t) as.character(t$variable %||% NA_character_)[1], character(1))
  idx <- unique(c(which(labels %in% test), which(vars %in% test)))
  if (!length(idx)) stop("test not found; available: ", paste(labels, collapse = ", "))
  idx
}

# one-line provenance string for plots (D34)
modelProvenance <- function(model, test = NULL, extra = NULL) {
  if (is.null(model)) return(NULL)
  t <- model$tests[[matchModelTest(model, test)[1]]]
  adj <- setdiff(all.vars(model$formula), t$variable)
  parts <- c(t$label, if (length(adj)) sprintf("adjusted for %s", paste(adj, collapse = ", ")) else "unadjusted",
             if (!is.null(t$permutation)) sprintf("%s permutations%s", t$permutation$scheme,
                                                  if (is.finite(t$permutation$n.distinct) && t$permutation$n.distinct < 1e4) sprintf(" (floor %.3g)", t$permutation$p.floor) else ""),
             extra)
  paste(parts, collapse = "; ")
}

#' Regression weights of a contrast
#'
#' The sample weights `w = X (X'X)^- c` such that `w' y` is the least-squares estimate of the contrast `c'beta`
#' for any response `y`. For a balanced two-group comparison without covariates they are +1/n_alt and
#' -1/n_ref; with covariates they are the adjusted weights (which sum to zero within every stratum of a
#' discrete covariate).
#' @param design list: output of [buildDesignMatrices()] (or a `cacoaModel`)
#' @return named numeric vector over samples
#' @export
regressionWeights <- function(design) {
  X <- as.matrix(design$F); cvec <- design$contrast.F[colnames(X)]
  w <- drop(X %*% MASS::ginv(crossprod(X)) %*% cvec)
  names(w) <- rownames(X)
  w
}

# ---- grouping terms of a formula ---------------------------------------------------------------------

# Split `(1 | g)` terms off a formula: list(formula = the formula without them, groups = the grouping variables, full = the formula
# as given). Only random intercepts are understood; other bar terms are an error.
splitGroupingTerms <- function(formula) {
  f <- if (inherits(formula, "formula")) formula else stats::as.formula(formula)
  str <- paste(deparse(f), collapse = "")
  if (!grepl("|", str, fixed = TRUE)) return(list(formula = formula, groups = character(0), full = f))
  tt <- stats::terms(f); labs <- attr(tt, "term.labels"); bar <- grepl("|", labs, fixed = TRUE)
  groups <- vapply(labs[bar], function(l) {
    e <- str2lang(l)
    if (!is.call(e) || !identical(e[[1]], as.name("|")) || !identical(e[[2]], 1) || !is.name(e[[3]]))
      stop(sprintf("grouping term '(%s)' is not understood: only a random intercept per level of one variable, '(1 | variable)', is supported", l), call. = FALSE)
    as.character(e[[3]]) }, character(1))
  rest <- labs[!bar]
  rhs <- paste(c(if (attr(tt, "intercept") == 0) "0", if (length(rest)) rest else if (attr(tt, "intercept") == 1) "1"), collapse = " + ")
  list(formula = stats::as.formula(paste("~", rhs), env = environment(f)), groups = unname(unique(groups)), full = f)
}

# How each tested variable is distributed over the levels of each grouping variable: "within" (it varies within every level that has
# more than one sample), "partly" (within some levels; other levels hold one value only) or "between" (one value per level).
groupingStructure <- function(meta, groups, tested) {
  out <- expand.grid(group = groups, tested = if (length(tested)) tested else NA_character_, stringsAsFactors = FALSE)
  out$structure <- NA_character_; out$n.levels <- NA_integer_; out$n.levels.varying <- NA_integer_; out$n.single <- NA_integer_
  for (i in seq_len(nrow(out))) {
    g <- as.character(meta[[out$group[i]]]); ok <- !is.na(g); out$n.levels[i] <- length(unique(g[ok])); out$n.single[i] <- sum(table(g[ok]) == 1)
    if (is.na(out$tested[i]) || !out$tested[i] %in% names(meta)) { out$structure[i] <- "within"; next }
    x <- meta[[out$tested[i]]]; nv <- tapply(seq_along(g)[ok], g[ok], function(ix) length(unique(stats::na.omit(x[ix])))); multi <- table(g[ok])[names(nv)] > 1
    out$n.levels.varying[i] <- sum(nv > 1)
    out$structure[i] <- if (!any(nv > 1)) "between" else if (all(nv[multi] > 1)) "within" else "partly"
  }
  out
}

# issues of the grouping terms: a tested variable with one value in every level of the grouping variable cannot be tested by any analysis
# (warning, repeated by setModel()); levels that hold one value keep it in every relabeling (note)
groupingIssues <- function(random.info, tests) {
  empty <- data.frame(severity = character(0), message = character(0), suggestion = character(0), stringsAsFactors = FALSE)
  if (is.null(random.info) || !nrow(random.info)) return(empty)
  pl <- tests[[1]]$permutation; out <- list()
  for (i in seq_len(nrow(random.info))) { ri <- random.info[i, ]; if (is.na(ri$tested)) next
    nw <- pl$n.whole %||% 0L; can <- is.null(pl$n.distinct) || !is.finite(pl$n.distinct) || pl$n.distinct > 1
    if (ri$structure == "between" && !can) out[[length(out) + 1L]] <- data.frame(severity = "warning", stringsAsFactors = FALSE,
      message = sprintf("the tested variable '%s' takes one value within every level of '%s', and no two levels with the same make-up (number of samples, values of the discrete covariates) hold different values: nothing can be exchanged, and no analysis can test this model", ri$tested, ri$group),
      suggestion = sprintf("combine the samples of each level of '%s' into one sample; the composition can also be tested with estimateCellLoadings(random.baseline = TRUE)", ri$group))
    else if (ri$structure == "between") out[[length(out) + 1L]] <- data.frame(severity = "note", stringsAsFactors = FALSE,
      message = sprintf("the tested variable '%s' takes one value within every level of '%s': the levels are the independent units, and whole levels are exchanged among levels with the same make-up (%d of %d levels%s)", ri$tested, ri$group, nw, ri$n.levels,
                        if (nw < ri$n.levels) "; the others keep their value" else ""), suggestion = "")
    else if (ri$structure == "partly") out[[length(out) + 1L]] <- data.frame(severity = "note", stringsAsFactors = FALSE,
      message = sprintf("'%s': %d of %d levels hold one value of '%s'; %s%s", ri$group, ri$n.levels - ri$n.levels.varying, ri$n.levels, ri$tested,
                        if (nw > 0) sprintf("%d of them are exchanged as wholes among levels with the same make-up, the others keep their value", nw) else "their samples keep it in every relabeling",
                        if (!is.null(pl$n.exchange)) sprintf(" (%d of %d samples can change their value)", pl$n.exchange, pl$n.samples) else ""), suggestion = "") }
  if (length(out)) do.call(rbind, out) else empty
}

# Formula for analyses that cannot use a grouping term (differential expression with model-based p-values): the grouping variables become
# fixed terms with one parameter per level; covariates that are constant within the levels of a grouping variable are absorbed by it
# and dropped. NULL when the model has no grouping term.
# limma-voom with a grouping term (1 | g) as a random intercept: a warning when g is associated with the tested variable while the
# tested variable varies within the levels of g (a crossed design, e.g. a processing cohort), the regime in which the random
# intercept called false genes in null data (benchmarks/revision/limma_voom: 4 cohorts, association of the arm with the cohort
# 0.5 / 0.8 (Cramer's V): 9 % / 31 % of null analyses with false calls; the cohort as a fixed covariate was calibrated). Few levels
# alone did not over-call (4 cohorts without association: 5.7 %) and are only reported with the association; balanced pairs
# (association 0) and a tested variable constant within the levels (several samples per donor) give no warning. Returns the
# message or NULL.
randomInterceptWarning <- function(model, max.levels = 10, assoc.flag = 0.3) {
  ri <- model$random.info; if (is.null(ri) || nrow(ri) != 1 || is.na(ri$tested) || ri$structure == "between") return(NULL)
  meta <- model$meta; g <- ri$group; v <- ri$tested
  a <- covariateAssociation(meta[[v]], meta[[g]]); few <- is.finite(ri$n.levels) && ri$n.levels < max.levels; assoc <- is.finite(a) && a >= assoc.flag
  if (!assoc) return(NULL)
  why <- c(sprintf("is associated with the tested variable '%s' (%.2f)", v, a), if (few) sprintf("has only %d levels", ri$n.levels))
  sprintf(paste0("limma-voom: '(1 | %s)' %s. In this setting the random intercept can call false genes: one within-level correlation is shared by ",
                 "all genes (limma::duplicateCorrelation), so genes strongly affected by '%s' keep part of its effect, and with few or associated ",
                 "levels the estimate of '%s' draws on differences between them (null data with 4 cohorts associated with the tested variable: ",
                 "9-31 %% of analyses with false calls). Consider '%s' as a fixed covariate, e.g. formula %s, or test = 'DESeq2'."),
          g, paste(why, collapse = " and "), g, v, g, paste(deparse(groupingAsFixedFormula(model)$formula), collapse = ""))
}

groupingAsFixedFormula <- function(model) {
  g <- model$random.vars; if (!length(g)) return(NULL)
  meta <- model$meta; tested <- unique(stats::na.omit(vapply(model$tests, function(t) t$variable %||% NA_character_, character(1))))
  labs <- attr(stats::terms(model$formula), "term.labels")
  constWithin <- function(v, gg) all(tapply(seq_len(nrow(meta)), as.character(meta[[gg]]), function(ix) length(unique(stats::na.omit(meta[[v]][ix]))) <= 1))
  covs <- setdiff(all.vars(model$formula), tested)
  absorbed <- covs[vapply(covs, function(v) any(vapply(g, function(gg) constWithin(v, gg), logical(1))), logical(1))]
  keep <- labs[!vapply(labs, function(l) any(all.vars(str2lang(l)) %in% absorbed), logical(1))]
  list(formula = stats::as.formula(paste("~", paste(c(keep, g), collapse = " + ")), env = environment(model$formula)), groups = g, dropped = absorbed)
}

# message for analyses that cannot test a variable that is constant within the levels of a grouping term: NULL when the model has no
# such term or when whole levels can be exchanged (permutationPlan(), wholeUnitCells()); `model.based = TRUE` for tests that take their
# p-values from the model (differential expression), which cannot use the grouping at all in this design
groupingBetweenMessage <- function(model, what = "this analysis", model.based = FALSE) {
  ri <- model$random.info; if (is.null(ri)) return(NULL)
  btw <- ri[ri$structure == "between", , drop = FALSE]; if (!nrow(btw)) return(NULL)
  if (model.based) return(sprintf("the tested variable '%s' takes one value within every level of '%s' (several samples per %s): the samples of a level are not independent observations, and %s, which takes its p-values from the model, cannot account for that (with '%s' as a fixed term the tested variable cannot be estimated). Combine the samples of each level into one sample.",
                                  btw$tested[1], btw$group[1], btw$group[1], what, btw$group[1]))
  nd <- model$tests[[model$primary %||% 1L]]$permutation$n.distinct
  if (!is.null(nd) && (!is.finite(nd) || nd > 1)) return(NULL)
  sprintf("the tested variable '%s' takes one value within every level of '%s' (several samples per %s): the samples of a level are not independent observations, so whole levels of '%s' have to be exchanged, and no two levels with the same make-up (number of samples, values of the discrete covariates) hold different values. %s has no valid test for this design. Combine the samples of each level into one sample; the composition can also be tested with a random baseline per level, estimateCellLoadings(random.baseline = TRUE).",
          btw$tested[1], btw$group[1], btw$group[1], btw$group[1], sub("^(.)", "\\U\\1", what, perl = TRUE))
}

# The full sample metadata kept by excludeSamples(), updated with the columns of the current (reduced) metadata: a column added or
# changed while samples were excluded takes the current values for the samples in it (NA for the others when the column is new);
# a column removed from the current metadata is removed.
mergeSampleMeta <- function(full, cur) {
  idx <- match(rownames(cur), rownames(full)); ok <- !is.na(idx)
  for (col in names(cur)) {
    y <- cur[[col]][ok]
    if (!col %in% names(full)) { x <- y[match(rownames(full), rownames(cur)[ok])]; full[[col]] <- x; next }
    x <- full[[col]]
    if (is.factor(x) || is.factor(y)) {
      lv <- unique(c(levels(factor(x)), levels(factor(y)))); x <- factor(as.character(x), levels = lv); x[idx[ok]] <- as.character(y)
    } else { if (!(is.numeric(x) && is.numeric(y)) && !identical(class(x), class(y))) x <- methods::as(x, class(y)[1]); x[idx[ok]] <- y }
    full[[col]] <- x
  }
  full[, names(cur), drop = FALSE]
}
