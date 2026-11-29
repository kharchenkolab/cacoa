#' @import Matrix
#' @import ggplot2
#' @useDynLib cacoa, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom rlang .data %||%
#' @importFrom stats ave lm.fit terms complete.cases p.adjust.methods
NULL

utils::globalVariables(c("celltype", "hi", "lo", "top", "effect", "effect_ref_log2", "effect_ref_perm_log2", "go_name", "is_ref_flag", "label", "mlog10p",
                         "prop", "sample.groups", "shape", "signif_flag", "stars", "stat.perm", "term.label"))


#' @keywords internal
.onUnload <- function (libpath) {
  library.dynam.unload("cacoa", libpath)
}

#' Iterate over tree (list of lists of lists, etc) for `length(ids)` level,
#' interpret each element as a data.frame and bind them appending all levels as columns with
#' colnames corresponding to `ids`
#'
#' @keywords internal
rblapply <- function(list, ids, func) {
  if (length(ids) == 1) return(bind_rows(lapply(list, func), .id=ids[1]))
  return(bind_rows(lapply(list, rblapply, tail(ids, -1), func), .id=ids[1]))
}

# block randomization 
#' @keywords internal
permuteWithinBlocks <- function(v, blocks) {
  if (is.null(blocks)) return(sample(v, length(v), replace = FALSE))
  ave(v, blocks, FUN = function(w) sample(w, length(w), replace = FALSE))
}

#' Extract DE result table from various possible formats
#' @keywords internal
getDeTable <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) return(x)
  if (is.list(x) && !is.null(x$res) && is.data.frame(x$res)) return(x$res)
  NULL
}

# ---- small replacements of plyr::compact, reshape2::melt and tidyr::spread (base R) ----------------------------------------

# the list without its NULL elements
compactList <- function(x) Filter(Negate(is.null), x)

# long table of a matrix (as reshape2::melt on a matrix): one row per entry, the dimnames as `varnames` (numbers stay
# numbers, other names become factors in their order), the entries as `value.name`; rows run down the columns
meltMatrix <- function(m, varnames = c("Var1", "Var2"), value.name = "value") {
  m <- as.matrix(m); dn <- dimnames(m)
  conv <- function(x) { x <- utils::type.convert(x, as.is = TRUE); if (is.character(x)) factor(x, levels = unique(x)) else x }
  r <- if (is.null(dn[[1]])) seq_len(nrow(m)) else conv(dn[[1]])
  cc <- if (is.null(dn[[2]])) seq_len(ncol(m)) else conv(dn[[2]])
  df <- data.frame(rep(r, times = ncol(m)), rep(cc, each = nrow(m)), as.vector(m))
  names(df) <- c(varnames, value.name); df
}

# long table of a data frame (as reshape2::melt on a data frame): the `id.vars` repeated for each other column, the column
# names as a factor `variable.name` (in column order) and the values as `value.name`
meltDF <- function(df, id.vars = NULL, variable.name = "variable", value.name = "value") {
  df <- as.data.frame(df); mv <- setdiff(names(df), id.vars)
  out <- df[rep(seq_len(nrow(df)), length(mv)), id.vars, drop = FALSE]
  out[[variable.name]] <- factor(rep(mv, each = nrow(df)), levels = mv)
  out[[value.name]] <- unlist(lapply(mv, function(v) df[[v]]), use.names = FALSE)
  rownames(out) <- NULL; out
}

# wide table (as tidyr::spread): one row per combination of the other columns (sorted), one column per value of `key` (its
# levels, or its sorted values), filled with `value` (missing combinations `fill`)
spreadWide <- function(df, key, value, fill = NA) {
  df <- as.data.frame(df); ids <- setdiff(names(df), c(key, value)); kf <- df[[key]]
  keys <- if (is.factor(kf)) levels(droplevels(kf)) else sort(unique(as.character(kf)))
  idrows <- df[, ids, drop = FALSE]; key.id <- do.call(paste, c(lapply(idrows, as.character), sep = "\r"))
  uniq <- !duplicated(key.id); out <- idrows[uniq, , drop = FALSE]; ukey <- key.id[uniq]
  if (length(ids)) { o <- do.call(order, unname(as.list(out))); out <- out[o, , drop = FALSE]; ukey <- ukey[o] }
  rownames(out) <- NULL
  for (k in keys) { sel <- which(as.character(kf) == k); v <- df[[value]][sel][match(ukey, key.id[sel])]
    if (!is.na(fill)) v[is.na(v)] <- fill; out[[k]] <- v }
  out
}
