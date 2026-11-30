## The functional layer (plan D8, naming review section 2): one generic per analysis with the name of the Cacoa method,
## dispatching on a Cacoa object or on a container (a count matrix with the cell and sample tables, a Seurat or Conos object),
## which is turned into a Cacoa object by asCacoa() first. The Cacoa R6 class stays the stateful interface; the generics return
## the analysis result and leave it stored in the object as the methods do.

#' A Cacoa object from a container
#'
#' @param x `Cacoa` object (returned as is), matrix (genes x cells counts; sparse dgCMatrix accepted), Seurat object or
#'   Conos object
#' @param ... named arguments: the arguments of `Cacoa$new()`: `sample.per.cell`, `cell.groups`, `sample.metadata`, `formula`,
#'   `test`, `n.cores`, ...
#' @return a `Cacoa` object
#' @export
asCacoa <- function(x, ...) UseMethod("asCacoa")

#' @rdname asCacoa
#' @export
asCacoa.Cacoa <- function(x, ...) x

#' @rdname asCacoa
#' @export
asCacoa.default <- function(x, ...) {
  dots <- list(...); if (is.null(dots$verbose)) dots$verbose <- FALSE
  do.call(Cacoa$new, c(list(data.object = x), dots))
}

# the arguments of `...` that belong to the constructor, and the rest
.splitConstructorArgs <- function(dots) {
  ctor <- setdiff(names(formals(Cacoa$public_methods$initialize)), "data.object")
  is.ctor <- names(dots) %in% ctor
  list(ctor = dots[is.ctor], rest = dots[!is.ctor])
}

.runOn <- function(x, method, dots) {
  if (inherits(x, "Cacoa")) return(do.call(x[[method]], dots))
  a <- .splitConstructorArgs(dots)
  cao <- do.call(asCacoa, c(list(x), a$ctor))
  do.call(cao[[method]], a$rest)
}

#' Composition test (functional interface)
#'
#' The same analysis as `cao$estimateComposition()`: on a `Cacoa` object, or on a container with the constructor's arguments
#' (`sample.per.cell`, `cell.groups`, `sample.metadata`, `formula`, `test`, ...) given along with the analysis arguments.
#' @param x `Cacoa` object, or a container accepted by [asCacoa()] (count matrix, Seurat or Conos object)
#' @param ... named arguments: arguments of the method, and of `Cacoa$new()` when `x` is a container
#' @return the result of the method (also stored in the object)
#' @export
estimateComposition <- function(x, ...) UseMethod("estimateComposition")
#' @rdname estimateComposition
#' @export
estimateComposition.default <- function(x, ...) .runOn(x, "estimateComposition", list(...))

#' Cell-type expression shifts (functional interface)
#' @inheritParams estimateComposition
#' @return the result of `cao$estimateExpressionShifts()`
#' @export
estimateExpressionShifts <- function(x, ...) UseMethod("estimateExpressionShifts")
#' @rdname estimateExpressionShifts
#' @export
estimateExpressionShifts.default <- function(x, ...) .runOn(x, "estimateExpressionShifts", list(...))

#' Density map (functional interface)
#'
#' Estimates the per-sample cell densities on the graph when they are not stored yet (`cao$estimateCellDensity(method = "graph")`),
#' then the density map (`cao$estimateDensityMap()`).
#' @inheritParams estimateComposition
#' @return the result of `cao$estimateDensityMap()`
#' @export
estimateDensityMap <- function(x, ...) UseMethod("estimateDensityMap")
#' @rdname estimateDensityMap
#' @export
estimateDensityMap.default <- function(x, ...) {
  dots <- list(...)
  if (!inherits(x, "Cacoa")) { a <- .splitConstructorArgs(dots); x <- do.call(asCacoa, c(list(x), a$ctor)); dots <- a$rest }
  nm <- dots$name %||% "cell.density"
  if (is.null(x$test.results[[nm]])) x$estimateCellDensity(method = "graph", name = nm, verbose = isTRUE(dots$verbose))
  do.call(x$estimateDensityMap, dots)
}

#' Expression-shift map (functional interface)
#' @inheritParams estimateComposition
#' @return the result of `cao$estimateShiftMap()`
#' @export
estimateShiftMap <- function(x, ...) UseMethod("estimateShiftMap")
#' @rdname estimateShiftMap
#' @export
estimateShiftMap.default <- function(x, ...) .runOn(x, "estimateShiftMap", list(...))

#' Differential expression per cell type (functional interface)
#' @inheritParams estimateComposition
#' @return the result of `cao$estimateDEPerCellType()`
#' @export
estimateDEPerCellType <- function(x, ...) UseMethod("estimateDEPerCellType")
#' @rdname estimateDEPerCellType
#' @export
estimateDEPerCellType.default <- function(x, ...) .runOn(x, "estimateDEPerCellType", list(...))
