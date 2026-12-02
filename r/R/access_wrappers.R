# accessor methods for uniform access to data from Conos, Seurat and other objects


#' Extract the cell groups from the object
#'
#' @param object Conos or Seurat object: the object from which to extract the cell groups
#' @rdname extractCellGroups
#' @export
extractCellGroups <- function(object) UseMethod("extractCellGroups", object)

#' @rdname extractCellGroups
#' @exportS3Method
extractCellGroups.Conos <- function(object) {
  if(is.null(object$clusters)) {
    stop('No cell groups specified and no clusterings found')
  }
  return(as.factor(object$clusters[[1]]$groups))
}

#' @rdname extractCellGroups
#' @exportS3Method
extractCellGroups.Seurat <- function(object) {
  groups <- Seurat::Idents(object)
  if (length(unique(groups)) <= 1) {
    stop('No cell groups specified and no clusterings found')
  }
  return(as.factor(groups))
}




#' Extract the cell groups from the object
#'
#' @param object Conos or Seurat object: the object from which to extract the cell graph
#' @rdname extractCellGraph
#' @export
extractCellGraph <- function(object) UseMethod("extractCellGraph", object)

#' @rdname extractCellGraph
#' @exportS3Method
extractCellGraph.Conos <- function(object) {
  if (is.null(object$graph)) {
    stop('No cell graph found in the object')
  }
  return(object$graph)
}

#' @rdname extractCellGraph
#' @exportS3Method
extractCellGraph.Seurat <- function(object) {
  graph.name <- object@misc$graph.name
  if (!is.null(graph.name)) {
    if (is.null(object@graphs[[graph.name]])){
      stop("Cannot find graph ", graph.name)
    }
    adj.mat <- object@graphs[[graph.name]]
  } else {
    if (length(object@graphs) == 0) {
      stop('No cell graph found in the object')
    }
    adj.mat <- object@graphs[[1]]
  }

  adj.mat %<>% as("CsparseMatrix")
  if (!isSymmetric(adj.mat)) {
    warning("The provided adjacency matrix is not symmetric. Converting it to undirected graph.")
    adj.mat <- (adj.mat + t(adj.mat)) / 2
  }
  graph <- igraph::graph_from_adjacency_matrix(adj.mat, mode="undirected", weighted=TRUE)
  return(graph)
}




# One layer of the assay of a Seurat object. SeuratObject >= 5 names the argument `layer`; earlier versions name it `slot`, ignore
# `layer` with a warning and return the normalized data, so the argument is chosen by the installed version. An Assay5 whose layer is
# split by sample (`counts.s1`, `counts.s2`, ...; `split()` in Seurat 5) is joined first. For the counts, values that are not whole
# numbers are reported: the tests that read counts (expression shifts, differential expression) model count noise.
seuratAssayData <- function(object, layer, assay=object@misc$assay.name, check.counts=(layer == 'counts')) {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    ao <- object[[assay]]
    if (inherits(ao, "Assay5")) {
      lay <- SeuratObject::Layers(ao, search = layer)
      if (length(lay) > 1) { ao <- SeuratObject::JoinLayers(ao, layers = layer); lay <- layer }
      dat <- if (length(lay) == 1) SeuratObject::LayerData(ao, layer = lay) else matrix(0, 0, 0)
    } else dat <- Seurat::GetAssayData(object, layer=layer, assay=assay)
  } else dat <- Seurat::GetAssayData(object, slot=layer, assay=assay)
  if (check.counts && any(dim(dat) == 0)) stop("The '", layer, "' layer of assay '", assay, "' is empty; cacoa needs the raw counts")
  if (check.counts && methods::is(dat, "dgCMatrix") && length(dat@x)) {
    x <- dat@x[seq_len(min(length(dat@x), 1e5))]
    if (any(abs(x - round(x)) > 1e-6)) warning("The '", layer, "' layer of assay '", assay, "' holds values that are not whole numbers; ",
                                               "expression shifts and differential expression expect raw counts", call.=FALSE)
  }
  dat
}

#' Extract the cell groups from the object
#'
#' @param object Conos or Seurat object, or a cells x genes dgCMatrix built by `Cacoa$new()` (with the `sample.per.cell`
#'   attribute): the object from which to extract the per-sample raw count matrices
#' @param transposed logical: whether to return each matrix transposed, cells x genes (default=TRUE)
#' @rdname extractRawCountMatrices
#' @export
extractRawCountMatrices <- function(object, transposed=TRUE) UseMethod("extractRawCountMatrices", object)

#' @rdname extractRawCountMatrices
#' @exportS3Method
extractRawCountMatrices.Conos <- function(object, transposed=TRUE) {
  return(lapply(object$samples, conos::getRawCountMatrix, transposed=transposed))
}

#' @rdname extractRawCountMatrices
#' @exportS3Method
extractRawCountMatrices.Seurat <- function(object, transposed=TRUE) {
  cnt <- seuratAssayData(object, 'counts')
  cms <- object$sample.per.cell %>% {split(names(.), .)} %>%
    lapply(function(cids) cnt[, colnames(cnt) %in% cids, drop=FALSE])
  if (transposed) {
    cms %<>% lapply(Matrix::t)
  }
  return(cms)
}

#' @rdname extractRawCountMatrices
#' @exportS3Method
extractRawCountMatrices.dgCMatrix <- function(object, transposed=TRUE) {
  if (isFALSE(attr(object, 'raw'))) stop("the matrix holds normalized values; the raw counts are needed")
  sample.per.cell <- attr(object, 'sample.per.cell')
  if (is.null(sample.per.cell)) stop("the matrix carries no sample per cell (the attribute is lost when the matrix is subset); build the Cacoa object from the matrix again")
  cms <- sample.per.cell %>% {split(names(.), .)} %>%
    lapply(function(cids) object[cids,])
  if (!transposed) {
    cms %<>% lapply(Matrix::t)
  }
  return(cms)
}




#' Extract the joint count matrix from the object
#'
#' @param object Conos or Seurat object, or a cells x genes dgCMatrix built by `Cacoa$new()`: the object from which to extract
#'   the joint count matrix
#' @param raw logical: if TRUE, return merged "raw" count matrices; otherwise normalized values (default=TRUE)
#' @param ... further arguments passed to the method (for Seurat objects: `transposed`, `sparse`)
#' @rdname extractJointCountMatrix
#' @export
extractJointCountMatrix <- function(object, raw=TRUE, ...) UseMethod("extractJointCountMatrix", object)

#' @rdname extractJointCountMatrix
#' @exportS3Method
extractJointCountMatrix.Conos <- function(object, raw=TRUE, ...) {
  return(object$getJointCountMatrix(raw=raw))
}

#' @param transposed logical: if TRUE, return the merged matrix transposed, cells x genes (default=TRUE)
#' @param sparse logical: if TRUE, return a sparse dgCMatrix when the data are dense (default=TRUE)
#' @rdname extractJointCountMatrix
#' @exportS3Method
extractJointCountMatrix.Seurat <- function(object, raw=TRUE, transposed=TRUE, sparse=TRUE, ...) {
  if (raw) {
    dat <- seuratAssayData(object, 'counts') %>%
      as("CsparseMatrix")
    if (transposed){
      dat %<>% Matrix::t()
    }
    return(dat)
  }

  layer <- object@misc$data.layer
  dat <- NULL
  if (is.null(layer) || layer == 'scale.data') {
    dat <- seuratAssayData(object, 'scale.data', check.counts=FALSE)
    dims <- dim(dat)
    dat.na <- all(dims == 1) && all(is.na(x = dat))
    if (any(dims == 0) || dat.na) {
      layer <- 'data'
    }
  }

  if (layer == 'data') {
    dat <- seuratAssayData(object, 'data', check.counts=FALSE)
  }

  if (is.null(dat) || any(dim(dat) == 0)) {
    stop("the Seurat object has no '", layer, "' layer with normalized expression: run Seurat::NormalizeData() first, or set data.layer in Cacoa$new()")
  }

  if (transposed){
    dat %<>% Matrix::t()
  }
  if (is.matrix(dat) && sparse){
    dat %<>% as("CsparseMatrix")
  }
  return(dat)
}

#' @rdname extractJointCountMatrix
#' @exportS3Method
extractJointCountMatrix.dgCMatrix <- function(object, raw=TRUE, ...) {
  if (attr(object, 'raw') == raw){
    return(object)
  }

  if (!attr(object, 'raw') && raw){
    stop("Cannot extract raw matrix from a normalized dgCMatrix")
  }

  return(object / pmax(rowSums(object), 0.1))
}



#' Extract the top overdispersed genes from the object
#'
#' @param object Conos or Seurat object: the object from which to extract the top overdispersed genes
#' @param n.genes integer or NULL: number of overdispersed genes to extract (NULL: all genes ranked) (default=NULL)
#' @rdname extractOdGenes
#' @export
extractOdGenes <- function(object, n.genes=NULL) UseMethod("extractOdGenes", object)

#' @rdname extractOdGenes
#' @exportS3Method
extractOdGenes.Conos <- function(object, n.genes=NULL) {
  getOdGenesUniformly <- utils::getFromNamespace("getOdGenesUniformly", "conos")
  return(getOdGenesUniformly(object$samples, n.genes))
}

#' @rdname extractOdGenes
#' @exportS3Method
extractOdGenes.Seurat <- function(object, n.genes=NULL) {
  # the variable-feature statistics of the assay, for v3 assays (`@meta.features`) and Assay5 (`@meta.data`) alike
  hv <- tryCatch(SeuratObject::HVFInfo(object, method = "vst", assay = object@misc$assay.name), error = function(e) NULL)
  if (is.null(hv) || !("variance.standardized" %in% names(hv)) || !nrow(hv)) {
    stop("The data object doesn't have gene variance info.",
         "Please, run FindVariableFeatures(assay='",
         object@misc$assay.name,
         "', selection.method='vst') first")
  }
  genes <- rownames(hv)[order(hv$variance.standardized, decreasing=TRUE)] %>% head(n.genes %||% length(.))
  return(genes)
}




#' Extract the sample/dataset per cell from the object
#'
#' @param object Conos or Seurat object: the object from which to extract the sample/dataset per cell
#' @rdname extractSamplePerCell
#' @export
extractSamplePerCell <- function(object) UseMethod("extractSamplePerCell", object)

#' @rdname extractSamplePerCell
#' @exportS3Method
extractSamplePerCell.Conos <- function(object) {
  return(object$getDatasetPerCell())
}

#' @rdname extractSamplePerCell
#' @exportS3Method
extractSamplePerCell.Seurat <- function(object) {
  return(object$sample.per.cell)
}



extractSampleGroups <- function(object, ref.level, target.level) {
  samp.names <- unique(extractSamplePerCell(object))
  if(!any(grepl(ref.level, samp.names))) {
    stop("'ref.level' not in the data object sample names.")
  }
  sg <- grepl(ref.level, samp.names) %>% ifelse(ref.level, target.level) %>%
    setNames(samp.names)
  return(sg)
}




#' Extract embeddings from the object
#'
#' @param object Conos or Seurat object: the object from which to extract the embedding
#' @rdname extractEmbedding
#' @export
extractEmbedding <- function(object) UseMethod("extractEmbedding", object)

#' @rdname extractEmbedding
#' @exportS3Method
extractEmbedding.Conos <- function(object) {
  return(object$embedding)
}

#' @rdname extractEmbedding
#' @exportS3Method
extractEmbedding.Seurat <- function(object) {
  if (!is.null(object@reductions$umap)){
    return(object@reductions$umap@cell.embeddings)
  }
  if (length(object@reductions) == 0){
    return(NULL)
  }
  return(object@reductions[[1]]@cell.embeddings)
}




#' Extract the gene expression from the object
#'
#' @param object Conos or Seurat object, or a cells x genes dgCMatrix: the object from which to extract the gene expression
#' @param gene character vector: names of the genes on which to subset
#' @rdname extractGeneExpression
#' @export
extractGeneExpression <- function(object, gene) UseMethod("extractGeneExpression", object)

#' @rdname extractGeneExpression
#' @exportS3Method
extractGeneExpression.Conos <- function(object, gene) {
  return(conos::getGeneExpression(object, gene))
}

#' @rdname extractGeneExpression
#' @exportS3Method
extractGeneExpression.Seurat <- function(object, gene) {
  return(extractJointCountMatrix(object, raw=FALSE, transposed=FALSE, sparse=FALSE)[gene,])
}

#' @rdname extractGeneExpression
#' @exportS3Method
extractGeneExpression.dgCMatrix <- function(object, gene) {
  return(object[,gene])
}
