## The tutorial data sets: real cohorts, thinned, hosted outside the package and downloaded once into the user's cache.

#' Example data sets of the tutorials
#'
#' Downloads a tutorial data set once into the user's cache directory (`tools::R_user_dir("cacoa", "cache")`, or `dir`) and
#' reads it. `"ms"` (the default): the cortex of Schirmer et al. 2019 (multiple sclerosis lesions against control, 21
#' samples, single-nucleus RNA-seq), 14 well-covered cell types, at most 1,800 nuclei per sample and 2,000 genes; `"pf"`: the
#' lungs of Habermann et al. 2020 (GSE135893; idiopathic pulmonary fibrosis against control, 22 samples), thinned to about
#' 15,000 cells and 2,000 genes. Each comes with the Harmony kNN graph, the UMAP and the sample table of the cacoa example
#' notebooks: a list with `counts` (genes x cells), `sample.meta`, `sample.per.cell`, `cell.groups`, `embedding`, `graph`
#' and `source`, the input of a `Cacoa` object. The same cells and genes ship for the Python package
#' (`cacoa.datasets.load_example_data()`).
#' @param name character string, one of `"ms"`, `"pf"` or `"alz"`: the data set
#' @param dir character string or NULL: cache directory (NULL, the default: the user's cache directory for cacoa)
#' @param url character string: base URL of the files (default: `getOption("cacoa.example.data.url")`, the project's data
#'   record); a `file://` URL serves a local copy
#' @param force logical: download again even when the file is cached
#' @return the data set (a list)
#' @examples
#' \dontrun{
#' ms <- loadExampleData("ms")
#' cao <- Cacoa$new(ms$counts, sample.metadata = ms$sample.meta, sample.per.cell = ms$sample.per.cell,
#'                  cell.groups = ms$cell.groups, embedding = ms$embedding, graph = ms$graph, formula = ~ diagnosis, test = "diagnosis")
#' }
#' @export
loadExampleData <- function(name = c("ms", "pf", "alz"), dir = NULL, url = getOption("cacoa.example.data.url", "https://zenodo.org/records/24677086/files"), force = FALSE) {
  name <- match.arg(name); file <- sprintf("%s_tutorial.rds", name)
  dir <- dir %||% tools::R_user_dir("cacoa", "cache"); dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(dir, file)
  if (force || !file.exists(path)) {
    src <- paste0(sub("/$", "", url), "/", file)
    message(sprintf("downloading %s to %s", src, path))
    status <- utils::download.file(src, path, mode = "wb", quiet = TRUE)
    if (status != 0 || !file.exists(path)) stop(sprintf("could not download %s", src))
  }
  readRDS(path)
}
