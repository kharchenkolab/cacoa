## The tutorial data sets: real cohorts, thinned, hosted outside the package and downloaded once into the user's cache.

#' Example data sets of the tutorials
#'
#' Downloads a tutorial data set once into the user's cache directory (`tools::R_user_dir("cacoa", "cache")`, or `dir`) and
#' reads it. `"pf"`: the lungs of Habermann et al. 2020 (GSE135893; idiopathic pulmonary fibrosis against control, 22
#' samples) as used by the cacoa example notebooks, thinned to about 15,000 cells and 2,000 genes, with the Harmony kNN
#' graph, the UMAP and the sample table: a list with `counts` (genes x cells), `sample.meta`, `sample.per.cell`,
#' `cell.groups`, `embedding`, `graph` and `source`, the input of a `Cacoa` object. The same cells and genes ship for the
#' Python package (`cacoa.datasets.pf()`).
#' @param name data set: `"pf"`
#' @param dir cache directory (default: the user's cache directory for cacoa)
#' @param url base URL of the files (default: `getOption("cacoa.example.data.url")`, the project's data record); a
#'   `file://` URL serves a local copy
#' @param force download again even when the file is cached
#' @return the data set (a list)
#' @examples
#' \dontrun{
#' pf <- loadExampleData("pf")
#' cao <- Cacoa$new(pf$counts, sample.metadata = pf$sample.meta, sample.per.cell = pf$sample.per.cell,
#'                  cell.groups = pf$cell.groups, embedding = pf$embedding, formula = ~ Diagnosis, test = "Diagnosis")
#' }
#' @export
loadExampleData <- function(name = c("pf"), dir = NULL, url = getOption("cacoa.example.data.url", "https://zenodo.org/records/24652982/files"), force = FALSE) {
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
