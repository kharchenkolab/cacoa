# Regenerates r/src/RcppExports.cpp and r/R/RcppExports.R. During phase 1 some entry points still live in core/src with
# [[Rcpp::export]] attributes; Rcpp::compileAttributes() scans only src/, so the package is copied to a temporary directory
# with the core sources added, and the generated files are copied back. Usage: Rscript tools/compile_attributes.R [repo root]
args <- commandArgs(TRUE); root <- normalizePath(if (length(args)) args[1] else ".")
tmp <- tempfile("cacoa_attr"); dir.create(tmp)
stopifnot(file.copy(file.path(root, "r"), tmp, recursive = TRUE))
pkg <- file.path(tmp, "r")
core <- list.files(file.path(root, "core/src"), "\\.cpp$", full.names = TRUE)
core <- core[vapply(core, function(f) any(grepl("Rcpp::export", readLines(f, warn = FALSE), fixed = TRUE)), logical(1))]
if (length(core)) file.copy(core, file.path(pkg, "src"))
Rcpp::compileAttributes(pkg, verbose = FALSE)
for (f in c("src/RcppExports.cpp", "R/RcppExports.R")) stopifnot(file.copy(file.path(pkg, f), file.path(root, "r", f), overwrite = TRUE))
unlink(tmp, recursive = TRUE)
cat("RcppExports regenerated;", length(core), "core files still carry Rcpp::export attributes\n")
