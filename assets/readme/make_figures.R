# The README figures of the cacoa repository from the pf example input (Habermann et al. 2020, IPF against control):
# cluster_based.png (composition and expression shifts side by side) and cluster_free.png (annotation, density map and
# expression-shift map, adjusted z), all on the Harmony graph and UMAP of the cells. Usage: Rscript readme_figs.R <inputs.rds> <out dir>
suppressMessages({ library(cacoa); library(ggplot2) })
args <- commandArgs(TRUE); d <- readRDS(args[1]); out <- args[2]; dir.create(out, showWarnings = FALSE)
h <- d$alternatives$harmony
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = h$embedding, graph = h$graph, n.cores = 8, verbose = FALSE)
cao$setOptions(n.permutations = 999, seed = 1); cao$setModel(~ Diagnosis, test = "Diagnosis")
t0 <- Sys.time()
cao$estimateComposition(); cao$estimateExpressionShifts(); cao$estimateDensityMap(); cao$estimateShiftMap()
cat(sprintf("analyses: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(cao$test.results[c("coda", "cell.density", "cluster.free.expr.shifts")], file.path(out, "pf_readme_results.rds"))

heading <- function(txt, size = 17) cowplot::ggdraw() + cowplot::draw_label(txt, fontface = "bold", size = size, x = 0.02, hjust = 0)
titled <- function(p, txt, rel = c(0.06, 1)) cowplot::plot_grid(heading(txt), p, ncol = 1, rel_heights = rel)

# cluster-based: two panels
g1 <- cowplot::plot_grid(titled(cao$plotComposition(), "Compositional changes"),
                         titled(cao$plotExpressionShifts(), "Expression shifts"), nrow = 1, rel_widths = c(1, 1.15))
ggsave(file.path(out, "cluster_based.png"), g1, width = 16, height = 9.5, dpi = 100, bg = "white")

# cluster-free: annotation, density (adjusted z), expression shift (adjusted z)
nolab <- theme(plot.title = element_blank())
a <- cao$plotEmbedding(color.by = "cell.groups", size = 0.1, alpha = 0.2, font.size = c(2.6, 3.6)) + theme(legend.position = "none")
dz <- cao$plotDensityMap(panels = "z.adj", cell.groups = NULL) + nolab
sz <- cao$plotShiftMap(panels = "z.adj", cell.groups = NULL) + nolab
g2 <- cowplot::plot_grid(titled(a, "Cell types", c(0.08, 1)), titled(dz, "Compositional changes", c(0.08, 1)),
                         titled(sz, "Expression shifts", c(0.08, 1)), nrow = 1)
ggsave(file.path(out, "cluster_free.png"), g2, width = 16, height = 5.6, dpi = 100, bg = "white")
cat("FINISHED_FIGS\n")
