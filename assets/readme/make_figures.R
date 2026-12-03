# The README figures of the cacoa repository from the pf example input (Habermann et al. 2020, IPF against control), all on
# the Harmony graph and UMAP of the cells: cluster_based.png (composition and expression shifts) and cluster_free.png (the
# annotation, the density map and the expression-shift map, adjusted z). Usage: Rscript make_figures.R <pf_inputs.rds> <out dir>
suppressMessages({ library(cacoa); library(ggplot2) })
cowplot::set_null_device("agg")   # cowplot measures text on a null device: the same fonts as the ragg device that draws
args <- commandArgs(TRUE); d <- readRDS(args[1]); out <- args[2]; h <- d$alternatives$harmony
cao <- Cacoa$new(d$counts, sample.metadata = d$sample.meta, sample.per.cell = d$sample.per.cell, cell.groups = d$cell.groups,
                 embedding = h$embedding, graph = h$graph, n.cores = 8, verbose = FALSE)
cao$setModel(~ Diagnosis, test = "Diagnosis", verbose = FALSE); cao$setOptions(plot.provenance = FALSE)
rf <- file.path(out, "pf_readme_results.rds"); keep <- c("coda", "expression.shifts", "cell.density", "cluster.free.expr.shifts")
if (file.exists(rf)) { r <- readRDS(rf); for (n in names(r)) cao$test.results[[n]] <- r[[n]] }
if (!all(keep %in% names(cao$test.results))) {   # the analyses (about 5 min on 8 cores), saved for redrawing
  cao$setOptions(n.permutations = 999, seed = 1)
  cao$estimateComposition(); cao$estimateExpressionShifts(); cao$estimateDensityMap(); cao$estimateShiftMap()
  saveRDS(cao$test.results[keep], rf)
}

heading <- function(txt, size = 17) cowplot::ggdraw() + cowplot::draw_label(txt, fontface = "bold", size = size, x = 0.5, hjust = 0.5)
titled <- function(p, txt, rel = c(0.06, 1)) cowplot::plot_grid(heading(txt), p, ncol = 1, rel_heights = rel)

# cowplot measures text when it combines the plots, so the figure is built with the drawing device already open (otherwise
# the labels are measured with another device's fonts and do not fit)
savePng <- function(file, width, height, build) {
  ragg::agg_png(file, width = width, height = height, units = "in", res = 100, background = "white"); print(build()); grDevices::dev.off()
}
savePng(file.path(out, "cluster_based.png"), 16, 9.5, function()
  cowplot::plot_grid(titled(cao$plotComposition(), "Compositional changes"),
                     titled(cao$plotExpressionShifts(), "Expression shifts"), nrow = 1, rel_widths = c(1, 1.15)))

set.seed(3); emb <- as.data.frame(h$embedding[names(d$cell.groups), 1:2]); names(emb) <- c("x", "y"); emb$type <- d$cell.groups
lab <- do.call(rbind, lapply(split(emb, emb$type), function(e) data.frame(type = e$type[1], x = median(e$x), y = median(e$y))))
ty <- levels(emb$type); pal <- setNames(grDevices::rainbow(length(ty), s = 0.85, v = 0.9)[sample(length(ty))], ty)   # (fixed order: set.seed below)
a <- ggplot(emb, aes(.data$x, .data$y)) + geom_point(aes(colour = .data$type), size = 0.1, alpha = 0.2) + scale_colour_manual(values = pal, guide = "none") +
  ggrepel::geom_text_repel(data = lab, aes(label = .data$type), size = 4.1, bg.color = scales::alpha("white", 0.75), bg.r = 0.15,
                           force = 3, force_pull = 0.5, box.padding = 0.25, max.iter = 1e5, max.time = 5, min.segment.length = 0.3, segment.colour = "grey40", max.overlaps = Inf, seed = 7) +
  theme_bw() + theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.grid.minor = element_blank())
inside <- theme(plot.title = element_blank(), legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
                legend.background = element_rect(fill = scales::alpha("white", 0.7), colour = NA), legend.direction = "vertical")
dz <- cao$plotDensityMap(panels = "z.adj", cell.groups = NULL) + inside
sz <- cao$plotShiftMap(panels = "z.adj", cell.groups = NULL) + inside
savePng(file.path(out, "cluster_free.png"), 16, 5.6, function()
  cowplot::plot_grid(titled(a, "Annotation", c(0.08, 1)), titled(dz, "Compositional changes", c(0.08, 1)),
                     titled(sz, "Expression shifts", c(0.08, 1)), nrow = 1))
cat("FINISHED_FIGS\n")
