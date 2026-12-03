# cacoa 0.5.0 (development, branch lm2)

## Python: limma-voom and gene-set enrichment (2026-12-01)

- Maps with a color key inside the panel: cell-type labels in the key's corner move out of it (R: ggrepel keeps them off the
  corner; Python: the labels are moved out of the key the short way and kept inside the panel). The map labels lost with the
  text labels of the previous change are back.
- R composition plot: the legend below the panel in two rows, its keys side by side (was four rows).
- Covariate screen: each distance matrix is put in the order of the sample table before the shared relabelings are applied,
  so that the p-values no longer depend on the order of the matrix's samples; R and Python now give the same p-values
  (Python ordered the samples by name and so relabeled other samples than R).
- Cell-type labels on embeddings are plain text with a thin white outline instead of a translucent box (R and Python);
  R `plotEmbedding()` labels are sized 2.5-4 as on the maps (was sccore's 3-7).
- Quick starts: figures sized for the page (as the example notebooks), the Python covariate screen with the same number of
  permutations as R.
- Sample-table variables are drawn by their encoding, never by the number of their values: a number is continuous (a
  color scale), a factor, character or logical categorical, an ordered factor ordinal (colors in the levels' order).
  `plotEmbedding()` no longer turns a number with 6 or fewer values into categories and keeps a factor's level order;
  categorical legends are left out above 12 levels (the embedding labels the groups instead); a numeric `shape.by` is an
  error instead of a silent conversion; Python's sample maps and design plots use distinct colors instead of cycling 10.
  Models fit an ordered factor as R does by default (as categories). The model report notes a numeric covariate with 3-5
  values (fitted as a linear trend; make it a factor if the values are labels).
- Composition plots: the dashed line (the geometric mean of all cell types, or the reference cell types) is named in the
  legend with the band and the interval, not written inside the panel (R and Python).
- R: `plotSampleDistances()` draws several maps in one row from vectors of `space`, `values`, `cell.type`, `color.by`,
  `shape.by` or `title` (equal panels, each legend below its map, long titles and subtitles wrapped); long map titles wrap.
- R plots: the default theme is `theme_bw(base_size = 9)` (sized for notebook figures with several panels); map labels
  2.5-4 (was 3-5); `plotGeneProgramScores()` (Python `pl.program_scores()`) draws all programs on one color scale with one
  key in the grid (the mean change of the program's genes, log10).
- The contrast tree can be rotated: `plotContrastTree(flip = TRUE)` / `plotCompositionTree(flip = TRUE)` (Python
  `pl.contrast_tree(flip=True)`) puts the cell types down the left side with horizontal labels and the root on the right.
- R: several results side by side in one call, as a list in Python: `plotExpressionShifts()` and `plotComposition()` take
  vectors of `name` (and `test`, `title`) and draw the results in one row with a short axis title and one legend below.
- R figures: titles of combined plots (`plotShiftDetail()`, `plotSampleDistances(values = "both")`, `plotExpressionShifts()` with
  the gene margin, `plotFitDiagnostics()`) sit over the first panel's box, not at the figure's edge; map color keys are inside
  the panel also for a single panel and for the gene-program scores (corner chosen over the key's height); the shift plot's
  axis title has two lines and its keys stack, so two plots fit side by side; `plotSensitivity()` draws at most `max.types`
  (12) cell types, three to a row. Python: figure titles of `pl.sensitivity()` and `pl.shift_detail()` start at the first
  panel; `pl.shift_genes()` is compact. The tutorials render at twice the pixels (`fig.retina = 2`, `retina` in Jupyter).
- Python figures are sized for a notebook page: 110 dpi, at most 9 x 7 inches (about 1000 x 770 pixels, shown unscaled on
  GitHub and in Jupyter), text of at least 7 points; per-cell-type charts fit their rows to that height. Cell-type labels on
  the embeddings are plain text on a faint backing, sized by the number of cells (as R); map color keys are inside the panels;
  embedding panels take the embedding's aspect. Several results side by side are one call with a list: `pl.density_map()`,
  `pl.shift_map()` (one AnnData, basis or label key per map if needed), `pl.composition()`, `pl.expression_shifts()`,
  `pl.de_counts()`, `pl.sample_map()` and `pl.map_summary_plot()`, with one title per result. `pl.sensitivity()` draws at most
  `max_types` (12) cell types by default; `pl.figure()` takes `nrows`.
- The split-sample test of gene programs draws its halves from the core's generator (`splitSamples()`, Python `split_samples()`):
  the same `split.seed` now gives the same halves in R and Python (R used its own generator, Python numpy's, so the two tested
  different halves). The halves of a given seed differ from earlier versions.
- Gene programs: `getGenePrograms()` (Python `GenePrograms.top_genes()`) lists per program its size, localization and the genes
  most correlated with its score. `plotGeneProgramGenes()` on shift-map programs no longer copies the map's whole gene evidence
  (it ran out of memory on large maps); Python `pl.program_scores()` draws every program by default, in rows of four.
- Gene programs of the shift map (`estimateGenePrograms(source = "shift.map")`, Python `tl.gene_programs()`): the genes'
  effects (log fold changes, clipped at their 99.5 % quantile) are clustered on their precision-weighted correlation over the
  cells, instead of the z-scores; the z-scores carry the statistical power, which every gene shares in well-sampled regions,
  and made genes changed in the same direction look alike (several near-identical "up everywhere" programs). Programs are
  scored by the precision-weighted mean effect of their genes and numbered from the most localized to the broadest
  (`$localization`). `method = "pam"` (default) or `"ward"`; 10 programs by default (was 15 in R, chosen by the silhouette in
  Python); genes count as changed at |z| >= 2 (`changed.z`, Python `z_min`). Python's PAM is now R's algorithm (BUILD and SWAP,
  deterministic), and both languages give the same programs on the same evidence. The split-sample test uses the same programs.
  The program score plot no longer draws cells without an estimate (black) and centers signed scores at 0.

- Map panels (`plotDensityMap()`, `plotShiftMap()`): the color keys sit inside each panel, in the emptiest corner of the
  embedding, instead of a strip below, so the panels use the figure's space.

- Python figure sizes: charts at 100 dpi (embeddings stay at 150), and the plots that grow with the number of cell types or
  samples (fit diagnostics, sample influence, sensitivity, contrast tree, variance partition, map summaries, covariate screen,
  enrichment) capped near R's sizes, so notebooks on GitHub no longer show them oversized; the contrast tree's color bar
  sits beside the tree, clear of the labels.

- Python: the DE-count and shift plots color the cell types over all the types a result considered (shown and skipped), so a
  cell type keeps its color across plots of runs that skip different types.

- Titles for comparisons side by side: `plotExpressionShifts(title = )` (above the gene margin too) and
  `plotDensityMap(titles = )` / `plotShiftMap(titles = )` (per panel). Python: `pl.density_map()` and `pl.shift_map()` take
  `ax` (one axes per panel) and `titles`, and floor the z color scale at `z_floor` (2.33, as R's `z.floor`), so a map without
  signal no longer shows its noise in saturated colors.

- Rotated plots: `plotComposition(flip = TRUE)` and `plotExpressionShifts(flip = TRUE)` put the cell types along the
  horizontal axis (tilted labels, p-values centered over them; the gene margin of the shifts above the panel). The single-panel
  plots also work with `+ ggplot2::coord_flip()`; the gene margin is a second panel that `coord_flip()` cannot reach.
- A Seurat object without normalized expression gives a clear error ("run Seurat::NormalizeData() first"); sccore >= 1.0.6
  (its `embeddingPlot(object = )`, #56); the documentation of the expression shifts explains negative values (an unbiased
  estimate of a shift near zero; #55).

- The joint sample distance over all cell types: pairs of samples that cannot be completed (they share no cell type with
  enough cells) were left at -1, which gave impossible R2 (above 1) in the covariate screen and metadata separation of small
  cohorts; such samples are now left out with a message naming them, and too few remaining samples is an error (R and
  Python, which now also leaves out samples seen only in cell types it does not use, as R).

- A sample table that does not match the cells: cells of samples without a row are left out, with a warning naming them
  (the constructor stopped with "sample identifiers ... do not match"); rows without cells are dropped, with a message (the
  composition and the density map failed on them). Python's `tl.set_model()` reports the same (#28).

- A Seurat cell graph with several connected components is kept (the constructor dropped `graph.name` and fell back to the
  object's first graph), and the max-t density adjustment and the z-score smoothing work on it (#21).

- Expression shifts when no cell type has enough cells for the distance model (`min.cells.magnitude`, e.g. small cohorts):
  `estimateExpressionShifts()` failed ("replacement has 1 row, data has 0"); it now reports the gsd p-values, and the plots
  show each cell type as "size n/a" (R and Python).
- Build: `CXX_STD = CXX17` in the Makevars (R 4.1 and 4.2 default to C++14), `Makevars.win` as `Makevars` (it lacked three
  core sources), the bindings compile as C++14 too; install from GitHub with `build = FALSE` (#77, #41).

- `plotExpressionShifts()` no longer prints the provenance line (model, permutations) above the plot by default; the
  option `plot.provenance = TRUE` (`cao$setOptions()`) or `show.provenance = TRUE` brings it back. The model report
  (`print(cao$model)`) holds the same information.

- Embedding plots: the cell-type labels have no border (plain text on a semi-transparent backing; with ggplot2 4 the
  `label.size = NA` of sccore no longer removed it), and `plotEmbedding(color.by = )` draws a numeric sample-table column with
  more than six values on a continuous scale (Spectral, as Python) instead of one color per value.

- `plotCompositionSamples(shape.by = )` (Python `pl.composition_samples(shape_by=, sample_meta=)`) draws one symbol per level of
  a sample-table column (e.g. sex); the points are semi-transparent (`alpha`, default 0.6), so overlapping samples stay visible.

- `plotDesign("balance")` with a numeric tested variable draws it by the levels of a discrete covariate (box plot) and
  against a continuous one (scatter), instead of one box per value.

- Python: `tl.sample_space(cell_types=)` gives one cell type's (or several types') sample distance, as R's per-type sample maps.

- Python: the model report notes, as R's, a continuous covariate outside the range of a level of the tested factor (pf: the
  controls younger than every IPF lung) and continuous covariates exchanged with the rows under a grouping term (approximate);
  the GSEA false-discovery rate is floored at one null draw (it could be 0).

- Gene programs cluster at most 1,000 genes by default (R `estimateGenePrograms(n.top.genes = 1000)`, was all; Python
  `max_genes=1000`, was 2,000; the split test already used 1,000 in R). With the diagnosis relabeled, pf's per-gene z-scores
  still reach |z| >= 2 in a fifth of the cells for the median gene; about 1,000 genes exceed the relabeled maps' 99th
  percentile, so the rest adds mostly noise to the programs.

- Python: `pl.composition_samples()` draws a numeric tested variable as R does (the proportions against its values, the fold
  change per unit in the panel title); it required a two-level contrast.

- Python gene programs: the precision-weighted gene correlation comes from five matrix products instead of a loop over the
  genes (equal to 1e-15; pf, 89k cells x 1,000 genes: the programs took 22 min, now seconds); a constant gene correlates 0.

- Python: `tl.sample_space()` records how its distance enters a sample map (`attrs["dist"]`: "cor" for the expression space,
  "l2" for the composition) and `pl.sample_map()` takes it by default; before, the expression space's correlation distance
  was squared as a Euclidean one, which inflated the subtitle's R2 against R's (alz: condition 0.36 instead of R's 0.21).

- Gene programs: `estimateGenePrograms()` no longer stalls on large maps. The gene correlation comes from cross-products
  (sparse, or BLAS on blocks of cells) instead of `stats::cor()` on a dense copy, PAM uses FastPAM1 (`pamonce = 3`, the swaps of
  the original PAM), and the program scores take one vectorized trimmed mean; results are unchanged. `plotGeneProgramGenes()` draws
  programs of the shift map (`source = "shift.map"`) from the map's gene evidence instead of requiring `estimateClusterFreeDE()`.

- Embedding maps: `plotDensityMap()` and `plotShiftMap()` (Python: `pl.density_map()`, `pl.shift_map()`) label the cell types
  on the first panel only (`label.panels = "first"`, `"all"` for every panel). Python `pl.enrichment()` is a dot plot as R's
  collapsed ontology plot (color: mean NES of a term group, size: share of its sets significant); `tl.gene_programs(max_genes=)`.

- Python: `pl.shift_genes()` (R: `plotExpressionShiftGenes()`, the genes behind the cell-type shifts) and
  `pl.metadata_separation()` (R: `plotMetadataSeparation()`, from a covariate screen's "all cell types" row);
  `tl.gene_programs(shift_map=)` reuses a shift map computed with `keep_genes=True`; limma-voom fits designs with aliased
  columns (e.g. a fixed patient factor in a cell type where a patient has too few cells) as R's `lmFit()` does.

- Python: `tl.enrichment(de, sets="GO:BP", method="gsea" | "ora")` (`cacoa.enrichment`), native: preranked GSEA on the DE
  z-scores (enrichment scores equal to fgsea's; NES against random sets of the same size; GSEA's pooled false-discovery rate,
  where R uses fgsea's multilevel p-values with BH) and over-representation of the top genes per direction (hypergeometric, as
  clusterProfiler); gene sets from a dict, a GMT file or MSigDB's GO collections (`tl.gene_sets()`, human or mouse, downloaded
  once and cached); `pl.enrichment()` draws the gene sets across cell types (R: `plotOntologyHeatmapCollapsed()`; redundant
  sets dropped by gene overlap instead of GO families).

- Python: `tl.de_per_cell_type(method="limma-voom")` (and `cacoa.de.de_per_cell_type(test="limma-voom")`), native in numpy
  (`cacoa.limma`): TMM factors, voom weights with limma's adaptive span, the intra-block correlation of a grouping term
  `(1 | g)` (`duplicateCorrelation()` with statmod's REML), the fit on the contrast design and the empirical Bayes moderation;
  equal to R's to rounding on the tutorial data. The per-type gene filter keeps genes detected in more than `min_cell_frac` of
  the cells, as R (it was "at least").

## Dead arguments removed; checks and consistency (2026-11-30)

- Removed arguments that no longer did anything: `estimateClusterFreeDE(robust, wins, smooth, adjust.pvalues)` (from the
  former fitter: use `robust.method`, `smoothClusterFreeZScores()`, and `estimateShiftMap()` for adjusted per-cell evidence),
  `estimateComposition(n.seed, method)` (from the former `runCoda()`; the seed is the option `seed`),
  `estimateCellDensity(sample.metadata)` and `estimateDensityMap(sample.metadata)` (the model defines what is tested), and
  the internal `gsdMagnitudes(tau2)`, `inferencePrecompute(Z)`. `loadExampleData()` offers `"ms"` and `"pf"` only.
- Sensitivity: a cell type whose samples allow a single labeling under the current model is reported as "not testable"
  (both languages) instead of a verdict from its degenerate noise band.
- The `extract*()` methods for Conos, Seurat and dgCMatrix are registered as S3 methods.
- `plotEmbedding()` places the legend of a sample-table column in the emptiest corner of the embedding.
- Python: `composition(strata)` and `tl.composition(strata_key)` removed (the formula's grouping term `(1 | g)` relabels within
  groups); `seed=None` draws a seed everywhere, as in R (`tl.composition` defaults to `seed=1` like the other analyses);
  unknown choices raise errors (`order`, `interval` (now with `"none"`), `effect_scale`, `normalization`, `alternative`,
  `covariate_screen(value="R2")` with the dispersion); `pl.contrast_tree(alpha=)`; warnings when `show_genes` needs a new
  figure, when a gsd result alone is given arguments it cannot use, and when `pseudobulk(genes=)` names genes not in the data;
  `shift_map(k=)` sets the smallest neighborhood (R's `k`); the map's gene evidence carries the gene names, which
  `gene_programs()` uses; `gene_programs(z_clip=)` caps the z-scores of the loadings and the mean |z| (R's `max.z`).

## Argument documentation; the map plots alike (2026-11-30)

- Every argument of the R reference pages starts with the form it takes (character string, numeric vector, data.frame with
  one row per sample, factor named by cell, formula, ...); the Python API reference has numpydoc sections (each argument's
  form, default and meaning, and what is returned). Wrong defaults and descriptions found on the way were corrected.
- `plotDensityMap()` and `plotShiftMap()` draw the same panels, chosen with `panels` (any of `"effect"`, `"z"`, `"z.adj"`;
  default all three), each with the cell types labeled and the significance outline (now on by default); one panel gives
  one plot. Python `pl.density_map()` / `pl.shift_map()` take the same `panels`, and the map results carry `z_pooled`. The
  former selectors (`what`, `adjust`; `adjusted`) still work.
- `plotEmbedding(color.by = c("cell.groups", "condition"))` draws one panel per value; a sample-table column is drawn with its
  legend inside the panel, without labels on the map, in a fixed random order and, for two levels, in the conditions' blue
  and red (the same in Python).
- `plotExpressionShifts()` shows the gene-count margin by default for gsd results, as Python.
- Fixed: `plotDEStabilityPerCellType(pallete =)` was ignored; `saveEnrichmentFamiliesTable(subtype =, genes =)` did not
  filter. Python: `tl.gene_programs()` built its gene list from `X` whatever `layer` / `use_raw` the map used;
  `tl.gene_program_split_test()` accepts a model from `tl.set_model()`; `tl.check_sensitivity(jackknife=False)` skips the
  leave-one-out refits of the alternative models (it did nothing before).
- The quick starts follow the outline Initialization, The model, Composition (cluster-based, cluster-free), Expression shifts
  (cluster-based, cluster-free), Robustness; the per-cell-type DE section is gone.

## The same relabelings in R and Python; the random baseline in Python (2026-11-30)

- The analyses hand their `seed` to the core's generator itself. Until now R seeded it with a number drawn from R's stream after
  `set.seed(seed)`, so the random (not enumerated) relabelings differed from Python's despite the note of 2026-11-28; R and
  Python now give identical p-values from the same seed. Every p-value from drawn relabelings changes once, within Monte Carlo
  error (enumerated relabelings and all observed statistics are unchanged). The covariate screen and the random-baseline
  composition test (`random.baseline = TRUE`) also draw from the core now (`freePermutations()`), instead of `sample.int()`.
- Huber fits count tied relabelings within 1e-7 |t| (they agree only to about 1e-9, the fit's convergence), instead of 1e-12.
- Python: `composition(..., random_baseline=True)` (also through `tl.composition`), the random-baseline composition test of
  `estimateComposition(random.baseline = TRUE)`: the same estimates, p-values, reference block and errors as R on the same seed.
- Python: `tl.set_model()` returns the model every analysis uses, printed as `cao$setModel()` prints it; the analyses accept
  it in place of formula and test.
- The tutorials are rendered locally (`tools/render_tutorials.sh`) and committed with their results; CI only formats them
  (`CONTRIBUTING.md`).

## Release hygiene (2026-11-29)

- `R CMD check` of the self-contained source package (`tools/sync_core.sh`) is clean of NOTEs: Rd cross-references and usage
  entries fixed, `SeuratObject` declared in Suggests, this file's heading carries the version. The remaining warnings are the
  vignette of a check run without building vignettes; the `-fno-math-errno` flag left the Makevars (no measurable gain).
- The vignette and the README call the methods by their current names (`estimateComposition()`, `estimateShiftMap()`, ...);
  the former names remain as silent aliases.
- `estimateGenePrograms(source = "shift.map", n.top.genes = k)` clusters the k genes changed in the most cells of the map's
  evidence (default `Inf`: all tested genes, which is slow for PAM beyond a few thousand genes).
- Python: `pseudobulk()` is 12 times faster on a 9,000-cell data set (a quadratic gene lookup removed).
- The former gene-program route runs again: the gene selection by `"z"`, `"z.adj"` and `"lfc"` that `smoothClusterFreeZScores()`
  and `estimateGenePrograms()` request had been lost, and `getTopGenes()` required log fold changes the per-cell DE no
  longer stores (the lfc filter now applies only when they exist).
- The split-sample test of gene programs (`splitTestGenePrograms()`, `cao$testGeneProgramsSplit()`; Python `split_test()`,
  `tl.gene_program_split_test()`): programs are found on a random half of the samples (`splitSamples()`) and each is tested
  on the other half by the shift map on its genes alone, under relabelings of the test half, so the p-values of the test
  half are exact. Programs found on the whole data stay descriptive.

## The core draws the relabelings and smooths the noise curves by default (2026-11-28)

- `draws = "core"` is now the default of `permutationPlan()`, `modelPermutations()`, `drawPermutations()`, the shift tests and the
  cluster-free functions, and so of every class method: the relabelings come from the core's portable generator (seeded from
  R's stream, so `set.seed()` still fixes them), the same ones the Python interface draws from the same seed. Every
  randomization p-value changes once, within Monte Carlo error; the observed statistics do not change. `draws = "r"` restores
  `sample.int()`.
- `noise.smoother = "core"` (and `smoother = "core"` in `fitShiftNoiseCurves()`) is the default: the noise curves of the shift
  map are smoothed by the core's exact local quadratic fit instead of `stats::loess` with its interpolated surface. The map's
  statistics change by up to a few percent of the noise curves; `"loess"` restores the former curves.
- Gene programs on the shift map's evidence (plan: `plans/GENE_PROGRAMS_PLAN.md`, option 1): with `keep.genes = TRUE`,
  `estimateShiftMap()` keeps, per tested neighbourhood, the contrast estimate and moderated error of every gene (the gsd
  kernel's own quantities for the observed labels), scattered to the cells as `genes` (`beta`, `prec`, `z`);
  `estimateGenePrograms(source = "shift.map")` clusters those z-scores with the existing methods, so the programs share the
  map's neighbourhoods, scale, noise model, gene filter and design. In Python: `cacoa.programs.gene_programs()` and
  `cacoa.tl.gene_programs(adata, formula, test)` (precision-weighted correlation, k-medoids, the number of programs by the
  silhouette when not given).
- The label-free random choices of the maps come from the core's generator too (`draws = "core"`, the default of
  `diffusionNeighbourhoodLists()`, `solveKernelBeta()`, `kernelEffectiveSize()`, `heatLogDensity()`, `fitShiftNoiseCurves()` and
  the cluster-free functions): the order in which candidate centers are taken, the unit subset of the noise fit and the probe
  vectors of the heat kernel. The Python interface draws the same, so its neighborhoods, kernel strengths and maps are the ones
  R builds from the same seed. `draws = "r"` restores R's `sample()`.
- The check against the phase-0 reference (`phase0/R/compare_mc.R`) accepts p-value tables that differ within the Monte
  Carlo error of two independent runs and requires every other column within 1e-8.

## Method names, containers, a functional interface, core draws (naming review of 2026-11-28)

- The `Cacoa` methods are named by analysis: `estimateComposition()` / `plotComposition*()` (formerly `estimateCellLoadings()`,
  `plotCellLoadings()`, `plotCoda*()`), `estimateExpressionShifts()` / `plotExpressionShifts()` (formerly `...Magnitudes()`),
  `estimateDensityMap()` / `plotDensityMap()` (formerly `estimateDiffCellDensity()`), `estimateShiftMap()` / `plotShiftMap()` and
  `estimateMapSummary()` (formerly `estimateClusterFreeExpressionShifts()` / `...Summary()`), `getTopGenes()`, `plotGeneShifts()`,
  `plotDECounts()`, `estimateEnrichment*()` / `plotEnrichment*()` (formerly `...Ontology...`), `getCountMatrix()`, `checkNeighborhoods()`.
  The former names remain as aliases (see `plans/NAMING_REVIEW.md` in the project for the table); they will warn at a later release.
- A functional interface: `estimateComposition(x, ...)`, `estimateExpressionShifts()`, `estimateDensityMap()`, `estimateShiftMap()` and
  `estimateDEPerCellType()` are S3 generics that run the method on a `Cacoa` object or on a container (a count matrix, a Seurat or
  Conos object), which `asCacoa()` turns into a `Cacoa` object with the constructor's arguments taken from `...`.
- Seurat v5 objects with split layers (`counts.sample1`, ...) are joined when read; variable genes come from `HVFInfo()`; the
  pseudobulk and gsd inputs are taken from the joint count matrix of a Seurat or matrix object directly (normalized matrices are refused).
- `permutationPlan(..., draws = "core")` and `modelPermutations(..., draws = "core")` draw the relabelings in the core (PCG32, the same
  draws in R and Python); the default `"r"` keeps R's RNG and the published p-values.
- `testPairwiseEffects()`, `testTermEffects()` and `expressionShiftsForModel()` take `draws = "core"` as well.
- `clusterFreeExpressionShifts()`, `gsdShiftsPerCellType()` and `fitShiftNoiseCurves()` take `noise.smoother = "core"`: the noise
  curves smoothed by the core's exact local quadratic fit (`localQuadraticFit()`, checked against `loess(surface = "direct")`)
  instead of `stats::loess` with its interpolated surface (up to 2 % apart); the default `"loess"` keeps every result. They also
  take `draws = "core"`.
- `python/`: `cacoa.de` and `cacoa.tl.de_per_cell_type(adata, formula, test)`: differential expression per cell type as
  `estimateDEPerCellType(test = "DESeq2.Wald")` builds it (the same pseudobulk counts, gene filter and model matrix with the
  model's contrast; checked to be the identical inputs on the sim fixture), the test delegated to pydeseq2. Against DESeq2 on
  the same inputs: log fold changes within 0.01 for 95 % of the genes, Wald statistics correlated above 0.99, the same call at
  padj < 0.05 for 99.5 % of the genes; pydeseq2's standard errors are 7-10 % larger (its dispersion fit).
- `python/`: `cacoa.density` (the density map: heat-kernel log densities with the own-cell correction, the per-cell test through
  the core's fitter with the moderated "trend" statistic, the scale scan) with `cacoa.tl.density_map(adata, formula, test)`;
  the core gains `lowess()` (Cleveland's lowess as `stats::lowess()`, checked against R) for the prior's trend, and the Python
  fitter binding every option of the core's fitter (the pooled accumulator, the prior, the whole-level units).
- `python/`: `cacoa.graph` (kNN units, heat kernel, kernel strength of a scale, diffusion neighborhoods) and `cacoa.shiftmap`
  (the cluster-free map: the gsd statistic per neighborhood, pooled p-values and permutation FDR, the scale scan with the test of
  the chosen scale) with `cacoa.tl.shift_map(adata, formula, test)`; on R's neighborhoods the scan reproduces R's
  `scanShiftScales()` exactly (core draws and smoother).
- `python/`: `cacoa.noise` (the sampling-noise model: Poisson table, binned curves, the core's smoother) and `cacoa.gsd` (the
  per-cell-type gsd test through the core's stream kernel, with magnitudes, jackknife errors, per-gene z-scores, null bands);
  with `draws = "core"` and `noise.smoother = "core"` R gives the same results (tested on the sim fixture).
- `python/`: `cacoa.shifts` ports the distance model of the cell-type expression shifts (estimator, jackknife, relabelings with
  the core's kernels, family-wise p-values, noise bands); `cacoa.tl.expression_shifts(adata, formula, test)` runs it from an
  AnnData object. With `draws = "core"` and the same seed R and Python give the same p-values (tested on the sim fixture).

## Faster composition with a random baseline, pseudobulk in one pass, reproducible maps; a Python interface (phase 2 and 3 of lm2, 2026-11-28)

- `estimateCellLoadings(random.baseline = TRUE)`: the random-intercept contrast test (`randomInterceptContrast()`) runs in the
  core, with the REML grid re-estimated on every relabeling as before: 411 s to 1 s on a 17-sample cohort; results within 1e-14.
  The former R code stays as `randomInterceptContrastR()` for the tests. The composition fit uses the object's thread count.
- The pseudobulk profiles (`pseudobulkFromCounts()`, used by `cao$...` for matrix and Seurat objects) are summed in one pass over
  the joint count matrix instead of per-sample slices, and the gsd input is built by one compiled transpose-and-subset
  (`transposeCountsSubset()`); identical results, cell-type expression shifts about twice as fast, the covariate screen five times.
- The cluster-free maps are exactly reproducible between runs and thread counts: the neighbour-averaged statistics are gathered in
  unit order in double precision and the per-group sums added in cell order. Map statistics change at the 1e-8 level against the
  previous float32 accumulation; calls are unchanged.
- `python/`: a Python interface to the core (nanobind) with the fitter, the random-intercept contrast, the pseudobulk sums and
  `qnorm`, and a model layer on formulaic that builds the same design matrices as the R package (checked on the phase-0 designs).

## A C++ core without R dependencies; the R package compiles it (phase 1 of lm2, 2026-11-28)

- Layout: the numerical C++ code is the core (`core/`, with CMake and C++ tests); the R package lives in `r/` and compiles the
  core through its Makevars (`remotes::install_github("kharchenkolab/cacoa", ref = "lm2", subdir = "r")`). Results are
  unchanged: every analysis of the phase-0 harness is identical to the previous version except the expression-shift map, whose
  threaded summation varies at the level of 1e-8 relative as before.
- The core carries no Rcpp: sparse matrices are read through a view over the `dgCMatrix` slots (no copy), neighbour lists as
  offset arrays, options and results as plain structs; `R::qnorm` is replaced by the same algorithm (AS 241); the thread pool is
  the core's own (`sccore` and `RcppProgress` left `LinkingTo`). The Rcpp wrappers are in `r/src/bindings.cpp`.
- The global options `cacoa.cpp.pooled`, `cacoa.cpp.smooth`, `cacoa.auto.scale.test`, `cacoa.gsd.symmetric`,
  `cacoa.residuals.within` and `cacoa.residual.scale` are arguments now: `compiled` of `scanCallCounts()`, `pooledScanStep()`,
  `pooledMinPFDR()` and `heatSmooth()`; `auto.scale.test` of `cao$estimateDiffCellDensity()` and
  `cao$estimateClusterFreeExpressionShifts()`; `gsd.symmetric` and `residual.scale` of `clusterFreeExpressionShifts()` (and the
  R6 method); `residuals.within` of `permutationPlan()` (default `TRUE`); `residual.scale` of `testPairwiseEffects()` and
  `expressionShiftsForModel()`. The defaults are the former option defaults.
- Compiled functions not called from R were removed (`clusterFreeZScoreMat`, `estimateClusterFreeExpressionShiftsC`,
  `estimateClusterFreeExpressionShiftsInfo`).
- Licence: MIT.

## Warning for a random intercept tied to the tested variable; reference-relative p-values documented (2026-11-24)

- `estimateDEPerCellType(test = "limma-voom")` with a grouping term `(1 | g)` warns when the tested variable varies within the levels of `g` (e.g. a processing cohort) and `g` is associated with it (association >= 0.3, `covariateAssociation()`), and suggests `g` as a fixed covariate. In null data with 4 cohorts associated with the arm (association 0.5 / 0.8), the random intercept called false genes in 9 % / 31 % of the analyses, the fixed covariate at the nominal rate: `limma::duplicateCorrelation()` shares one within-level correlation across genes, and with few associated levels the arm's estimate draws on differences between levels. Few levels alone did not over-call (4 cohorts without association: 5.7 %), so balanced pairs and several samples per donor give no warning; the message names the level count when it is below 10.
- The help of `lmCoda()`, `plotCodaLoadings()`, `codaLoadingsTable()`, `cao$plotCodaCellTypes()` and `cao$plotCellLoadings()` states that the p-values relative to the reference cell types (`pval.ref`, `padj.ref`, `significance = "reference"`, `center = "reference"`) are not adjusted for the choice of the reference, which is made from the same data: in data without any change, cell types outside it fall below 0.05 in about 13 % of cases. The default test (relative to the geometric mean) is unaffected.

## Composition fitted in the compiled fitter; robust composition fits (2026-11-23)

- `lmCoda()` / `estimateCellLoadings()` fit the composition model on the clr coordinates (one column per cell type) in the compiled fitter (`fit_and_randomize()`), which returns the loadings, their standard errors and the studentized statistics of every randomized data set directly. The separate least-squares routine of the studentized test is no longer used for the composition. Plain fits give the same loadings, standard errors and test statistics as before (randomization within blocks: identical p-values; Freedman-Lane: the compiled fitter applies each permutation in the inverse direction, an equally valid draw).
- Robust composition fits (`robust.method = "huber"` or `"winsor"`) are now tested by their studentized loadings (they kept the raw loading, the statistic that over-calls with covariates), and each cell type's log ratio gets its own robust weights, so the result no longer depends on the ILR basis. In simulations with one sample in which the changed cell type was lost (divided by 10), the changed type was detected in 89-93 % of data sets (plain fit 51 %, previous robust fits 71-75 %), with 5-6 % false calls among unchanged types.
- Cell types observed in fewer than 3 samples, or in fewer than 2 on either side of the contrast, are fitted without robust weights (`settings$robust.skipped`, with a message): down-weighting the few samples that hold such a cell type leaves its pseudocounts, whose log ratio follows the change of the other cell types and gave spurious calls (PF example: a cell type present in one sample, q = 0.02 robust vs 0.99 plain).
- The closed-form path of the compiled fitter (complete responses, no robust weights) builds the permuted designs in parallel and, with fewer column blocks than threads (e.g. the cell types of a composition), splits the randomizations across threads: 1,000 samples, 30 cell types, 9,999 randomizations in 1.2 s on 8 threads instead of 3.1 s, with identical results.
- The null-distribution violin of `plotCellLoadings()` uses the stored null loadings (`contrast$loadings$perm`).
- Robust fits with the moderated statistic: the compiled fitter's general path (robust weights, missing values) applies the label-free variance prior as the closed form does, (RSS + d0 s0^2) / (df + d0), for the observed and every randomized fit. A robust density map (`estimateDiffCellDensity(robust.method = "huber" | "winsor")`, which moderates by default) stopped with "the moderated permutation statistic needs the closed-form path"; it now runs. Without robust weights the general path gives the closed-form values (test).

## Intervals, small counts, sample diagnostics and grouping terms (2026-11)

- One style for intervals in every effect plot: the jackknife 95 % interval as a dark grey error bar, the point coloured by cell type (filled when significant). `plotCellLoadings()` / `plotCodaLoadings()` draw the jackknife interval of the composition loadings by default (from the loadings refitted with each sample left out, `codaLooLoadings()`; `interval = "model"` gives the previous model-based interval, `"none"` none; a fit with a random baseline falls back to the model interval); `plotExpressionShiftMagnitudes()` draws the jackknife interval by default (`show.ci = TRUE`), also for the dispersion effect, where it was missing, and no longer switches between grey and cell-type colours.
- Residuals: `getSampleDistanceMatrix()` / `plotSampleDistances(values = "residual")` remove the whole fixed part of the model, tested variable included, so that a sample map coloured by a variable not in the model (a batch, a technical summary) shows whether it structures what the model leaves; the subtitle's R2 is computed on the residual distances. `plotFitDiagnostics()` and `plotSampleInfluence()` take `color.by` (any column of the sample metadata) and, above 120 samples, draw the samples as dots per cell type with the most extreme ones named (`layout = "auto"`, `"heatmap"`, `"dots"`) instead of a heatmap of stripes.
- `plotShiftDetail()`: with tens of thousands of sample pairs the pair-distance panel draws a random 3,000 of them over the boxes of all pairs (it was a solid blob); above 40 samples its sample map, like `plotSampleDistances()`, draws smaller, partly transparent points (5 at up to 40 samples, about 2 at 260), so that points do not hide each other. Continuous sample variables are colored on one scale (reversed Spectral) in every sample plot.
- Composition: `estimateCellLoadings()` uses 9,999 relabelings by default (or the object option `n.permutations` if larger), instead of the object option (999). Each cell type is tested on its own and the p-values are corrected over the cell types; with 999 relabelings and about 30 cell types a single call needed the smallest attainable p-value. In the composition benchmark (`benchmarks/composition/`, real cohorts with planted changes) 9,999 relabelings raised the recall of the per-type test from 0.42 to 0.59 (OneK1K, one type at a quarter, 10 donors per arm) and from 0.67 to 0.80 (40 donors per arm), the level of propeller and crumblr, with 11 % of the data sets having a false call in both scenarios (propeller and crumblr 13-27 %). An explicit `n.permutations` is used as given.
- Differential expression with a grouping term: `estimateDEPerCellType(test = "limma-voom")` fits a single `(1 | g)` as a random intercept per level of `g` (`limma::duplicateCorrelation()` on the voom weights, voom repeated with the block, generalized least squares in `lmFit()`), as the composition does with `random.baseline = TRUE`, instead of a fixed term with one parameter per level. It also allows a tested variable that takes one value per level (e.g. a condition per donor, several samples per donor), which a fixed term cannot estimate. The within-level correlation per cell type is stored in the attribute `block.correlation` of the result and summarized in a message. DESeq2, edgeR and the rank tests keep the fixed term, and their warning now points to limma-voom.
- Smallest attainable p-value of a design with as many samples of each compared group in every stratum (e.g. 6 against 6; whole levels: 3 batches against 3): the complete exchange of the two labels is then itself one of the relabelings, and a two-sided statistic (shift F, gsd, dispersion, composition loadings and F) takes each value twice. When all relabelings are enumerated the smallest p-value is 2 / (number of relabelings), not 1 / (number); the model report, the design check, the plan (`label.swap`) and the `p.floor` columns now say so (the p-values themselves were already right). The `total` of the expression shifts changes under the exchange and keeps 1 / (number). With a continuous covariate (design rows exchanged within groups) the exchange is not one of labels only, and nothing changes.
- Expression shifts per cell type (gsd): a cell type whose samples allow a single arrangement under the relabeling is reported as not tested (it had p = 1), and the global p-value ignores such cell types (it was `NA`).
- Expression shifts with a comparison at a fixed setting of another factor (`contrast = list(type = "simple", ..., at = list(anc = "p"))`) stopped with "Variable 'anc' not in model terms" when the dispersion formula did not contain that factor; the settings of factors the dispersion design does not contain are dropped. A contrast of coefficient weights (e.g. an interaction coefficient) is refused by the expression shifts with a message (it returned p = 1: such a column never changes under relabeling).
- `estimateCellLoadings()` with a model of several tests reports that the composition is estimated for the first test.
- `checkSensitivity(analysis = "composition")`: an alternative model that uses samples the current model drops (e.g. the model without a covariate that has missing values) was not fitted ("no cell type could be tested"), because only the current model's counts were stored. `estimateCellLoadings()` now also keeps every sample's counts (`cnts.all`), and the alternative models use them.
- The step of a continuous tested variable (`numeric.step`, e.g. per decade) was lost when `estimateDEPerCellType()` refitted the model with the grouping term as a fixed term, and when `excludeSamples()` re-applied the stored model: the DE fold changes were per unit (per year) while every other result was per step. Both now keep the model's step and reference.
- Plots of samples with a continuous tested variable (e.g. age): `plotSampleInfluence()` and `plotFitDiagnostics()` drew one legend entry per value (about 70 ages); the samples are now ordered by the variable and colored on a continuous scale titled by it. With more than 60 samples their names are not printed (they overlapped).
- `plotVolcano()`: fold changes far below the fold-change cutoff (a continuous tested variable, per unit or per numeric step) were drawn on a fixed axis of about ±1.5 with cutoff lines there, so all genes sat on one vertical line; the axis now follows the data, no fold-change lines are drawn, and the most significant genes are labeled.
- `plotCodaSamples()`: small fold changes (per unit of a continuous variable) were printed as "1-fold"; they keep two decimals (e.g. 1.04-fold).
- `plotSensitivity()`: when every model was significant (or none), the legend showed one key with the wrong label ("not significant" for filled points); both keys are now always shown, labeled by meaning.
- `plotSampleDistances()`: samples left out with `excludeSamples()` were still drawn (as points with missing metadata, and the association in the subtitle was "not testable"); only the samples of the current metadata are drawn.
- `plotShiftDetail()` with a continuous tested variable (e.g. age): the dispersion panel put all samples in one box labeled "NA"; it now plots each sample's dispersion against the variable with a linear trend, and the sample map's color bar is titled by the variable.
- Design check and model report: a continuous covariate whose values in one level of the tested variable lie outside the range of the other level(s) is reported (a note from 10 % of that level's samples, a warning from 25 %), e.g. "16 of 37 'Control' samples have 'age' below the range of 'PF' (43-74)". Adjusted for such a covariate, the tested effect for those samples rests on a fitted trend of the covariate beyond the values observed in the other level; the suggestion is to compare with the samples in the common range (`cao$excludeSamples()`). `checkDesign()` reports it for every continuous covariate, the model report (`setModel()`) for those in the model.
- Sensitivity of a result to the covariate set (`cao$checkSensitivity()`, `checkSensitivity()`, `checkCompositionSensitivity()`, `sensitivityFormulas()`): the alternative models were built from the fixed part of the formula, so a grouping term `(1 | g)` was missing from their formulas and labels, the composition alternatives lost it, and a screened grouping variable was proposed as an added covariate ("plus cohort"). The grouping terms are now kept in every alternative model, and a model without each grouping term ("minus (1 | g)") is added, which shows what the result would be if the grouping were ignored.
- Expression shifts per cell type (gsd), all relabelings enumerated: the smallest attainable p-value (`p.floor`) and the number of distinct relabelings (`n.perm.distinct`) were those of the cell type's own relabeling plan. The p-value is counted among the global relabelings, under which a sample present in the cell type takes the design row of the sample it is mapped to, also when that sample lacks the cell type; with samples missing from a cell type the two counts differ (SCC: Fibroblast p 1/384 below a reported floor of 1/320). Both are now counted among the relabelings the p-value is computed from.
- Notes of the cell types' own relabeling plans (e.g. "block permutation with continuous covariate(s) age is not exact") are printed once with the cell types that share them, not once per cell type.
- Analyses on a subset of the samples (a model on fewer samples than the object, e.g. after `excludeSamples()` or with missing covariate values): `estimateCellLoadings()` stopped with "Row counts of design matrix and ILR matrix do not match" and `estimateCellDensity()` with "subscript out of bounds"; both now use the model's samples. `excludeSamples()` removes the stored model with a message when its tested variable has fewer than two levels among the remaining samples (it stopped). `plotCodaSamples()` takes the tested variable from the test for a numeric tested variable (it stopped).
- Distance model, test of a dispersion change (`p.var`) in paired designs with the pairing variable fitted as a factor (`~ condition + patient`, `~ condition + x + patient`): with two samples per patient the two residuals of a patient are mirror images, so both samples have the same residual distance and a patient holding both conditions says nothing about their dispersions; the dispersion contrast then rests on the patients whose condition never changes under relabeling, and its p-value was arbitrary (partly paired null data: 8.0-12.6 % at p <= 0.05 with the design rows exchanged). The test is now not reported in that case (`p.var`, `var`, `total` NA, flag `dispersion-not-identifiable`, a note; `dispersionRandomizable()`); with the pairing variable as a grouping term it is tested as before.
- Model report: the warning that the tested variable is collinear with the other covariates measured its independent variation against its uncentered size, so a variable far from zero (an age) was reported as collinear even with no covariates, and an unbalanced two-level variable looked more collinear than it is. The variation is now measured around the mean, the message gives the share of the variance that is independent of the other covariates, and a note is added when it is below a quarter (warning below 9 %, as before).
- Cluster-free maps with `scale = "auto"` (expression shifts and density): the scale with the most called cells is reported, so the map had calls whenever any of the three scales had them. In paired data without any effect the expression-shift map called cells in 24-30 % of data sets (about 10 % at each single scale); in unpaired data and in the density map the scales err together and the rate was at 10 %. The choice is now tested by relabeling: the number of cells called at the chosen scale is compared with the same number for every relabeled data set (each put through all scales and the same rule; `scanCallCounts()`, `autoScaleTest()`), and the adjusted p of a cell is not below the p-value of that comparison (`scales$auto`). The gsd statistic now standardizes over the observed and the relabeled data sets alike (before, the observed value was standardized by the relabeled ones, and each relabeled value by a set that included itself, which made the observed data set slightly more extreme; `options(cacoa.gsd.symmetric = FALSE)` restores it). 400 paired data sets without an effect: calls in 10.0 % with both changes, 13.8 % with the test only, 30.2 % before. The cell-type gsd test moved by at most one percentage point in the designs examined. Of the 44 data sets with a label effect (in all cells or in one cell type) that had calls, one lost them. `options(cacoa.auto.scale.test = FALSE)` switches the test off.
- Distance model of expression shifts under the exchange of residuals: its shift F had a milder form of the loss described in the next entry (paired data: 59 % of cell types detected against 70 % when the rows of the design are exchanged; MS batches 35 % against 50 %), for the same reason: the kernel's F of a relabeled data set is right on average over the relabelings only. `flShiftF()` computes the F of every relabeling on the scale of the observed one (contrast variance and residual degrees of freedom of that relabeling, residuals independent of the relabeled contrast estimate); paired data 64 %, MS batches 47 %, without a tested effect 0.4-6.4 % of cell types at p <= 0.05 in the eight designs examined (before: 0.0-4.9 %). The shift, the dispersion statistics and the null bands are unchanged. The scale is set for both tests of expression shifts by `options(cacoa.residual.scale = "independent" | "relabeling" | "average")`. The weighted and robust fits, the tests of a whole factor and the covariate screen keep the average factor.
- Expression shifts (gsd) under the exchange of residuals (a continuous covariate in the model without a grouping term, e.g. `~ condition + age + batch`): the test had lost most of its sensitivity (paired data, 26 % reduction in a tenth of the genes: 31 % of cell types detected against 64 % when the rows of the design are exchanged; MS batches, 39 % reduction: 15 % against 37 %). Cause: the exchanged residuals are projections of the data, so the variance of the relabeled contrast estimate and the expected residual sum of squares differ between relabelings, by factors common to all genes. They were corrected by one average factor; what remained explained 87-98 % of the spread of the relabeled statistics and widened the reference distribution of a statistic that sums over thousands of genes four- to five-fold. Both quantities are now taken from the noise model for every relabeling and gene, and the residuals of the relabeled fit are made independent of the relabeled contrast estimate (kernel `test_genes_lm()`, `fl_norm = 3`). The observed statistic is unchanged, and so is the test wherever nothing is lost to the projection (a fitted factor alone). Without a tested effect 1.3-4.7 % of cell types have p <= 0.05 in the seven designs examined; the paired example is detected in 50 %, the MS example in 27 %. `options(cacoa.residual.scale = "relabeling")` omits the last step: more sensitive (66 % and 44 %) but 3.2-8.0 % without an effect, above 5 % where much of the residual space is lost (covariate related to the tested variable, several covariates, small batches); `"average"` restores the single factor, and stays the default when residuals leave the levels of a fitted factor (`options(cacoa.residuals.within = FALSE)`).
- Expression shifts: the standard error behind the interval of a shift was the delete-one jackknife, which is about 1.5 times too large when the shift is absent or weak (the shift is a squared distance; the jackknife counts the second-order part of its variance twice), so that significant cell types were drawn with intervals covering zero. The second-order part is now counted once: `se^2 = (jackknife^2 + v1) / 2`, with `v1` the first-order variance estimated from the residuals of the fit (`squaredDistanceLinearVar()`, `correctedJackknifeSE()`; distance model and per-gene magnitudes). In simulations with 4-10 samples per group the nominal 95 % interval covers 90-98 % (plain jackknife 96-100 %). The leave-one-sample-out range is unchanged; the plain jackknife error is kept as `influence$se.jackknife`.
- Composition loadings carry model-based standard errors and confidence intervals (least squares on the log ratios; `contrast$loadings$se`, `se.ref`, `df`). `plotCodaLoadings(interval = TRUE)` draws them; `min.effect` marks a fold change by dotted lines; `codaLoadingsTable(res, min.effect)` returns loadings, fold changes, intervals, p-values, whether the interval lies beyond the fold change, the number of cells behind each loading and its dependence on the pseudocount. The test remains the permutation test.
- Pseudocount of the composition model: default 0.5 cells in a sample of median size, scaled with the sample's cell number (`zero.pseudocount = 0.5`, `scale.pseudocount = TRUE`; previously 0.1 cells in every sample). In simulations from the example cohorts the loadings of rare cell types were overstated by 0.2-0.4 log2 at 0.1 and least biased at 0.25-0.5; significance was not affected by the choice. Each result records how far every loading moves when the pseudocount is halved or doubled (`pseudocount.shift`, in standard errors).
- `plotCodaSamples()` / `cao$plotCodaSamples()`: per cell type the samples' proportions by level of the tested variable, the fitted proportions with their intervals, samples without the cell type as open points, and the samples that carry the result named (omission changes the loading by more than one standard error, or residual beyond 3); `pair.by` joins samples of the same patient. `codaSampleDiagnostics()` returns the underlying table (residuals, exact leave-one-out influence).
- `cao$plotFitDiagnostics(analysis)`: one layout for the fit diagnostics of the composition, the expression shifts and the density map: samples by cell types, left the distance of each sample from the model's fit, right the change of the effect when the sample is left out (`plotSampleHeatmap()`, `shiftSampleResiduals()`).
- `cao$excludeSamples(samples)`: leaves samples out of every analysis run afterwards (their cells become unassigned, the model is rebuilt); `cao$excludeSamples(NULL)` restores them. Nothing is excluded automatically.
- Composition test with covariates: the cell types were tested by the unstudentized loading, which is not a valid statistic under residual permutation when the model has covariates (with a patient effect in SCC-like cohorts, 17 samples and 11 parameters, 21 % of unchanged cell types had p < 0.05 and 43 % of null cohorts a false call; the global test rejected in 57 %). They are now tested by the studentized loading recomputed on every relabeled data set (`contrastPermutationTest()`; 4 % in the same simulations), the global test is the sum of the squared t statistics, and the null band of the loadings plot, the reference block and the contrast tree use the relabeled t statistics at the observed standard errors. Models without covariates are unaffected in validity; their p-values change slightly. `settings$per.celltype.statistic` and `contrast$global$statistic` record what was used.
- Density map with discrete covariates: `estimateDiffCellDensity(perm.method = "auto")` (new default) takes the relabeling scheme of the model's test: sample labels are relabeled within the levels of discrete covariates and grouping variables when every adjusting covariate is discrete, and residual permutation is used only with continuous covariates. Residual permutation across all samples with a covariate of many levels (a patient term) is not valid for the density map: on data sets without a label effect (cells of each sample split into two pseudo-samples, the sample as covariate) it called cells at 10 % FDR in 67-78 % of the data sets, relabeling within the levels in 0-5 %.
- Seurat objects: the counts and the normalized values are read through `seuratAssayData()`, which names the layer by the argument the installed SeuratObject understands (`layer` from version 5, `slot` before). `GetAssayData(layer = "counts")` on SeuratObject 4 ignores `layer` with a warning and returns the normalized values, so every analysis that reads counts (expression shifts by gsd and by the distance model, cluster-free expression shifts, differential expression per cell type) was computed from log-normalized values on such installations: in `extractJointCountMatrix()` since the Seurat 5 compatibility change of 2025-08, and in `extractRawCountMatrices()` in the development version of 2026-11 (before that, `object[[assay]]$counts` failed for the classic assay class). A counts layer that is empty is an error, and one with values that are not whole numbers gives a warning (`tests/testthat/test-seurat-access.R`).
- Grouping term with a tested variable that is constant within its levels (a condition per donor, several samples per donor): `~ condition + (1 | donor)` is now tested by every relabeling-based analysis (it was an error). The levels of the grouping variable that hold one value of the tested variable are exchanged as wholes: among levels with the same make-up (the same number of samples in every cell of the model's other discrete covariates) the j-th sample of a level takes the design row of the j-th sample of another, so that the label and every covariate move with the level and the levels are the units of the test (`permutationPlan(whole.levels = TRUE)`, `wholeUnitCells()`; `plan$unit`, `plan$slot`). Levels that hold both values are relabeled within, as before; a level with a make-up of its own keeps its value. For samples absent from a cell type or a neighborhood the levels are regrouped by the make-up of their present samples (`inducePermutation(plan = )`, `induced_perm()` in the compiled fitter, which takes `perm_units` / `perm_slots`), and a level never receives the rows of two levels. Consequences: with one sample per level a grouping term changes nothing; in partly paired designs (SCC: paired patients and patients with one sample) the levels with one value are no longer fixed when levels of the same make-up hold different values; one grouping variable only. When nothing can be exchanged the analyses stop with a message that says so. `estimateDEPerCellType()` (p-values from the model) cannot use this and stops for such a design. In a simulation with a donor effect (two samples per donor, no effect of the condition) relabeling single samples gave 15-16 % of p <= 0.05, the exchange of whole donors 3-4 % (`tests/testthat/test-whole-levels.R`).
- Exchange of residuals (Freedman-Lane) with discrete covariates in the model: the residuals are exchanged within the levels of the discrete covariates (and of `block.vars`), as the tested variable is when it is exchanged; previously they were exchanged among all samples. The rule for every test is now: discrete covariates and grouping terms define the cells within which the exchange happens; a continuous covariate decides that residuals are exchanged (without a grouping term) or that the tested variable and the covariate are exchanged together (with one). For `~ tested + x + pair` (a fitted factor with a level per pair of samples) the exchange among all samples was valid but found an added expression difference in 16 % of the cell-type tests, against 31 % within the pairs (gsd; distance model 15 % against 59 %), with 1.6-2.8 % false positives either way. `permutationPlan(residuals.within = FALSE)` or `options(cacoa.residuals.within = FALSE)` gives the former behavior, for models whose levels are too small to leave enough relabelings (`tests/testthat/test-residual-strata.R`).
- Differential expression with DESeq2 (`estimateDEPerCellType(test = "DESeq2.Wald")`, the default, and `"DESeq2.LRT"`): the dispersions were estimated with the design `~ 1` and the model matrix was passed to the test only (`estimateDEForTypeDESeq()`, since the model-object change of 2025-12), so that the differences explained by the model (the tested variable, covariates, a patient factor) were counted as dispersion. The dispersions are now estimated with the model matrix, which makes the result identical to `DESeq2::DESeq()` with the same design (`tests/testthat/test-de-deseq.R`). On the MS example (9 control and 12 MS samples, 14 cell types, `~ diagnosis`) the number of genes at 5 % FDR goes from 130 to 1,391; on SCC (`~ condition`) from 3,765 to 15,548. On data without a label effect (ALZ, 6 against 6 samples) the corrected test has a gene at 5 % FDR in 13 % of the cell-type analyses (0 % before, when it had almost no power), comparable to edgeR (20 %) and limma-voom (11 %); with a fitted pair factor 0.8 %.
- Distance model of expression shifts under the exchange of residuals: the relabeled Gower matrix is built from residuals multiplied by sqrt(kappa) (`flKappa()`, `flGowerParts(kappa)`), so that the unstudentized shift, the total and the null bands of the relabeled data sets are on the scale of the observed ones; the pseudo-F of the shift is a ratio and does not change.
- `gsdShiftsPerCellType(return.profiles = TRUE)` returns the per-cell-type profiles the gsd test is computed from (for evaluations of the statistic outside the compiled kernel).
- p-values when all distinct relabelings are enumerated (small designs, e.g. 128 relabelings within 7 patient pairs): the per-column fitter and the composition test counted the observed labeling twice, `(k + 1) / (B + 1)`, although it is one of the enumerated relabelings. They now use `k / B`, as expression shifts and the shift map already did (`relabelingPValue()`); the smallest attainable p-value is halved (SCC composition, relabeling within patients: 6 cell types at 5 % FDR instead of none).
- One relabeling rule for all tests. The composition (`estimateCellLoadings()`) and cluster-free differential expression (`estimateClusterFreeDE()`) take their relabeling scheme from the model's test (`perm.method = "auto"`, the new default), as expression shifts, the shift map and the density map do: the tested variable is exchanged within the levels of discrete covariates and grouping terms; residuals are exchanged when the model has a continuous covariate. Both previously exchanged residuals among all samples for every model.
- Grouping term in the composition: `(1 | g)` now only restricts the relabeling to within the levels of `g`, as in every other test. The random baseline per level is an option, `estimateCellLoadings(random.baseline = TRUE)` (previously fitted whenever the formula had a grouping term). A design in which every level of `g` has one value of the tested variable is an error for every test unless the random baseline is requested.
- Exchange of residuals (Freedman-Lane), per-column fitter (density map, cluster-free differential expression, composition): the full model, nuisance terms included, is now fitted to every relabeled data set. Previously the exchanged residuals were regressed on the residualized tested column only, which made the t statistic of the relabeled data sets too small when the model without the tested variable had many parameters relative to samples (a covariate with a level per patient: 21-25 % false positives at a nominal 5 % in the composition coordinates, cells called in 49-80 % of null data sets by the density map; 4-6 % after the change).
- Exchange of residuals, scale: the residuals of the model without the tested variable are smaller than the errors. They are multiplied by sqrt(kappa), kappa = the variance of the observed over the mean variance of the relabeled contrast estimate, computed from the design and the relabelings (1 when the exchange stays within the levels of the fitted terms, about n / (n - q) for a free exchange with q parameters). This matters for statistics with a part that is not recomputed from the relabeled data: the moderated t of the density map, the noise-model variance of gsd (expression shifts with a patient covariate under residual exchange: 21-31 % false positives before), an unstudentized loading (17-18 % before). In the gsd kernel the model variance of the relabeled data sets is divided by kappa.
- `contrastPermutationTest(scheme = "block")`: the composition's t test exchanges the rows of the design when the model's scheme is the exchange of the tested variable (it exchanged residuals for either scheme).
- Default relabeling scheme with a continuous covariate and a grouping term (`~ tested + x + (1 | g)`): the rows of the design are exchanged within the levels of `g` (scheme `block`); previously residuals were exchanged within the levels. With groups that are not fitted, the covariate's coefficient in the model without the tested variable is fitted partly to the group baselines, and the exchanged residuals are not comparable with the observed ones (up to 10-11 % false positives at a nominal 5 % for expression shifts, composition and the density map; 4-7 % with the exchange of rows). A model with a continuous covariate and no grouping term keeps the exchange of residuals. Forcing `permutation = "freedman-lane"` on such a model adds a note.
- Model report (`setModel()`, `print()` of the model): the grouping terms, how many samples can change their value under relabeling and the smallest attainable p-value are printed with each test. A grouping variable with levels that hold one value of the tested variable gives a note with the number of samples that inform the test. A tested variable with one value in every level gives a warning from `setModel()` and an error from every analysis (the composition with `random.baseline = TRUE` excepted). The same variable as a covariate and as a grouping term is an error.
- `estimateDEPerCellType()` with a grouping term: DESeq2, edgeR and limma take their p-values from the model and cannot use a grouping term; it is fitted as a fixed term with a warning, and covariates that are constant within its levels are dropped and named in the warning (`groupingAsFixedFormula()`).
- `estimateDiffCellDensity()` tests with the current model, as every other analysis (it used the model stored with the density estimate); a message says so when the two differ.
- Grouping terms in the model formula: `~ condition + (1 | patient)`. The term is taken out of the fixed formula; where the tested variable varies within the levels of the grouping variable, sample labels are relabeled within those levels in every analysis (as `block.vars`). The composition model in addition fits a random intercept per level (variance ratio by restricted maximum likelihood per cell type, generalized least squares) and tests the loadings against relabeled data sets on which the whole fit, including the variance ratio, is repeated (`randomInterceptContrast()`); this also covers designs in which the tested variable takes one value per level (several samples per donor), which the other analyses do not yet test. Simulated type I error 3-6 % at a nominal 5 % for paired, partly confounded and between-group designs, with more power than a fixed effect or relabeling within levels alone.

## Composition

- Contrast tree of the compositional result (`cao$plotContrastTree()`, `contrastTree()`, `plotContrastTree()`): a sequential binary partition of the cell types that explains the contrast's compositional shift with the fewest balances, built from the contrast's clr loadings and their permutation null without refitting anything. The contrast's effect on a balance is the difference of the mean loadings of its two sides (times `sqrt(n1 n2 / (n1 + n2))`), and over the `D - 1` balances of any such tree the squared effects add up to the contrast's variance explained in ILR space, so the tree is built top-down by the split with the largest effect (a contiguous split of the loadings in sorted order; `split = "evidence"` takes the largest effect over its null sd). Each node reports the log2 ratio of the geometric-mean proportions of its sides between the contrast's endpoints, an exact permutation p-value (the same relabelings as the per-cell-type test, covariates respected), BH over the nodes, and the share of the shift it explains. The plot shows the tree with the node labels, the samples' own ratios at the significant nodes (adjusted to the endpoints' covariate values; medians and quartiles per side of the contrast) and the reference-centered loadings under the leaves. `lmCoda()` stores the tree (`tree`). The former score-based tree (`constructTreeScore()`, `plotContrastTreeScore()`, `getCodaContrastScore()`) is gone; `cao$plotCodaContrastTree()` now draws the new tree.
- Reference cell types for the presentation of the loadings (`ref.method = "block"`, the default of `estimateCellLoadings()` / `lmCoda()`; `referenceBlock()`): the largest set of cell types whose proportions do not change relative to each other, found by merging cell types whose loading differences are not distinguishable from their permutation null (pairwise tests on the same relabelings, merged while p >= `ref.block.thresh = 0.05`; among blocks within a factor of two of the largest, which the composition cannot tell apart, the one closest to the center of the composition). The previous rule (cell types with the weakest evidence of a change relative to the geometric mean, p > 0.3, one to three of them; `ref.method = "pvalue"`) centered the loadings on cell types near the clr center and could leave unchanged cell types looking changed: with one cell type doubled and five unchanged, it picked the one unchanged type that happened to sit at the center and four of the unchanged types kept adjusted p < 0.05; the block rule finds the five. Each cell type also gets a p-value relative to the reference (`per_cell$pval.ref`, `padj.ref`: the change `l_c - mean(l over the reference)` against its permutation null), available in the plots as `significance = "reference"`; the filled points and stars of every plot use the primary, reference-free test (relative to the geometric mean; `pval` / `padj`) by default, since the reference is chosen from the data and can change with the relabelings drawn.
- `plotCellLoadings()` / `plotCodaLoadings()`: the axis is log2 (it was the natural log while the tree and bar plots were log2), `center = "reference"` (default) or `"none"` (the loadings as they are, zero = the geometric mean of all cell types), with the other frame's zero marked by a dashed line (the geometric mean on the reference-centered axis, the reference block on the other), and `cao$plotCellLoadings(center = "both")` draws the two side by side; the band is the null of the test behind the points placed on the same axis.
- Predicted endpoint compositions come with intervals (`lmCoda(ci.level = 0.95)`: `predicted$baseline.lo` / `.hi`, `target.lo` / `.hi`, from the ILR fit: the fitted endpoint coordinates with their covariance, multivariate t draws mapped to proportions), drawn as error bars by `plotCodaCellTypes(value = "predicted", show.ci = TRUE)`; the fold-change caption line is gone.
- `cao$plotCodaCellTypes()` (predicted baseline / target proportions, reference-centered effects, volcano), `cao$plotCodaGlobal()` and `cao$plotCodaHeatmap()` refused every `lmCoda()` result (they tested for a `coefficients` element that `lmCoda()` does not return); fixed. The stars of every `plotCodaCellTypes()` view and the filled points of `plotCellLoadings()` are the same test (the primary one, relative to the geometric mean; `significance = "reference"` for the test relative to the reference cell types), and the predicted-proportion plot states the offset between a proportion's fold change and the loading: the change of the geometric mean of the proportions, the same for every cell type (MS +0.78 log2: the loss of the neurons raises every other share by 1.7x, so an oligodendrocyte loading of +0.6 relative to the glial block appears as a 3.3x proportion).

## Sensitivity

- `cao$checkSensitivity(analysis = "composition")` (`checkCompositionSensitivity()`): the compositional contrast refitted under the alternative covariate sets of the expression-shift sensitivity, with the loadings (log2, relative to the geometric mean) and their permutation tests; the same verdicts per cell type, stored as "composition.sensitivity" and plotted by `cao$plotSensitivity(analysis = "composition")`.
- `checkSensitivity(jackknife = TRUE)` refits every alternative model with each sample left out (both analyses), which gives each estimate its jackknife standard error and leave-one-out range; `plotSensitivity(interval = "jackknife")` (default) draws the 95 % jackknife interval and the leave-one-out range (thin line) for every model that has them, `interval = "none"` the points only. `lmCoda()` results record their `settings`.

## Statistics

- The moderated permutation statistic fits its scaled-F prior itself (`fitFPrior()`: the moments of the log variances, a lowess trend on the column mean), so the trended moderation of the kernel-density map no longer needs limma and no longer disappears silently when limma is absent. The estimated prior degrees of freedom are capped (`estimateDiffCellDensity(moderate.d0.max = 4)`; `performLMPermutations(moderate.d0.max)`, no cap by default there): on the PF cohort the fit returns an infinite prior df, which replaced every cell's own variance by the trend and cost the cells with a real difference a fifth of their statistic (kNN units: 964 cells at FDR 10 % uncapped, 3,301 with the cap, 3,510 unmoderated).

## Cluster-free analyses

- One `scale` argument sets the neighbourhoods of both cluster-free maps (`estimateDiffCellDensity(scale)`, `estimateClusterFreeExpressionShifts(scale)`): diffusion neighbourhoods on the cell graph whose width is the share of the cells a typical neighbourhood covers (the kernel strength solved per graph, `solveKernelBeta()`; for the shift map a neighborhood is the scale's number of cells that its centre's heat reaches most, `diffusionNeighbourhoodLists()`: the centres are cells in no neighborhood yet whose own kernel reaches at least `min.reach` of the scale's cells, only their kernels are computed, and afterwards every cell joins, up to `cover` neighborhoods, the centres reaching it with at least half their boundary weight (the kernel is symmetric), a cell in no neighborhood the centre reaching it most, so that the weakly connected cells (whose kernel stays near themselves) are tested in their neighbors' neighborhoods; every neighborhood is at least the kNN unit size `k`, so that it holds enough cells per sample to be tested). `scale = "auto"` (the default) runs the scale scan over `auto.scales` (1, 3 and 5 % of the cells for both maps; for the shift map 10 % as the coarsest scale is ruled out because its scale-sized neighbourhoods take in the halo around a changed population and call it: on the benchmark the false share at q < 0.1 rose to 0.12 on small changed populations against 0.006 with 5 %, at the same recall; the density map, whose kernel neighborhoods are soft, had 1, 3 and 10 % until 2026-10-29: on the 480 figure sets 1/3/5 costs it 0.007 ranking recall (MS 0.732 vs 0.744, PF 0.415 vs 0.423, SCC 0.306 vs 0.308) and 0.012 recall at q < 0.1 while lowering PF's false share at q < 0.1 from 0.052 to 0.016, and one shared set was preferred) and reports the single scale whose own map calls the most cells (the finest of the scales calling nearly all cells when there are such), so that the q-values and effects of the map belong to one scale; a single value tests that scale; several values report the scan itself (`scanDensityScales()`, `scanShiftScales()`): every scale under the same relabelings, a cell's statistic its smallest p over the scales, its q-value the pooled permutation false discovery rate of that statistic (calibrated against the same quantity under every relabeling; no Bonferroni factor), the reported effect the finest scale's (`effect.scale`). Each scale's own map is kept (`scales`). `scale = NULL` keeps the kNN units. The density map's two-map union rule (`broad`, `combineDensityMaps()`) is gone, replaced by the scan.
- `clusterFreeExpressionShifts(centres)` tests the neighbourhoods of given centres (each scattered to its cells); the transform scale of the normalized profiles is `profile.scale` (was `scale`).
- `heatSmooth()` applies the Chebyshev recurrence to blocks of columns in parallel (`n.cores`), which the kernel strength search, the per-sample densities and the neighborhood construction all go through.
- The density map counts each cell as one cell of its diffusion neighborhood (`ownCellDensity()`, used by `heatLogDensity()` and `estimateCellDensity(smoothing = "heat")`): at a cell the per-sample densities are the heat arriving from each sample's cells, rescaled to the effective number of cells it represents, plus one cell of the cell's own sample. On the unweighted kNN graphs of the benchmark this is the map as before (the cell's own heat is one cell's share there). On a Conos graph the degree is the number of mutual matches, small for the cells of a population that is abundant in its own sample, and such a cell keeps most of its heat at one global strength; counted at the kernel's weight, its own sample stood alone at the cell whatever the labels, while the heat that did arrive carried the composition of the neighborhood it is matched to. With the change the poorly matched cells are tested through that neighborhood: on the benchmark's MS depletion sets the recall at q < 0.1 in the three most poorly matched degree deciles rises from 0.37 / 0.50 / 0.58 to 0.63 / 0.67 / 0.69 (a Harmony kNN graph of the same cells: 0.70 / 0.68 / 0.67), the false share, the null sets and the 200-relabeling calibration on the Conos graphs are unchanged, and no cost is added (the kernel's diagonal and the arriving heat's effective size come from the probe vectors of the strength search, `kernelEffectiveSize()`). Two limits remain: the effect at a poorly matched cell is that of the neighborhood it borrows, and per-type sums of the map's densities are not composition estimates (the composition tests are).
- The kNN neighborhood of the cell graph (`scale = NULL`; `estimateCellDensity(smoothing = "knn")`, `estimateClusterFreeExpressionShifts(k)`), sized by `defaultNeighbourhoodSize()`, remains available and is the smallest neighborhood of the shift map's diffusion neighborhoods; the heat kernel with its width set in cells remains available for the density (`smoothing = "heat"`, `target.size`).
- Both maps average the per-cell statistic over the cell and its graph neighbours under every relabeling (`post = "averaged"`, the default; `"inherit"` and `"none"` as options) and adjust across cells with the pooled permutation false-discovery rate of the standardized (shifts) or studentized (density) statistic; `pooled.statistic` switches between the two.
- Unadjusted z-scores are the signed tail z of the pooled permutation p-value (`pooled` / `z.pooled`), adjusted z-scores the same transform of the q-values; `plotDiffCellDensity(what = "effect")` shows the effect.
- The density map's message now counts the cells at FDR 10 % (`q < 0.1`); it counted the cells with |adjusted z| >= 1.28, which for this two-sided map is FDR 20 % (the one-sided shift map's 1.28 is FDR 10 %).
- `plotDiffCellDensity(outline = TRUE)` and `plotClusterFreeExpressionShifts(outline = TRUE)` draw a thin outline around the regions where the significant cells are (`significanceContours()`: the local fraction of cells with adjusted p below `outline.alpha` among all cells, from two-dimensional kernel densities on the embedding, contoured where it reaches `outline.level`, 0.5 by default; specks are dropped), so that the significant regions can be read whatever the colour scale shows.
- `plotClusterFreeExpressionShifts(z.floor = qnorm(0.99))`: the colour range of the z-score panels reaches at least 2.33, so that the colours saturate only beyond p = 0.01 (it reached 1.96 on the adjusted and the data's own quantile on the unadjusted panel, and a map whose z-scores barely reach significance looked uniformly saturated).
- The per-cell kernels run in C++ with one shared accumulator (no permutations x cells matrix in memory), a closed-form fitter for the default density case and a two-group closed form for the permuted shift statistic.
- `cao$checkNeighbourhoods()` reports unit sizes, cells per sample per unit and purity against the annotation for a neighbourhood size.
- The expression-shift map uses normalized, noise-weighted neighbourhood profiles by default (`profile = "normalized"`): per unit and sample, summed counts over the summed full library sizes, log10(scale p + 1) with `scale` the median library size, genes weighted by 1 / (sampling variance + between-sample floor) from a label-free noise model (`fitShiftNoiseCurves()`), and `dist = "cor"` now centres genes across the unit's samples (`"euclidean"` as an alternative). The previous raw mean-count profiles remain available as `profile = "raw"`.
- The expression-shift map tests each neighbourhood with a per-gene statistic by default (`statistic = "gsd"`): per gene the contrast estimate over its variance (the noise model's prediction moderated towards the residual variance of each relabeled fit), combined over genes adaptively (the maximum over gamma = 1, 2, 4, 8 and the max of the standardized log sum of |z|^gamma). It handles any single-df contrast (two groups, numeric variables, covariates; block relabeling or Freedman-Lane). Genes are chosen per neighbourhood (`neighbourhood.gene.frac`, default: detected in 5 % of the neighbourhood's cells, from the genes detected in 1 % of all cells), and only the neighbourhoods of a subset of cells are tested (`centres.per.cell`, default about 2 centres among each cell's graph neighbours; each cell averages the tested neighbourhoods that contain it, and the per-cell test stays exact), and cells are called by BH on the pooled p. `robust = "winsor"` winsorizes each gene's values within the neighbourhood (label-free). The sample-distance pseudo-F remains available as `statistic = "distance"` with its previous defaults.
- Cell-type expression shifts (`estimateExpressionShiftMagnitudes()`) test the shift with the per-gene statistic gsd by default (`statistic = "gsd"`, also `gsdShiftsPerCellType()`): each cell type tested as one group of cells with the statistic of the cluster-free map; exact permutation p (relabelings enumerated when there are fewer than `n.permutations`, each type reporting its own number of distinct relabelings and p floor), BH and max-statistic across types; per-gene changes and z-scores per cell type in `genes`. At least 5 cells per sample and 2 samples per compared level by default; the per-gene variance is moderated towards the model variance with `gsd.d0 = 3` prior degrees of freedom (was 10: broad weak changes lost power, e.g. SCC 1,000 genes at 1.23x 0.35 -> 0.50 at p < 0.05, calibration unchanged); the cluster-free map uses the same default (neutral on its benchmark: recall 0.81 / 0.46 with either, calibration unchanged). `gsd.d0` is an argument of both methods. The effect sizes come from the pairwise distance model on the samples with at least `min.cells.magnitude` (10) cells (profiles of fewer cells are dominated by sampling noise, which shrinks the cosine shift: with 5 cells, MS EN-PYR 0.22 -> 0.08; a type tested by gsd without enough such samples is reported and plotted without a magnitude): the normalized shift (distance between the condition means over the within-group dispersions), the dispersion change `var` (log2 ratio of the dispersions, tested by the distance model) and `total`, with jackknife errors and influence; the distance test's own shift p-value is kept (`p.shift.distance`). `statistic = "distance"` gives the previous distance-only results. With too few expressed genes for the gsd noise model the distance test is used, with a warning.
- Expression shifts are estimated for contrasts (two levels, a combination of levels, a numeric variable, with covariates); whole-factor tests of the model (used by DE, composition and the covariate screen) are skipped, and requested alone they are an error.
- The dispersion design of the distance model includes a per-sample 1 / (number of cells) term (`cell.number.adjust = TRUE`): the dispersion change is taken at equal cell numbers. Without it a condition with fewer cells per sample appeared more dispersed (null data with one condition's cells thinned to 30 %: false positives of `var` 7.8 % -> 14.9 % on MS; in simulation 73 % without and 8 % with the term).
- The dispersion change is tested with a studentized statistic (the change over its standard error from the dispersion fit, `var.t` in the permutation statistics): its precision depends on how strongly cell numbers and the tested variable are correlated, which differs between the observed labels and a relabeling. In simulation with one condition having about 3x fewer cells: false positives of `var` 4 % (68 % without the cell-number term).
- Printed and plotted p-values just below the significance level are shown with one more digit (0.0497, not 0.05), and the printed count of significant cell types uses the unrounded values (it could disagree with the fill of the plot and with the progress message).
- The results record how strongly the cell numbers are tied to the contrast (`cell.assoc`, |correlation| of log cells with the per-sample contrast weights) and flag `cells-tied-to-contrast` above 0.5; the dispersion plot marks such cell types. Null checks (MS, one condition's cells thinned to 30 %): the `var` test is calibrated where the association is below 0.3 (5 %), mildly liberal at 0.3-0.5 (9 %) and anticonservative above 0.5 (18 %).
- `plotExpressionShiftGenes()`: the genes with the largest per-gene z-scores of the shift test in the significant cell types (genes changed at gene-level FDR `gene.fdr` as dots sized by |z| and coloured by the log2 fold change, the others as small grey dots).
- `plotCellLoadings()` / `plotCodaLoadings()` follow the style of the shift plot: ordered by the loading (`ordering = "loading"`, the default), the permutation null as a grey 95 % band, filled points when significant, adjusted p-values at the right, reference cell types marked "(ref)" (the -log10 p panel and the caption are gone).
- `plotClusterFreeExpressionShifts()`: the maps keep the aspect ratio of the embedding, legends below; `ncol` sets the layout.
- Under relabeling, the columns of the dispersion design that are properties of the sample (nuisance covariates of `dispersion.formula`, the cell-number term) stay with the sample; only the columns involving the tested variable are relabeled (C++ kernels and the R reference).
- Each cell type's results carry the 2.5-97.5 % range of the normalized shift and of the dispersion change over relabelings (`null.shift.lo/hi`, `null.var.lo/hi`; the half of the relabelings least associated with the tested contrast, so that a real effect does not leak into the band).
- `plotExpressionShiftMagnitudes(effect = c("shift", "var"))`: one row per cell type ordered by the size of the effect, cell-type colours, filled when significant (the shift by gsd), the relabeling band (`show.null`), adjusted p-values at the right (`show.pvalues`); optional jackknife intervals (`show.ci`) and a margin with the number of genes changed at a gene-level FDR (`show.genes`, `gene.fdr`; power-dependent, a cross-check). `checkSensitivity()` and `plotShiftDetail()` work on gsd results (distance-model estimates).
- Gene filters count a gene as detected in a cell when its count is above 0. The per-cell-type DE filter (`getPerCellTypeGeneFilter()`, `min.cell.frac`) and the gene list of the cluster-based expression shifts (`pseudobulkPerCellType()`, `min.gene.frac`) required a count above 1, so genes detected mostly as single UMIs were dropped (about a third to half of the genes of the shift gene list on the example datasets). Gene universes, DE results, shift magnitudes and their tests change accordingly.
- Cluster-based expression shifts use the same profiles as the cluster-free map: pseudobulk counts normalized by the full library sizes of the (cell type, sample) cells, `log10(scale * count / N + 1)` with `scale` the median per-cell library size (`pseudobulkPerCellType(normalization = "library")`); the previous normalization by the total over the selected genes is `normalization = "selected"`.
- `-fno-math-errno` in `PKG_CXXFLAGS` (math functions need not set `errno`; results unchanged) lets the per-gene loops vectorize.

## One gene set per cell type and per neighborhood

- Every per-unit analysis now uses one rule: a cell type (or, in the cluster-free maps, a neighborhood) is analyzed on the genes of the common list detected in at least 5 % of its cells (pooled over the samples). Previously the cell-type gsd test used this rule while the distance model behind the shift magnitudes, the covariate screen, the variance partition and the sample maps used the common list for every cell type, and the cluster-free distance map used the 3,000 most expressed genes. The magnitudes change by a few percent (their ranking across cell types and the distance test's power are unchanged on the benchmark sets); the cluster-free distance map gains region-specific changes (outside the global top genes) and loses some recall on cell-type-wide ones.
- New option `type.gene.frac` (default 0.05; `cao$setOptions()`), also an argument of `estimateExpressionShiftMagnitudes()` (`neighbourhood.gene.frac` there is its earlier name). `typeGeneSets()` returns the per-type gene sets; `pseudobulkPerCellType()` returns the per-type detection fractions (`det.frac`); the per-type distance matrices carry their gene count (`attr(D, "n.genes")`).
- `estimateClusterFreeExpressionShifts(statistic = "distance")`: `neighbourhood.gene.frac` now applies to the distance map too, and `n.top.genes` defaults to `NULL` (no restriction); `n.top.genes = 3000, neighbourhood.gene.frac = 0` gives the previous gene set.
- GSEA (`estimateOntology(type = "GSEA")`) no longer fails intermittently with "database disk image is malformed" when run on several cores: the organism is read from the annotation database once, before the workers are forked.

## Diffusion neighborhoods: why a share of the cells

- The diffusion follows the graph, so each cell's neighborhood stays mostly within its own population (at a median of 10 %, populations of 400 to 12,000 cells had neighborhoods of 0.5 to 2 times their own size), and when the benchmark data were downsampled to 50, 20 and 10 % of their cells the best width stayed at about 10 % of the cells, whereas the best fixed kernel strength and the best number of cells changed several-fold. A strong kernel is applied in steps of at most `beta = 120` (`heatSmooth()`; the polynomial approximation of a single strong step is poor), and `solveKernelBeta()` searches up to `beta = 5000`.
- The per-sample kernel densities are tested on `log2(d + kernel.alpha / n.cells)` of the densities normalized to sum 1 (`kernel.alpha = 0.3`; `heatLogDensity()`), with the permutation statistic moderated towards a prior variance trended on the cell's mean, estimated without the labels inside every relabeling (`moderate = TRUE`, needs limma).
- The heat kernel as the only unit (`estimateCellDensity(smoothing = "heat")`) is now tested on the same log scale by default (`transform = "auto"` gives `"log"`): the previous `"log"` added a pseudo-count of half a cell, which swamps a kernel density, and the linear default lost power on SCC and PF (`transform = "none"` keeps it).
- The moderated permutation statistic is available to the density test generally (`performLMPermutations(moderate.perm = "fixed" | "squeeze" | "trend")`, the closed-form fitter only): the prior is re-estimated label-free, so the per-cell test stays exact.

## Sensitivity analysis

- `checkSensitivity()` answers two questions per cell type and reports them separately: whether the size of the shift depends on the covariate set or on single samples (the distance-model magnitude, as in the main result: near zero (within the relabeling noise band of the main result), stable, changes by x%, sign depends on the model, driven by one sample; `verdict.magnitude`), and whether its significance does (`verdict.significance`). The significance is now that of the main result's test: with `statistic = "gsd"` the gsd test is refitted under every alternative model with the main result's settings and permutation count (`significance = "main"`, default); previously the alternative models, and the current one, were judged by the distance model's own test, so the current row could contradict the main result. `significance = "distance"` gives the previous behavior. The printout gives both verdicts, `plotSensitivity()` both in the panel titles and the test in the subtitle (each panel shows only the models fitted for that cell type); the combined `verdict` is kept.

## Plots

- `plotShiftDetail()`: the pair-distance panel shows the normalized shift, var and total of the results table (it showed the fit's unnormalized values under the same names).
- `plotExpressionShiftMagnitudes()`, `plotCellLoadings()`: the adjusted-p column is placed clear of the largest point; the gene-count side panel (`show.genes`) drops overlapping axis labels and says that grey bars are significant shifts.
- `plotCovariateScreen()`: the global p-values no longer overlap their significance dots; blank tiles (not tested) are explained. `plotCovariateSummary()` states when the partial mode fell back to marginal.

## Sample spaces and maps

- Sample distances are available in three spaces, with or without a model: `"expression"` (one cell type, or all cell types combined when `cell.type` is not given: the average of the per-type distances, each type weighted by its cells, `joint.weighting = "cells"`, or equally, `"equal"`), `"pseudobulk"` (one pseudobulk of all cells per sample, so composition differences enter the distance; previously listed but not implemented) and `"composition"` (Euclidean distance of the ILR coordinates of the cell-type counts, as in the covariate screen; previously the coordinates stored by `estimateCellLoadings()`). `getSampleDistanceMatrix()` and `plotSampleDistances()` take these names; `"expression.shifts"`, `"coda"` and `"pseudo.bulk"` still work.
- `plotSampleDistances()` no longer needs `estimateExpressionShiftMagnitudes()` or `estimateCellLoadings()` first (expression distances come from stored shift results when there are any, otherwise they are computed with the same defaults), so the maps can be drawn next to the covariate screen, before the model is chosen. Its subtitle gives the chance-corrected R² and permutation p-value of the `color.by` / `shape.by` variables on the distances shown (`show.r2`; the marginal screen of that one matrix); a covariate removed by the adjustment is marked as such. The default is now `values = "unadjusted"`; `"adjusted"` (and `"both"`) remove the model's covariates other than the tested variable, in every space. The MDS now embeds the square root of the correlation and L1 distances, which the distance models treat as squared distances (previously they were squared a second time, which exaggerated the large distances), so the map shows the geometry the R² describes. Solid point shapes, readable legend keys with `show.sample.size`.
- `screenCovariates()` adds summary rows for the combined sample spaces (`summary.rows`, default "all cell types" and "composition"; also "all cell types (equal weights)" and "pooled pseudobulk"). They are shown first in `plotCovariateScreen()`, BH-adjusted among themselves and kept out of the global p-values, the counts of significant cell types and the suggested model. The printout lists the covariates at FDR per summary row, naming the mode used (partial, or marginal where the partial mode fell back for lack of residual degrees of freedom). `space = "expression"` is the new name of `"expression.shifts"`.
- `estimateMetadataSeparation()` / `plotMetadataSeparation()` are deprecated: the "all cell types" row of the screen gives the same R². The unused arguments `show.pvalues` (now `show.r2`), and the description of `trim` / `k`, were removed or corrected.

## Permutations

- Every analysis takes the number of permutations from the object option `n.permutations` (999) unless a value is passed.
