"""Writes the Python quick-start notebook (quickstart.ipynb): the same analyses as the R article `quickstart.Rmd`, on the same
thinned ms data (`cacoa.datasets.load_example_data("ms")`), one step per cell: the default call, its result, then the key
options. Usage: python make_quickstart.py [n_cores=4] [n_permutations=999]; execute with env/run_quickstarts.sh."""
import sys
from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

n_cores = int(sys.argv[1]) if len(sys.argv) > 1 else 4; n_perm = int(sys.argv[2]) if len(sys.argv) > 2 else 999
cells = []; md = lambda s: cells.append(new_markdown_cell(s)); code = lambda s: cells.append(new_code_cell(s))

md("""# Quick start: a case-control cohort in Python

One real cohort, every analysis once: the cortex of Schirmer et al. 2019 (single-nucleus RNA-seq of multiple sclerosis
lesions and control tissue, 21 samples), with the 14 cell types seen in most samples, at most 1,800 nuclei per sample and
5,000 genes, downloaded once from the project's data record. The same tutorial exists for R, on the same cells, and reaches
the same results: both interfaces share one core and draw the same relabelings from the same seed.""")
code(f'''import cacoa
from cacoa import tl, pl
from cacoa.datasets import load_example_data
N_CORES, N_PERM = {n_cores}, {n_perm}''')

md("""## The data

An AnnData object: raw counts in `X`, the sample and the cell type of each nucleus in `obs`, the UMAP in `obsm`, the cell graph
in `obsp["connectivities"]`, the sample table (one row per sample, with the covariates) in `uns["sample_meta"]`.""")
code('''adata = load_example_data("ms")
meta = adata.uns["sample_meta"]
adata.obs["diagnosis"] = adata.obs["sample"].map(meta["diagnosis"]).astype(str).to_numpy()
adata''')
code('''meta[["diagnosis", "age", "sex", "region", "Seqbatch"]].head()''')
code('''pl.embeddings(adata, ["cell_type", "diagnosis"], titles=["cell type", "diagnosis"]);''')

md("""## The model

This is the key step. The model states what is compared and which samples are exchangeable: a formula over the sample table
and the variable under test. Every analysis below takes it in place of a formula, for its estimates and for the relabelings
of the samples that give its p-values, so all the results answer the same question about the same samples.""")
code('''model = tl.set_model(adata, "~ diagnosis + (1 | Seqbatch)", "diagnosis", sample_meta=meta)
model''')
md("""The printout says what will be tested and how:

- **Test**: MS against Control. Control is the reference because of its name; `"diagnosis: Control vs MS"` turns the
  comparison around.
- **Adjustment**: none. Covariates in the formula (`"~ diagnosis + age"`) are adjusted for.
- **Permutations**: the samples are relabeled only within the five sequencing batches (`Seqbatch`). That gives 140 distinct
  relabelings, all of which are used, so the smallest possible p-value is 0.0071.
- **Issues**: the design checks. Here, three of the five batches hold only one condition, so only the 10 samples of the two
  mixed batches ever change their label.

Why the grouping term: the batches differ strongly in expression, and only two of them hold both conditions. Relabeling
across batches would mix batch differences into the null distribution of every test and hide the disease effect;
`(1 | Seqbatch)` keeps them out. The robustness section below shows what it changes.

Other models: a comparison of two levels of a factor with more levels names them (`"diagnosis: MS vs Control"`), and a
numeric test variable tests its slope. The design plot shows how the other columns relate to the tested one.""")
code('''pl.design_associations(meta, test="diagnosis");''')

md("""## Composition

Which cell types change in abundance: the loadings of the cell-type proportions relative to a reference set of cell types that
do not change among themselves (marked "(ref)"), with the grey band of loadings under relabeled samples, the jackknife
interval, and p-values from relabeling whole samples.""")
code('''comp = tl.composition(adata, model, n_randomizations=N_PERM, seed=1)
pl.composition(comp);''')
code('''comp.table().sort_values("padj").head()''')
md("""Key options of the plot: `center="none"` shows the loadings relative to the geometric mean of all cell types,
`order="magnitude"` puts the largest changes on top.""")

md("""## Expression shifts per cell type

How far the expression of each cell type moves between the conditions, beyond the variation among samples of one condition.
The size of the shift comes from the distances between the samples' pseudobulk profiles (the normalized shift, with the noise
band of the relabelings and a jackknife interval); its significance from gsd, which sums per-gene changes against a
sampling-noise model.""")
code('''gs = tl.expression_shifts(adata, model, n_permutations=N_PERM, seed=1)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, seed=1, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);''')
md("""The genes behind a cell type's shift: the per-gene estimates and z-scores of the statistic.""")
code('''top = gs.results.sort_values("p")["celltype"].iloc[0]
gs.genes[top].head(10)''')

md("""## Differential expression per cell type

DESeq2's Wald test (through pydeseq2) on the pseudobulk counts, with the same design.""")
code('''de = tl.de_per_cell_type(adata, model)
pl.de_counts(de);''')

md("""## The cluster-free maps

The maps test every nucleus on a diffusion neighborhood of the cell graph, at the neighborhood scale that a scan over three
candidate scales chooses. The density map asks where nuclei of one condition are denser.""")
code('''dm = tl.density_map(adata, model, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.density_map(adata, dm);''')
md("""The expression-shift map asks where expression moves.""")
code('''sm = tl.shift_map(adata, model, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.shift_map(adata, sm);''')
md("""Key options: `scale` fixes the neighborhood scale (a share of the cells, default `"auto"` among 0.01, 0.03 and 0.05) and
`keep_genes=True` keeps the per-gene evidence of the shift map for the gene programs (`tl.gene_programs`).""")

md("""## Robustness

Which covariates explain expression differences between samples, and whether the results depend on adjusting for them or on
single samples.""")
code('''screen = tl.screen_covariates(adata, covariates=["age", "sex", "region", "Seqbatch"], sample_meta=meta, test=model, seed=1)
pl.covariate_screen(screen);''')
md("""The screen points at the sequencing batch. The sensitivity check refits the shifts under other models: without the
grouping term, and with age added:""")
code('''models = {"current": model.formula, "without (1 | Seqbatch)": "~ diagnosis", "plus age": "~ diagnosis + age + (1 | Seqbatch)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, seed=1, current=sh, current_gsd=gs)
pl.sensitivity(sens);''')
md("""Without the grouping term the adjusted p-values of the shifts grow, to around 0.05 at best: relabeling across the
batches adds the batch differences to the noise. Adding age changes little. Several panels also read "driven by one
sample": leaving out the control sample 5546_BA9 (from SEQ5, a batch of controls only) moves those shifts by a fifth or
more. The shifts keep their direction, but their size rests partly on that sample.

Without `formulas`, the alternative models come from the screen (`screen=screen`): the model without each adjusting covariate,
and with each covariate the screen found in several cell types.""")

md("""## Where to go next

The long tutorials run the full pf, sle (a processing cohort as a grouping term, the slope of age as a continuous test) and scc
(tumor and normal of the same patients, a paired design) data sets; the API reference describes each function's arguments.""")
code('''import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}''')
nb = new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}, "language_info": {"name": "python"}})
out = Path(__file__).resolve().parent / "quickstart.ipynb"; nbformat.write(nb, out); print("wrote", out)
