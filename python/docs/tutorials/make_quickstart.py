"""Writes the Python quick-start notebook (pf_quickstart.ipynb): the same analyses as the R article `pf_quickstart.Rmd`, on the
same thinned pf data (`cacoa.datasets.load_example_data("pf")`), one step per cell: the default call, its result, then the key
options. Usage: python make_quickstart.py [n_cores=4] [n_permutations=199]; execute with env/run_quickstarts.sh."""
import sys
from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

n_cores = int(sys.argv[1]) if len(sys.argv) > 1 else 4; n_perm = int(sys.argv[2]) if len(sys.argv) > 2 else 199
cells = []; md = lambda s: cells.append(new_markdown_cell(s)); code = lambda s: cells.append(new_code_cell(s))

md("""# Quick start: a case-control cohort in Python

One real cohort, every analysis once: the lungs of Habermann et al. 2020 (GEO GSE135893; idiopathic pulmonary fibrosis against
control, 22 samples), thinned to 14,077 cells and 2,000 genes and downloaded once from the project's data record. The same
tutorial exists for R, on the same cells, and reaches the same results: both interfaces share one core and draw the same
relabelings from the same seed.""")
code(f'''import cacoa
from cacoa import tl, pl
from cacoa.datasets import load_example_data
N_CORES, N_PERM = {n_cores}, {n_perm}''')

md("""## The data

An AnnData object: raw counts in `X`, the sample and the cell type of each cell in `obs`, the UMAP in `obsm`, the cell graph in
`obsp["connectivities"]`, the sample table (one row per sample, with the covariates) in `uns["sample_meta"]`.""")
code('''adata = load_example_data("pf")
adata''')
code('''meta = adata.uns["sample_meta"]
meta[["Diagnosis", "Gender", "Age", "Tobacco"]].head()''')
code('''pl.embedding(adata, "cell_type", title="cell type");''')

md("""## The model

Every analysis takes the same two arguments: a formula over the sample table and the variable under test. The relabelings of
the samples that give the p-values follow from them, so the analyses answer one question about the same samples.""")
code('''FORMULA, TEST = "~ Diagnosis", "Diagnosis"''')
md("""Covariates are added to the formula (`"~ Diagnosis + Age"`); a grouping term restricts the relabelings to within its groups
(`"~ Diagnosis + (1 | Processing_site)"`); a comparison names its levels (`TEST = "Diagnosis: IPF vs Control"`); a numeric test
variable tests its slope.""")

md("""## Composition

Which cell types change in abundance: centered log-ratio loadings of the cell-type proportions, with p-values from relabeling
whole samples.""")
code('''comp = tl.composition(adata, FORMULA, TEST, sample_meta=meta, seed=1)
pl.composition(comp);''')
code('''comp.table().sort_values("padj").head()''')
md("""Key options: `n_randomizations` (default 999) sets the number of relabelings; `strata_key` names a column whose levels are
relabeled separately.""")

md("""## Expression shifts per cell type

How far the expression of each cell type moves between the conditions, beyond the variation among samples of one condition.
The default statistic, gsd, sums per-gene changes against a sampling-noise model.""")
code('''gs = tl.expression_shifts(adata, FORMULA, TEST, sample_meta=meta, n_permutations=N_PERM, seed=1)
pl.expression_shifts(gs);''')
code('''gs.results.sort_values("p")[["celltype", "statistic", "p", "padj"]].head()''')
md("""The genes behind a cell type's shift: the per-gene estimates and z-scores of the statistic.""")
code('''top = gs.results.sort_values("p")["celltype"].iloc[0]
gs.genes[top].sort_values("z", key=abs, ascending=False).head()''')
md("""Key option: `statistic="distance"` fits the sample-to-sample distances of the pseudobulk profiles instead (a shift of the
condition's samples and a change of their spread, each with its p-value).""")
code('''sh = tl.expression_shifts(adata, FORMULA, TEST, sample_meta=meta, statistic="distance", n_permutations=N_PERM, seed=1)
sh.wide.set_index("celltype")[["shift.norm", "p.shift", "var", "p.var"]].sort_values("p.shift").head()''')

md("""## Differential expression per cell type

DESeq2's Wald test (through pydeseq2) on the pseudobulk counts, with the same design.""")
code('''de = tl.de_per_cell_type(adata, FORMULA, TEST, sample_meta=meta)
de.counts_table().head()''')
code('''de.results[top].sort_values("padj").head()''')

md("""## The cluster-free maps

The maps test every cell on a diffusion neighborhood of the cell graph, at the neighborhood scale that a scan over three
candidate scales chooses. The density map asks where cells of one condition are denser.""")
code('''dm = tl.density_map(adata, FORMULA, TEST, sample_meta=meta, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.density_map(adata, dm);''')
code('''pl.map_summary(adata, dm).head()''')
md("""The expression-shift map asks where expression moves.""")
code('''sm = tl.shift_map(adata, FORMULA, TEST, sample_meta=meta, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.shift_map(adata, sm);''')
code('''pl.map_summary(adata, sm).head()''')
md("""Key options: `scale` fixes the neighborhood scale (a share of the cells, default `"auto"` among 0.01, 0.03 and 0.05) and
`keep_genes=True` keeps the per-gene evidence of the shift map for the gene programs (`tl.gene_programs`).""")

md("""## Where to go next

The long tutorials run the full pf, sle (a processing cohort as a grouping term, the slope of age as a continuous test) and scc
(tumor and normal of the same patients, a paired design) data sets; the API reference describes each function's arguments.""")
code('''import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}''')
nb = new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}, "language_info": {"name": "python"}})
out = Path(__file__).resolve().parent / "pf_quickstart.ipynb"; nbformat.write(nb, out); print("wrote", out)
