# Quick start: a case-control cohort in Python

One real cohort, every analysis once: the lungs of Habermann et al. 2020 (GEO GSE135893; idiopathic pulmonary fibrosis against
control, 22 samples), thinned to 14,077 cells and 2,000 genes and downloaded once from the project's data record. The same
tutorial exists for R, on the same cells, and reaches the same results: both interfaces share one core and draw the same
relabelings from the same seed.


```python
import cacoa
from cacoa import tl, pl
from cacoa.datasets import load_example_data
N_CORES, N_PERM = 8, 199
```

## The data

An AnnData object: raw counts in `X`, the sample and the cell type of each cell in `obs`, the UMAP in `obsm`, the cell graph in
`obsp["connectivities"]`, the sample table (one row per sample, with the covariates) in `uns["sample_meta"]`.


```python
adata = load_example_data("pf")
adata.obs["Diagnosis"] = adata.obs["sample"].map(adata.uns["sample_meta"]["Diagnosis"]).astype(str).to_numpy()
adata
```




    AnnData object with n_obs × n_vars = 14077 × 2000
        obs: 'sample', 'cell_type', 'Diagnosis'
        uns: 'sample_meta', 'source'
        obsm: 'X_umap'
        obsp: 'connectivities'
        layers: None (.X)




```python
meta = adata.uns["sample_meta"]
meta[["Diagnosis", "Gender", "Age", "Tobacco"]].head()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>Diagnosis</th>
      <th>Gender</th>
      <th>Age</th>
      <th>Tobacco</th>
    </tr>
    <tr>
      <th>sample</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>THD0001</th>
      <td>Control</td>
      <td>M</td>
      <td>36.0</td>
      <td>Y</td>
    </tr>
    <tr>
      <th>THD0002</th>
      <td>Control</td>
      <td>NaN</td>
      <td>40.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>THD0005</th>
      <td>Control</td>
      <td>M</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>TILD001</th>
      <td>IPF</td>
      <td>M</td>
      <td>65.0</td>
      <td>N</td>
    </tr>
    <tr>
      <th>TILD006</th>
      <td>IPF</td>
      <td>F</td>
      <td>72.0</td>
      <td>Y</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "Diagnosis"], titles=["cell type", "diagnosis"]);
```


    
![png](pf_quickstart_files/output_5_0.png)
    


## The model

Every analysis takes the same two arguments: a formula over the sample table and the variable under test. The relabelings of
the samples that give the p-values follow from them, so the analyses answer one question about the same samples.


```python
FORMULA, TEST = "~ Diagnosis", "Diagnosis"
```

Covariates are added to the formula (`"~ Diagnosis + Age"`); a grouping term restricts the relabelings to within its groups
(`"~ Diagnosis + (1 | Processing_site)"`); a comparison names its levels (`TEST = "Diagnosis: IPF vs Control"`); a numeric test
variable tests its slope.

## Composition

Which cell types change in abundance: the loadings of the cell-type proportions relative to a reference block (cell types
unchanged among themselves, marked "(ref)"), with the grey band of loadings under relabeled samples, the jackknife interval,
and p-values from relabeling whole samples.


```python
comp = tl.composition(adata, FORMULA, TEST, sample_meta=meta, seed=1)
pl.composition(comp);
```


    
![png](pf_quickstart_files/output_10_0.png)
    



```python
comp.table().sort_values("padj").head()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>loading</th>
      <th>se</th>
      <th>stat</th>
      <th>p</th>
      <th>padj</th>
      <th>reference</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AT1</th>
      <td>-2.396493</td>
      <td>0.408530</td>
      <td>-5.866135</td>
      <td>0.001</td>
      <td>0.0150</td>
      <td>False</td>
    </tr>
    <tr>
      <th>SCGB3A2+</th>
      <td>1.920101</td>
      <td>0.303923</td>
      <td>6.317719</td>
      <td>0.001</td>
      <td>0.0150</td>
      <td>False</td>
    </tr>
    <tr>
      <th>Basal</th>
      <td>2.168775</td>
      <td>0.444511</td>
      <td>4.879013</td>
      <td>0.002</td>
      <td>0.0200</td>
      <td>False</td>
    </tr>
    <tr>
      <th>Endothelial Cells</th>
      <td>-0.488884</td>
      <td>0.124145</td>
      <td>-3.937999</td>
      <td>0.003</td>
      <td>0.0225</td>
      <td>False</td>
    </tr>
    <tr>
      <th>NK Cells</th>
      <td>-1.762937</td>
      <td>0.687236</td>
      <td>-2.565256</td>
      <td>0.015</td>
      <td>0.0800</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



Key options of the plot: `center="none"` shows the loadings relative to the geometric mean of all cell types, `order="magnitude"`
puts the largest changes on top.

Key options: `n_randomizations` (default 999) sets the number of relabelings; `strata_key` names a column whose levels are
relabeled separately.

## Expression shifts per cell type

How far the expression of each cell type moves between the conditions, beyond the variation among samples of one condition.
The default statistic, gsd, sums per-gene changes against a sampling-noise model.


```python
gs = tl.expression_shifts(adata, FORMULA, TEST, sample_meta=meta, n_permutations=N_PERM, seed=1)
gs.results.sort_values("p")[["celltype", "statistic", "p", "padj"]].head()
```

    /scratch/users/peter.kharchenko/cacoa-dev/env/py/lib/python3.13/site-packages/cacoa/gsd.py:198: RuntimeWarning: Mean of empty slice
      mu = np.nanmean(P, axis=0); sdv = np.nanstd(P, axis=0, ddof=1)
    /scratch/users/peter.kharchenko/cacoa-dev/env/py/lib/python3.13/site-packages/numpy/lib/_nanfunctions_impl.py:1998: RuntimeWarning: Degrees of freedom <= 0 for slice.
      var = nanvar(a, axis=axis, dtype=dtype, out=out, ddof=ddof,





<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>celltype</th>
      <th>statistic</th>
      <th>p</th>
      <th>padj</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>AT2</td>
      <td>4.964352</td>
      <td>0.00500</td>
      <td>0.026667</td>
    </tr>
    <tr>
      <th>4</th>
      <td>MUC5B+</td>
      <td>3.632387</td>
      <td>0.00500</td>
      <td>0.026667</td>
    </tr>
    <tr>
      <th>15</th>
      <td>cDCs</td>
      <td>3.465678</td>
      <td>0.00500</td>
      <td>0.026667</td>
    </tr>
    <tr>
      <th>5</th>
      <td>Macrophages</td>
      <td>3.288846</td>
      <td>0.01000</td>
      <td>0.027211</td>
    </tr>
    <tr>
      <th>12</th>
      <td>Smooth Muscle Cells</td>
      <td>3.613615</td>
      <td>0.01005</td>
      <td>0.027211</td>
    </tr>
  </tbody>
</table>
</div>



The size of each shift comes from the distance model on the sample-to-sample distances of the pseudobulk profiles (the
normalized shift, with the noise band of the relabelings and a jackknife interval); the plot takes the significance from gsd.


```python
sh = tl.expression_shifts(adata, FORMULA, TEST, sample_meta=meta, statistic="distance", n_permutations=N_PERM, seed=1)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](pf_quickstart_files/output_17_0.png)
    


The genes behind a cell type's shift: the per-gene estimates and z-scores of the statistic.


```python
top = gs.results.sort_values("p")["celltype"].iloc[0]
gs.genes[top].sort_values("z", key=abs, ascending=False).head()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>gene</th>
      <th>beta</th>
      <th>se</th>
      <th>z</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>SEPW1</td>
      <td>0.434754</td>
      <td>0.057044</td>
      <td>7.621447</td>
    </tr>
    <tr>
      <th>1</th>
      <td>S100A10</td>
      <td>0.456334</td>
      <td>0.076508</td>
      <td>5.964523</td>
    </tr>
    <tr>
      <th>2</th>
      <td>SLPI</td>
      <td>-0.460739</td>
      <td>0.085624</td>
      <td>-5.380978</td>
    </tr>
    <tr>
      <th>3</th>
      <td>SERPINA1</td>
      <td>0.522050</td>
      <td>0.099008</td>
      <td>5.272786</td>
    </tr>
    <tr>
      <th>4</th>
      <td>RPS27L</td>
      <td>0.304760</td>
      <td>0.059902</td>
      <td>5.087637</td>
    </tr>
  </tbody>
</table>
</div>



The distance model also tests a change of the spread of the condition's samples (`effect="var"` in the plot).


```python
sh.wide.set_index("celltype")[["shift.norm", "p.shift", "var.norm", "p.var"]].sort_values("p.shift").head()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>shift.norm</th>
      <th>p.shift</th>
      <th>var.norm</th>
      <th>p.var</th>
    </tr>
    <tr>
      <th>celltype</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AT2</th>
      <td>0.232503</td>
      <td>0.005</td>
      <td>0.170892</td>
      <td>0.07</td>
    </tr>
    <tr>
      <th>Macrophages</th>
      <td>0.175729</td>
      <td>0.015</td>
      <td>0.128880</td>
      <td>0.05</td>
    </tr>
    <tr>
      <th>Ciliated</th>
      <td>0.045895</td>
      <td>0.100</td>
      <td>0.101874</td>
      <td>0.15</td>
    </tr>
    <tr>
      <th>Monocytes</th>
      <td>0.063001</td>
      <td>0.125</td>
      <td>0.041829</td>
      <td>0.59</td>
    </tr>
    <tr>
      <th>T Cells</th>
      <td>0.066809</td>
      <td>0.170</td>
      <td>0.030807</td>
      <td>0.65</td>
    </tr>
  </tbody>
</table>
</div>



## Differential expression per cell type

DESeq2's Wald test (through pydeseq2) on the pseudobulk counts, with the same design.


```python
de = tl.de_per_cell_type(adata, FORMULA, TEST, sample_meta=meta)
de.counts_table().head()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>celltype</th>
      <th>n_genes</th>
      <th>n_de</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>Macrophages</td>
      <td>1407</td>
      <td>131</td>
    </tr>
    <tr>
      <th>1</th>
      <td>AT2</td>
      <td>1436</td>
      <td>108</td>
    </tr>
    <tr>
      <th>2</th>
      <td>Monocytes</td>
      <td>1323</td>
      <td>13</td>
    </tr>
    <tr>
      <th>3</th>
      <td>Ciliated</td>
      <td>1485</td>
      <td>12</td>
    </tr>
    <tr>
      <th>4</th>
      <td>T Cells</td>
      <td>1227</td>
      <td>5</td>
    </tr>
  </tbody>
</table>
</div>




```python
de.results[top].sort_values("padj").head()
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>Gene</th>
      <th>baseMean</th>
      <th>log2FoldChange</th>
      <th>lfcSE</th>
      <th>stat</th>
      <th>pvalue</th>
      <th>padj</th>
      <th>Z</th>
      <th>Za</th>
      <th>CellFrac</th>
      <th>SampleFrac</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>PHLDA1</td>
      <td>13.726928</td>
      <td>5.871401</td>
      <td>0.642729</td>
      <td>9.135108</td>
      <td>6.534172e-20</td>
      <td>9.383071e-17</td>
      <td>9.135108</td>
      <td>8.312343</td>
      <td>0.063625</td>
      <td>0.857143</td>
    </tr>
    <tr>
      <th>1</th>
      <td>DUSP6</td>
      <td>145.540697</td>
      <td>2.546772</td>
      <td>0.394536</td>
      <td>6.455102</td>
      <td>1.081462e-10</td>
      <td>7.764895e-08</td>
      <td>6.455102</td>
      <td>5.372508</td>
      <td>0.481362</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>2</th>
      <td>CRIP1</td>
      <td>77.226233</td>
      <td>3.572039</td>
      <td>0.574303</td>
      <td>6.219776</td>
      <td>4.978647e-10</td>
      <td>1.983927e-07</td>
      <td>6.219776</td>
      <td>5.200837</td>
      <td>0.217866</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>3</th>
      <td>TGFB1</td>
      <td>7.149773</td>
      <td>3.039974</td>
      <td>0.490051</td>
      <td>6.203382</td>
      <td>5.526260e-10</td>
      <td>1.983927e-07</td>
      <td>6.203382</td>
      <td>5.200837</td>
      <td>0.058483</td>
      <td>1.000000</td>
    </tr>
    <tr>
      <th>4</th>
      <td>GAS6</td>
      <td>13.805522</td>
      <td>3.509407</td>
      <td>0.585370</td>
      <td>5.995197</td>
      <td>2.032388e-09</td>
      <td>5.837017e-07</td>
      <td>5.995197</td>
      <td>4.996533</td>
      <td>0.071979</td>
      <td>1.000000</td>
    </tr>
  </tbody>
</table>
</div>



## The cluster-free maps

The maps test every cell on a diffusion neighborhood of the cell graph, at the neighborhood scale that a scan over three
candidate scales chooses. The density map asks where cells of one condition are denser.


```python
dm = tl.density_map(adata, FORMULA, TEST, sample_meta=meta, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](pf_quickstart_files/output_26_0.png)
    



```python
pl.map_summary_plot(adata, dm);
```


    
![png](pf_quickstart_files/output_27_0.png)
    


The expression-shift map asks where expression moves.


```python
sm = tl.shift_map(adata, FORMULA, TEST, sample_meta=meta, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.shift_map(adata, sm);
```


    
![png](pf_quickstart_files/output_29_0.png)
    



```python
pl.map_summary_plot(adata, sm);
```


    
![png](pf_quickstart_files/output_30_0.png)
    


Key options: `scale` fixes the neighborhood scale (a share of the cells, default `"auto"` among 0.01, 0.03 and 0.05) and
`keep_genes=True` keeps the per-gene evidence of the shift map for the gene programs (`tl.gene_programs`).

## Robustness

Which covariates explain expression differences between samples, and whether the results depend on adjusting for them or on
single samples.


```python
screen = tl.screen_covariates(adata, covariates=["Gender", "Age", "Tobacco", "Processing_site"], sample_meta=meta, test=TEST, seed=1)
pl.covariate_screen(screen);
```


    
![png](pf_quickstart_files/output_33_0.png)
    



```python
models = {"current": FORMULA, "plus Processing_site": "~ Diagnosis + Processing_site", "plus Age": "~ Diagnosis + Age"}
sens = tl.check_sensitivity(adata, FORMULA, TEST, meta, formulas=models, seed=1, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```

    /scratch/users/peter.kharchenko/cacoa-dev/env/py/lib/python3.13/site-packages/cacoa/gsd.py:198: RuntimeWarning: Mean of empty slice
      mu = np.nanmean(P, axis=0); sdv = np.nanstd(P, axis=0, ddof=1)
    /scratch/users/peter.kharchenko/cacoa-dev/env/py/lib/python3.13/site-packages/numpy/lib/_nanfunctions_impl.py:1998: RuntimeWarning: Degrees of freedom <= 0 for slice.
      var = nanvar(a, axis=axis, dtype=dtype, out=out, ddof=ddof,


    /scratch/users/peter.kharchenko/cacoa-dev/env/py/lib/python3.13/site-packages/cacoa/gsd.py:198: RuntimeWarning: Mean of empty slice
      mu = np.nanmean(P, axis=0); sdv = np.nanstd(P, axis=0, ddof=1)
    /scratch/users/peter.kharchenko/cacoa-dev/env/py/lib/python3.13/site-packages/numpy/lib/_nanfunctions_impl.py:1998: RuntimeWarning: Degrees of freedom <= 0 for slice.
      var = nanvar(a, axis=axis, dtype=dtype, out=out, ddof=ddof,



    
![png](pf_quickstart_files/output_34_2.png)
    


Without `formulas`, the alternative models come from the screen (`screen=screen`): the model without each adjusting covariate,
and with each covariate the screen found in several cell types.

## Where to go next

The long tutorials run the full pf, sle (a processing cohort as a grouping term, the slope of age as a continuous test) and scc
(tumor and normal of the same patients, a paired design) data sets; the API reference describes each function's arguments.


```python
import importlib.metadata as im
{m: im.version(m) for m in ["cacoa", "numpy", "pandas", "scipy", "anndata"]}
```




    {'cacoa': '0.0.1',
     'numpy': '2.5.5',
     'pandas': '3.1.1',
     'scipy': '1.18.1',
     'anndata': '0.13.4'}


