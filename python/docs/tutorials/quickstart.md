# Quick start: a case-control cohort in Python

One real cohort, every analysis once: the cortex of Schirmer et al. 2019 (single-nucleus RNA-seq of multiple sclerosis
lesions and control tissue, 21 samples), with the 14 cell types seen in most samples, at most 1,800 nuclei per sample and
5,000 genes, downloaded once from the project's data record. The same tutorial exists for R, on the same cells, and reaches
the same results: both interfaces share one core and draw the same relabelings from the same seed.


```python
import cacoa
from cacoa import tl, pl
from cacoa.datasets import load_example_data
N_CORES, N_PERM = 8, 499
```

## The data

An AnnData object: raw counts in `X`, the sample and the cell type of each nucleus in `obs`, the UMAP in `obsm`, the cell graph
in `obsp["connectivities"]`, the sample table (one row per sample, with the covariates) in `uns["sample_meta"]`.


```python
adata = load_example_data("ms")
meta = adata.uns["sample_meta"]
adata.obs["diagnosis"] = adata.obs["sample"].map(meta["diagnosis"]).astype(str).to_numpy()
adata
```




    AnnData object with n_obs × n_vars = 32469 × 5000
        obs: 'sample', 'cell_type', 'diagnosis'
        uns: 'sample_meta', 'source'
        obsm: 'X_umap'
        obsp: 'connectivities'
        layers: None (.X)




```python
meta[["diagnosis", "age", "sex", "region", "Seqbatch"]].head()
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
      <th>diagnosis</th>
      <th>age</th>
      <th>sex</th>
      <th>region</th>
      <th>Seqbatch</th>
    </tr>
    <tr>
      <th>sample</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>1_A4</th>
      <td>MS</td>
      <td>35</td>
      <td>female</td>
      <td>motor-premotor</td>
      <td>SEQ1</td>
    </tr>
    <tr>
      <th>1_A9</th>
      <td>MS</td>
      <td>55</td>
      <td>male</td>
      <td>temporal</td>
      <td>SEQ2</td>
    </tr>
    <tr>
      <th>2_B4</th>
      <td>Control</td>
      <td>82</td>
      <td>male</td>
      <td>motor-premotor</td>
      <td>SEQ1</td>
    </tr>
    <tr>
      <th>2_B9</th>
      <td>MS</td>
      <td>53</td>
      <td>male</td>
      <td>parietal</td>
      <td>SEQ2</td>
    </tr>
    <tr>
      <th>25G_P3C1</th>
      <td>Control</td>
      <td>35</td>
      <td>male</td>
      <td>parietal</td>
      <td>SEQ3</td>
    </tr>
  </tbody>
</table>
</div>




```python
pl.embeddings(adata, ["cell_type", "diagnosis"], titles=["cell type", "diagnosis"]);
```


    
![png](quickstart_files/output_5_0.png)
    


## The model

This is the key step. The model states what is compared and which samples are exchangeable: a formula over the sample table
and the variable under test. Every analysis below takes it in place of a formula, for its estimates and for the relabelings
of the samples that give its p-values, so all the results answer the same question about the same samples.


```python
model = tl.set_model(adata, "~ diagnosis + (1 | Seqbatch)", "diagnosis", sample_meta=meta)
model
```




    Model: ~ diagnosis + (1 | Seqbatch)
           grouping term (1 | Seqbatch): not fitted; the tested variable is exchanged within its levels
    Test: diagnosis: MS vs Control  (reference 'Control': matched a control-like name; to change: test = "diagnosis: Control vs MS")
           unadjusted; permutations: block within 5 strata (140 distinct); 10 of 21 samples can change their value; smallest p-value 0.0071
           shift > 0: MS samples differ from Control samples in a common direction, beyond within-group variability
    Samples: 21 used.   Issues: 1 warning, 1 note
      warning: only 140 distinct permutations; the smallest attainable p-value is 0.00714 -> fewer strata (grouping terms), or more samples
      note: 'Seqbatch': 3 of 5 levels hold one value of 'diagnosis'; their samples keep it in every relabeling (10 of 21 samples can change their value)



The printout says what will be tested and how:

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
numeric test variable tests its slope. The design plot shows how the other columns relate to the tested one.


```python
pl.design_associations(meta, test="diagnosis");
```


    
![png](quickstart_files/output_9_0.png)
    


## Composition

Which cell types change in abundance: the loadings of the cell-type proportions relative to a reference set of cell types that
do not change among themselves (marked "(ref)"), with the grey band of loadings under relabeled samples, the jackknife
interval, and p-values from relabeling whole samples.


```python
comp = tl.composition(adata, model, n_randomizations=N_PERM, seed=1)
pl.composition(comp);
```


    
![png](quickstart_files/output_11_0.png)
    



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
      <th>EN-L2-3</th>
      <td>-1.310391</td>
      <td>0.549392</td>
      <td>-2.385167</td>
      <td>0.007143</td>
      <td>0.05</td>
      <td>False</td>
    </tr>
    <tr>
      <th>EN-L4</th>
      <td>-1.331458</td>
      <td>0.507089</td>
      <td>-2.625691</td>
      <td>0.014286</td>
      <td>0.05</td>
      <td>False</td>
    </tr>
    <tr>
      <th>IN-PV</th>
      <td>-0.572222</td>
      <td>0.231703</td>
      <td>-2.469633</td>
      <td>0.014286</td>
      <td>0.05</td>
      <td>False</td>
    </tr>
    <tr>
      <th>OL</th>
      <td>1.085714</td>
      <td>0.623622</td>
      <td>1.740981</td>
      <td>0.007143</td>
      <td>0.05</td>
      <td>False</td>
    </tr>
    <tr>
      <th>IN-SV2C</th>
      <td>-0.555223</td>
      <td>0.257492</td>
      <td>-2.156271</td>
      <td>0.021429</td>
      <td>0.05</td>
      <td>False</td>
    </tr>
  </tbody>
</table>
</div>



Key options of the plot: `center="none"` shows the loadings relative to the geometric mean of all cell types,
`order="magnitude"` puts the largest changes on top.

## Expression shifts per cell type

How far the expression of each cell type moves between the conditions, beyond the variation among samples of one condition.
The size of the shift comes from the distances between the samples' pseudobulk profiles (the normalized shift, with the noise
band of the relabelings and a jackknife interval); its significance from gsd, which sums per-gene changes against a
sampling-noise model.


```python
gs = tl.expression_shifts(adata, model, n_permutations=N_PERM, seed=1)
sh = tl.expression_shifts(adata, model, statistic="distance", n_permutations=N_PERM, seed=1, min_samp_per_level=2)
pl.expression_shifts(sh, gsd=gs);
```


    
![png](quickstart_files/output_15_0.png)
    


The genes behind a cell type's shift: the per-gene estimates and z-scores of the statistic.


```python
top = gs.results.sort_values("p")["celltype"].iloc[0]
gs.genes[top].head(10)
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
      <td>STXBP5-AS1</td>
      <td>-0.079440</td>
      <td>0.013730</td>
      <td>-5.785722</td>
    </tr>
    <tr>
      <th>1</th>
      <td>AC114765.1</td>
      <td>-0.099717</td>
      <td>0.018539</td>
      <td>-5.378651</td>
    </tr>
    <tr>
      <th>2</th>
      <td>MOB3B</td>
      <td>-0.034645</td>
      <td>0.007117</td>
      <td>-4.867926</td>
    </tr>
    <tr>
      <th>3</th>
      <td>GREB1L</td>
      <td>0.056959</td>
      <td>0.011975</td>
      <td>4.756544</td>
    </tr>
    <tr>
      <th>4</th>
      <td>HDAC9</td>
      <td>-0.105590</td>
      <td>0.022403</td>
      <td>-4.713107</td>
    </tr>
    <tr>
      <th>5</th>
      <td>PTCHD4</td>
      <td>-0.023904</td>
      <td>0.005148</td>
      <td>-4.643133</td>
    </tr>
    <tr>
      <th>6</th>
      <td>AC067956.1</td>
      <td>-0.067856</td>
      <td>0.014659</td>
      <td>-4.628994</td>
    </tr>
    <tr>
      <th>7</th>
      <td>LINC01202</td>
      <td>-0.029993</td>
      <td>0.006502</td>
      <td>-4.612636</td>
    </tr>
    <tr>
      <th>8</th>
      <td>PSD3</td>
      <td>0.087197</td>
      <td>0.019052</td>
      <td>4.576784</td>
    </tr>
    <tr>
      <th>9</th>
      <td>COL11A1</td>
      <td>-0.046204</td>
      <td>0.010135</td>
      <td>-4.559107</td>
    </tr>
  </tbody>
</table>
</div>



## Differential expression per cell type

DESeq2's Wald test (through pydeseq2) on the pseudobulk counts, with the same design.


```python
de = tl.de_per_cell_type(adata, model)
pl.de_counts(de);
```


    
![png](quickstart_files/output_19_0.png)
    


## The cluster-free maps

The maps test every nucleus on a diffusion neighborhood of the cell graph, at the neighborhood scale that a scan over three
candidate scales chooses. The density map asks where nuclei of one condition are denser.


```python
dm = tl.density_map(adata, model, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.density_map(adata, dm);
```


    
![png](quickstart_files/output_21_0.png)
    


The expression-shift map asks where expression moves.


```python
sm = tl.shift_map(adata, model, n_permutations=N_PERM, seed=1, n_cores=N_CORES)
pl.shift_map(adata, sm);
```


    
![png](quickstart_files/output_23_0.png)
    


Key options: `scale` fixes the neighborhood scale (a share of the cells, default `"auto"` among 0.01, 0.03 and 0.05) and
`keep_genes=True` keeps the per-gene evidence of the shift map for the gene programs (`tl.gene_programs`).

## Robustness

Which covariates explain expression differences between samples, and whether the results depend on adjusting for them or on
single samples.


```python
screen = tl.screen_covariates(adata, covariates=["age", "sex", "region", "Seqbatch"], sample_meta=meta, test=model, seed=1)
pl.covariate_screen(screen);
```


    
![png](quickstart_files/output_26_0.png)
    


The screen points at the sequencing batch. The sensitivity check refits the shifts under other models: without the
grouping term, and with age added:


```python
models = {"current": model.formula, "without (1 | Seqbatch)": "~ diagnosis", "plus age": "~ diagnosis + age + (1 | Seqbatch)"}
sens = tl.check_sensitivity(adata, model, formulas=models, n_permutations=N_PERM, seed=1, current=sh, current_gsd=gs)
pl.sensitivity(sens);
```


    
![png](quickstart_files/output_28_0.png)
    


Without the grouping term the adjusted p-values of the shifts grow, to around 0.05 at best: relabeling across the
batches adds the batch differences to the noise. Adding age changes little. Several panels also read "driven by one
sample": leaving out the control sample 5546_BA9 (from SEQ5, a batch of controls only) moves those shifts by a fifth or
more. The shifts keep their direction, but their size rests partly on that sample.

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


