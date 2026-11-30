"""Data sets shipped with the package: `sim_cohort()`, the simulated cohort of the tutorials (1,200 cells of 9 cell types from
20 samples in two treatments with an age covariate, 800 genes, an embedding and a cell graph), the same data as the R package's
`sim_cohort`, so both tutorials reach the same results."""
from __future__ import annotations

from importlib import resources

import numpy as np
import pandas as pd
import scipy.sparse as sp


def sim_cohort(as_anndata: bool = True):
    """The simulated cohort: an AnnData object (cells x genes raw counts in `X`, `obs` with `sample` and `cell_type`,
    `obsm["X_umap"]`, `obsp["connectivities"]`, the sample table in `uns["sample_meta"]`), or with `as_anndata=False` a dict
    of the parts (`counts` genes x cells CSC, `genes`, `cells`, `sample_meta`, `graph`)."""
    d = resources.files("cacoa") / "data" / "sim_cohort"
    with resources.as_file(d / "sim_cohort.npz") as p:
        z = np.load(p, allow_pickle=False)
        counts = z["counts"].astype(np.float64); genes = [str(g) for g in z["genes"]]; cell_names = [str(c) for c in z["cells"]]
        row, col = z["graph_row"], z["graph_col"]
    with resources.as_file(d / "cells.csv") as p:
        cells = pd.read_csv(p)
    with resources.as_file(d / "samples.csv") as p:
        meta = pd.read_csv(p, index_col=0); meta.index = meta.index.astype(str)
    n = len(cell_names); A = sp.csr_matrix((np.ones(len(row)), (row, col)), shape=(n, n))
    parts = dict(counts=sp.csc_matrix(counts), genes=genes, cells=cells, sample_meta=meta, graph=A)
    if not as_anndata:
        return parts
    import anndata
    obs = pd.DataFrame({"sample": cells["sample"].astype(str).to_numpy(), "cell_type": cells["cell_type"].astype(str).to_numpy()}, index=cell_names)
    ad = anndata.AnnData(X=sp.csr_matrix(counts.T), obs=obs, var=pd.DataFrame(index=genes))
    ad.obsm["X_umap"] = cells[["umap1", "umap2"]].to_numpy(); ad.obsp["connectivities"] = A; ad.uns["sample_meta"] = meta
    return ad


DATA_URL = "https://zenodo.org/records/24677086/files"   # the project's data record; CACOA_DATA_URL overrides it (a file:// URL serves a local copy)


def _cache_dir():
    import os
    from pathlib import Path
    base = os.environ.get("XDG_CACHE_HOME") or str(Path.home() / ".cache")
    d = Path(base) / "cacoa"; d.mkdir(parents=True, exist_ok=True); return d


def load_example_data(name: str = "ms", cache_dir=None, url: str | None = None, force: bool = False):
    """A tutorial data set, downloaded once into the cache directory (`~/.cache/cacoa`, or `XDG_CACHE_HOME`) and read as
    AnnData. "ms" (the default): the cortex of Schirmer et al. 2019 (multiple sclerosis lesions against control, 21 samples,
    single-nucleus RNA-seq), 14 well-covered cell types, at most 1,800 nuclei per sample and 2,000 genes; "pf": the lungs of
    Habermann et al. 2020 (GSE135893; idiopathic pulmonary fibrosis against control, 22 samples), thinned to about 15,000
    cells and 2,000 genes. Each with the Harmony kNN graph (`obsp["connectivities"]`), the UMAP and the sample table
    (`uns["sample_meta"]`); the same cells and genes as the R package's `loadExampleData()`."""
    import os, urllib.request
    from pathlib import Path
    if name not in ("ms", "pf", "alz"):
        raise ValueError("name must be 'ms', 'pf' or 'alz'")
    base = (url or os.environ.get("CACOA_DATA_URL") or DATA_URL).rstrip("/"); file = f"{name}_tutorial.h5ad"
    path = Path(cache_dir) if cache_dir else _cache_dir(); path.mkdir(parents=True, exist_ok=True); path = path / file
    if force or not path.exists():
        src = f"{base}/{file}"; print(f"downloading {src} to {path}")
        urllib.request.urlretrieve(src, path)
    import anndata
    return anndata.read_h5ad(path)


def pf(**kw):
    """The pf tutorial data set (see `load_example_data`)."""
    return load_example_data("pf", **kw)


def ms(**kw):
    """The ms tutorial data set (see `load_example_data`)."""
    return load_example_data("ms", **kw)
