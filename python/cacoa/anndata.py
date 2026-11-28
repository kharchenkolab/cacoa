"""The AnnData adapter: the canonical input of cacoa from an AnnData object — the cell table (sample, cell type), the sample
table (per-sample metadata taken from `obs` columns that are constant within a sample), the cell-type counts per sample, and
the raw counts as a scipy CSC matrix (genes x cells) without copying when possible.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _obs_column(adata, key: str) -> pd.Series:
    if key not in adata.obs.columns:
        raise KeyError(f"{key!r} is not a column of adata.obs")
    return adata.obs[key].astype(str)


def cell_type_counts(adata, sample_key: str, group_key: str) -> pd.DataFrame:
    """Cell-type counts per sample (rows = samples, columns = cell types)."""
    t = pd.crosstab(_obs_column(adata, sample_key), _obs_column(adata, group_key))
    t.index.name = None; t.columns.name = None
    return t


def sample_table(adata, sample_key: str, columns=None) -> pd.DataFrame:
    """Per-sample metadata: the `obs` columns (default: all) that take one value within every sample."""
    obs = adata.obs
    samples = _obs_column(adata, sample_key)
    cols = [c for c in (columns or obs.columns) if c != sample_key]
    out = {}
    for c in cols:
        v = obs[c]
        per = v.groupby(samples.values, observed=True).nunique(dropna=False)
        if (per <= 1).all():
            first = v.groupby(samples.values, observed=True).first()
            out[c] = first
    table = pd.DataFrame(out)
    table.index = table.index.astype(str)
    return table


def raw_counts(adata, layer: str | None = None, use_raw: bool = False) -> sp.csc_matrix:
    """The counts as genes x cells CSC (integer-valued; refused otherwise unless the caller states their nature)."""
    X = adata.raw.X if use_raw else (adata.layers[layer] if layer else adata.X)
    M = sp.csc_matrix(X.T) if sp.issparse(X) else sp.csc_matrix(np.asarray(X).T)
    if M.nnz and np.any(np.abs(M.data - np.round(M.data)) > 1e-8):
        raise ValueError("the matrix does not hold raw counts; pass the counts layer (layer=...) or adata.raw (use_raw=True)")
    return M


def composition(adata, formula: str, test: str, sample_key: str = "sample", group_key: str = "cell_type", sample_meta: pd.DataFrame | None = None,
                n_randomizations: int = 999, seed: int | None = None, strata_key: str | None = None, **options):
    """The composition test on an AnnData object: `formula` and `test` on the sample table (from `obs`, or `sample_meta`)."""
    from .composition import composition as _composition
    from .model import build_design
    meta = sample_table(adata, sample_key) if sample_meta is None else sample_meta
    counts = cell_type_counts(adata, sample_key, group_key)
    design = build_design(meta.loc[counts.index.intersection(meta.index)], formula, test)
    if strata_key is not None:   # an explicit stratification instead of the model's plan
        strata = meta.loc[design.F.index, strata_key].to_numpy()
        return _composition(counts, design, n_randomizations=n_randomizations, seed=seed, strata=strata, scheme="freedman-lane", **options)
    return _composition(counts, design, n_randomizations=n_randomizations, seed=seed, meta=meta, **options)
