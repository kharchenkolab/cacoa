"""Pseudobulk expression per cell type and sample (R: pseudobulkFromCounts()): counts summed per (cell type, sample) in the
core, genes kept when detected in more than `min_gene_frac` of a sample's cells in more than 10 % of the samples, (cell type,
sample) entries with fewer than `min_cells_per_sample` cells set to NaN, and log10(scale * count / N + 1) with N the summed
library sizes of the entry's cells and `scale` the median per-cell library size.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import _core


@dataclass
class Pseudobulk:
    profiles: dict            # cell type -> samples x genes DataFrame (NaN rows for absent samples)
    n_cells: pd.DataFrame     # cell types x samples
    genes: list
    det_frac: pd.DataFrame    # cell types x genes
    scale: float


def pseudobulk(counts: sp.spmatrix, gene_names, cell_types: pd.Series, sample_of_cell: pd.Series, samples=None, min_cells_per_sample: int = 10,
               min_gene_frac: float = 0.01, genes=None, normalization: str = "library", scale="median") -> Pseudobulk:
    """counts: genes x cells sparse matrix; cell_types and sample_of_cell: one value per cell (NaN excludes the cell from the
    types / from the pseudobulk); samples: the samples to use, in order (default: sorted)."""
    cm = sp.csc_matrix(counts)
    gene_names = list(gene_names)
    ct = pd.Series(cell_types).astype(object); sm = pd.Series(sample_of_cell).astype(object)
    types = sorted(str(t) for t in ct.dropna().unique())
    samples = sorted(str(s) for s in sm.dropna().unique()) if samples is None else list(samples)
    sc = np.array([samples.index(str(s)) if pd.notna(s) and str(s) in samples else -1 for s in sm], dtype=np.int32)
    tc = np.array([types.index(str(t)) if pd.notna(t) else -1 for t in ct], dtype=np.int32)
    sc[ct.isna().to_numpy()] = -1   # cells without a type are not part of the pseudobulk (R: rows restricted to names(cell.groups))
    r = _core.pseudobulk_sums(np.ascontiguousarray(cm.data, dtype=np.float64), np.ascontiguousarray(cm.indices, dtype=np.int32),
                              np.ascontiguousarray(cm.indptr, dtype=np.int32), cm.shape[0], cm.shape[1], False, sc, tc, len(samples), len(types))
    nt = len(types); used = sc >= 0
    if scale == "median":
        scale = float(np.median(r["lib"][used]))
    scale = float(scale)
    if genes is None:
        hits = {}
        for j in range(len(samples)):
            if r["n_sample"][j] > 0:
                for g in np.flatnonzero(r["det_sample"][:, j] / r["n_sample"][j] > min_gene_frac):
                    hits[gene_names[g]] = hits.get(gene_names[g], 0) + 1
        genes = sorted(g for g, k in hits.items() if k / len(samples) > 0.1)   # R: table() sorts the names
    genes = list(genes)
    if not genes:
        raise ValueError("no genes pass the expression filter")
    gi = np.array([gene_names.index(g) if g in gene_names else -1 for g in genes])
    ok = gi >= 0

    def pick(M, cols):
        out = np.zeros((len(genes), len(cols))); out[ok] = M[gi[ok]][:, cols]; return out

    profiles = {}
    for t, name in enumerate(types):
        mat = np.full((len(samples), len(genes)), np.nan); N = np.full(len(samples), np.nan)
        pres = np.flatnonzero((r["n_sample"] > 0) & (r["ncells"][t] >= min_cells_per_sample))
        if len(pres):
            mat[pres] = pick(r["sums"], t + pres * nt).T; N[pres] = r["N"][t, pres]
        tot = N if normalization == "library" else np.nansum(mat, axis=1)
        tot = np.maximum(1.0, tot); tot[np.sum(~np.isnan(mat), axis=1) == 0] = np.nan
        profiles[name] = pd.DataFrame(np.log10(mat / tot[:, None] * scale + 1), index=samples, columns=genes)
    n_cells = pd.DataFrame(r["ncells"], index=types, columns=samples)
    det = pick(r["det_type"], np.arange(nt)).T
    det_frac = pd.DataFrame(det / np.maximum(1.0, n_cells.sum(axis=1).to_numpy())[:, None], index=types, columns=genes)
    return Pseudobulk(profiles=profiles, n_cells=n_cells, genes=genes, det_frac=det_frac, scale=scale)
