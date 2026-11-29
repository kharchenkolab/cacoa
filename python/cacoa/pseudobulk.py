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
        ns = np.asarray(r["n_sample"], dtype=float); js = np.flatnonzero(ns > 0)
        hits = (np.asarray(r["det_sample"])[:, js] / ns[js] > min_gene_frac).sum(axis=1)   # per gene: the samples in which it is detected
        genes = sorted(gene_names[g] for g in np.flatnonzero(hits / len(samples) > 0.1))   # R: table() sorts the names
    genes = list(genes)
    if not genes:
        raise ValueError("no genes pass the expression filter")
    gidx = {g: i for i, g in enumerate(gene_names)}; gi = np.array([gidx.get(g, -1) for g in genes])   # a dict: list.index() per gene is quadratic
    ok = gi >= 0

    def pick(M, cols):
        out = np.zeros((len(genes), len(cols))); out[ok] = M[np.ix_(gi[ok], np.asarray(cols))]; return out   # one fancy index, no copy of the selected rows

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


def type_gene_sets(pb: Pseudobulk, type_gene_frac: float = 0.05) -> dict:
    """Per cell type the genes of the common list detected in at least `type_gene_frac` of the type's cells (R: typeGeneSets())."""
    if not type_gene_frac > 0:
        return {ct: list(pb.genes) for ct in pb.profiles}
    return {ct: [g for g, v in zip(pb.det_frac.columns, pb.det_frac.loc[ct].to_numpy()) if v >= type_gene_frac] for ct in pb.profiles}


def sample_distances(pb: Pseudobulk, dist: str = "cor", type_gene_frac: float = 0.05, center_genes: bool = True) -> dict:
    """Per cell type the sample x sample distance matrix of the pseudobulk profiles on the type's genes (R: sampleDistanceMatrices()):
    samples without a profile are left out; "cor": 1 - correlation (genes centered over the samples), "l2", "l1"."""
    gs = type_gene_sets(pb, type_gene_frac)
    out = {}
    for ct, prof in pb.profiles.items():
        M = prof[gs[ct]]
        M = M[M.notna().all(axis=1) & (M.notna().sum(axis=1) > 0)]
        n = len(M)
        if n < 2:
            out[ct] = pd.DataFrame(np.zeros((n, n)), index=M.index, columns=M.index); continue
        X = M.to_numpy(dtype=float)
        if dist == "cor":
            Xc = X - X.mean(axis=0) if center_genes else X
            nrm = np.sqrt((Xc ** 2).sum(axis=1)); nrm[nrm < 1e-12] = np.nan
            U = Xc / nrm[:, None]; D = 1 - U @ U.T; np.fill_diagonal(D, 0); D[(D < 0) & (D > -1e-12)] = 0
        elif dist in ("l2", "l1"):
            diff = X[:, None, :] - X[None, :, :]
            D = np.sqrt((diff ** 2).sum(axis=2)) if dist == "l2" else np.abs(diff).sum(axis=2)
        else:
            raise ValueError("dist must be 'cor', 'l2' or 'l1'")
        out[ct] = pd.DataFrame(D, index=M.index, columns=M.index)
    return out
