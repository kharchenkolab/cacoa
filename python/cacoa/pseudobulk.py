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
    """Pseudobulk expression per cell type and sample, from ``pseudobulk()``.

    Attributes
    ----------
    profiles : dict of str to pandas.DataFrame (rows = samples, columns = genes)
        Per cell type the log10(scale * count / N + 1) profiles; NaN rows for samples with too few cells of the type.
    n_cells : pandas.DataFrame (rows = cell types, columns = samples)
        Number of cells per cell type and sample.
    genes : list of str
        The genes of the profiles (the common gene list).
    det_frac : pandas.DataFrame (rows = cell types, columns = genes)
        Fraction of the type's cells, over all samples, in which the gene is detected (the basis of ``type_gene_sets()``).
    scale : float
        The scale of the transform (the median per-cell library size by default).
    """
    profiles: dict            # cell type -> samples x genes DataFrame (NaN rows for absent samples)
    n_cells: pd.DataFrame     # cell types x samples
    genes: list
    det_frac: pd.DataFrame    # cell types x genes
    scale: float


def pseudobulk(counts: sp.spmatrix, gene_names, cell_types: pd.Series, sample_of_cell: pd.Series, samples=None, min_cells_per_sample: int = 10,
               min_gene_frac: float = 0.01, genes=None, normalization: str = "library", scale="median") -> Pseudobulk:
    """Pseudobulk profiles per cell type and sample (R: pseudobulkPerCellType()), as described in the module.

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts; a cell's library size is its column sum over all rows.
    gene_names : sequence of str
        One name per row of ``counts``.
    cell_types : pandas.Series or array-like, one value per cell (column order of ``counts``)
        Cell type of each cell; NaN excludes the cell from the pseudobulk.
    sample_of_cell : pandas.Series or array-like, one value per cell
        Sample of each cell; NaN, or a sample not in ``samples``, excludes the cell.
    samples : list of str, optional
        The samples to use, in order (rows of the profiles); None uses the sorted distinct values of ``sample_of_cell``.
    min_cells_per_sample : int, default 10
        Fewest cells of a type in a sample for its (cell type, sample) entry; smaller entries are NaN.
    min_gene_frac : float, default 0.01
        Gene filter: keep genes detected in more than this fraction of a sample's cells in more than 10 % of the samples.
    genes : list of str, optional
        Explicit gene set (skips the gene filter; names not in ``gene_names`` get zero profiles); None applies the filter.
    normalization : str, default "library"
        ``"library"``: divide by the summed library sizes of the entry's cells; ``"selected"`` (R's name): by the
        entry's total over the kept genes.
    scale : "median" or float, default "median"
        Multiplier before the log; ``"median"`` is the median per-cell library size of the cells used.

    Returns
    -------
    Pseudobulk
        ``profiles`` (per cell type, samples x genes), ``n_cells``, ``genes``, ``det_frac`` and ``scale``.
    """
    from ._checks import check_choice
    check_choice("normalization", normalization, ("library", "selected"))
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
    if not ok.all():   # a common gene list across data sets: absent genes get zero profiles (unexpressed), but say which
        import warnings
        miss = [g for g, o in zip(genes, ok) if not o]
        warnings.warn(f"{len(miss)} of {len(genes)} genes are not in the data and get zero profiles (e.g. {', '.join(map(str, miss[:5]))})", stacklevel=2)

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
    """Per cell type the genes of the common list detected in at least `type_gene_frac` of the type's cells (R: typeGeneSets()).

    Parameters
    ----------
    pb : Pseudobulk
        From ``pseudobulk()``.
    type_gene_frac : float, default 0.05
        Smallest detection fraction (``pb.det_frac``) of a gene in the type's cells; 0 or less keeps all genes of ``pb.genes``.

    Returns
    -------
    dict of str to list of str
        Cell type -> its genes.
    """
    if not type_gene_frac > 0:
        return {ct: list(pb.genes) for ct in pb.profiles}
    return {ct: [g for g, v in zip(pb.det_frac.columns, pb.det_frac.loc[ct].to_numpy()) if v >= type_gene_frac] for ct in pb.profiles}


def sample_distances(pb: Pseudobulk, dist: str = "cor", type_gene_frac: float = 0.05, center_genes: bool = True) -> dict:
    """Per cell type the sample x sample distance matrix of the pseudobulk profiles on the type's genes
    (R: sampleDistanceMatrices()); samples without a profile are left out.

    Parameters
    ----------
    pb : Pseudobulk
        From ``pseudobulk()``.
    dist : str, default "cor"
        ``"cor"``: 1 - correlation of the profiles; ``"l2"``: Euclidean distance; ``"l1"``: Manhattan distance.
    type_gene_frac : float, default 0.05
        Per-type gene filter, as in ``type_gene_sets()``.
    center_genes : bool, default True
        ``"cor"`` only: center each gene over the samples before the correlation (False: cosine of the raw profiles).

    Returns
    -------
    dict of str to pandas.DataFrame (n_samples x n_samples)
        Cell type -> distances between its samples with a profile (all zero when fewer than two).
    """
    gs = type_gene_sets(pb, type_gene_frac)
    out = {}
    for ct, prof in pb.profiles.items():
        M = prof[gs[ct]]
        M = M[M.notna().all(axis=1) & (M.notna().sum(axis=1) > 0)]
        n = len(M)
        if n < 2:
            out[ct] = pd.DataFrame(np.zeros((n, n)), index=M.index, columns=M.index); continue
        if dist not in ("cor", "l2", "l1"):
            raise ValueError("dist must be 'cor', 'l2' or 'l1'")
        X = np.asfortranarray(M.to_numpy(dtype=float))   # the core's loops, shared with R: the same bits in both interfaces
        D = np.asarray(_core.sample_distances(X, ("cor", "l2", "l1").index(dist), bool(center_genes), 1))
        out[ct] = pd.DataFrame(D, index=M.index, columns=M.index)
    return out
