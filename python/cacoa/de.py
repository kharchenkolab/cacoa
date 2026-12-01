"""Differential expression per cell type (R: estimateDEPerCellType() with test = "DESeq2.Wald"): per cell type the pseudobulk
counts of its cells per sample (samples with at least `min_cell_count` cells of the type), the genes detected in at least
`min_cell_frac` of the type's cells, and a DESeq2 Wald test through pydeseq2 on the model's design matrix with the model's
contrast, as the R package runs DESeq2 with its own model matrix (the tested factor in cell-means coding, the covariates, no
intercept) and a numeric contrast. The test itself is delegated to pydeseq2 (the plan's decision for the DE wrappers); its
estimates are DESeq2's up to the differences of the two implementations.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import norm

from .model import Design
from .shifts import bh_adjust, is_estimable


def pseudobulk_counts_per_type(counts, gene_names, sample_of_cell, cell_type_of_cell, samples: list, min_cell_count: int = 10, min_cell_frac: float = 0.05):
    """Per cell type the genes x samples integer pseudobulk (R: collapseCellsByType(), the per-type gene filter and the expression
    fractions): samples with at least `min_cell_count` cells of the type, genes with a positive sum detected in more than
    `min_cell_frac` of the type's cells.

    Parameters
    ----------
    counts : scipy.sparse matrix or array (n_genes x n_cells)
        Raw counts.
    gene_names : sequence of str
        One name per row of ``counts``.
    sample_of_cell : array-like, one value per cell (column order of ``counts``)
        Sample of each cell; NaN excludes the cell.
    cell_type_of_cell : array-like, one value per cell
        Cell type of each cell; NaN excludes the cell.
    samples : list of str
        The samples to collapse, in the column order of the result; cells of other samples are ignored.
    min_cell_count : int, default 10
        Fewest cells of the type for a sample to get a column.
    min_cell_frac : float, default 0.05
        A gene is kept when it is detected in more than this fraction of the type's cells (over all samples), as R.

    Returns
    -------
    dict of str to (pandas.DataFrame, pandas.Series)
        Cell type -> (int64 counts, genes x kept samples; detection fraction per kept gene). Types without a kept sample
        are left out.
    """
    cm_all = sp.csc_matrix(counts); gene_names = list(gene_names)
    spc = pd.Series(np.asarray(sample_of_cell, dtype=object)).astype(str).where(pd.Series(sample_of_cell).notna(), None).to_numpy()
    cg = pd.Series(np.asarray(cell_type_of_cell, dtype=object)).astype(str).where(pd.Series(cell_type_of_cell).notna(), None).to_numpy()
    out = {}
    for ct in sorted(set(c for c in cg if c is not None)):
        cells_ct = np.flatnonzero(cg == ct)
        if len(cells_ct) == 0:
            continue
        sub = cm_all[:, cells_ct]
        det = np.asarray((sub > 0).sum(axis=1)).ravel() / len(cells_ct)          # detection fraction over all cells of the type (R: expr.fracs)
        cols = {}
        for s in samples:
            idx = np.flatnonzero(spc[cells_ct] == s)
            if len(idx) >= min_cell_count:
                cols[s] = np.asarray(sub[:, idx].sum(axis=1)).ravel()
        if not cols:
            continue
        cm = pd.DataFrame(cols, index=gene_names)
        keep = (cm.sum(axis=1) > 0).to_numpy() & (det > min_cell_frac)   # R: expr.frac > threshold (getPerCellTypeGeneFilter())
        out[ct] = (cm.loc[keep].astype(np.int64), pd.Series(det[keep], index=cm.index[keep]))
    return out


def add_z_scores(res: pd.DataFrame) -> pd.DataFrame:
    """Z from the p-value and Za from the adjusted p-value, signed by the log fold change (R: addZScores()).

    Parameters
    ----------
    res : pandas.DataFrame (rows = genes)
        A DE table with the columns ``pvalue``, ``padj`` and ``log2FoldChange``.

    Returns
    -------
    pandas.DataFrame
        A copy of ``res`` with ``Z`` and ``Za`` (two-sided normal quantiles; 0 where the p-value is missing).
    """
    res = res.copy()
    z = -norm.ppf(res["pvalue"].to_numpy(dtype=float) / 2); z[~np.isfinite(z)] = 0
    za = -norm.ppf(res["padj"].to_numpy(dtype=float) / 2); za[~np.isfinite(za)] = 0
    sgn = np.sign(res["log2FoldChange"].to_numpy(dtype=float))
    res["Z"] = z * sgn; res["Za"] = za * sgn
    return res


def deseq2_wald(cm: pd.DataFrame, meta_ct: pd.DataFrame, X: pd.DataFrame, cvec: np.ndarray, independent_filtering: bool = False, cooks_cutoff: bool = False,
                n_cpus: int = 1) -> pd.DataFrame:
    """DESeq2's Wald test of a numeric contrast on a given design matrix, through pydeseq2 (R: estimateDEForTypeDESeq()).

    Parameters
    ----------
    cm : pandas.DataFrame (rows = genes, columns = samples)
        Integer pseudobulk counts of one cell type.
    meta_ct : pandas.DataFrame (rows = samples)
        The sample table; must hold the columns of ``cm`` (passed to pydeseq2 as metadata).
    X : pandas.DataFrame (rows = samples, columns = coefficients)
        The design matrix; rows must include the columns of ``cm``.
    cvec : numpy.ndarray, one weight per column of ``X``
        The contrast tested.
    independent_filtering : bool, default False
        Apply DESeq2's independent filtering to the adjusted p-values.
    cooks_cutoff : bool, default False
        Refit and filter outliers by Cook's distance.
    n_cpus : int, default 1
        Processes used by pydeseq2.

    Returns
    -------
    pandas.DataFrame (rows = genes)
        ``baseMean``, ``log2FoldChange``, ``lfcSE``, ``stat``, ``pvalue`` and ``padj``.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    counts = cm.T.astype(int); counts.index = counts.index.astype(str)
    design = X.loc[counts.index].astype(float); design.columns = [str(c) for c in design.columns]
    dds = DeseqDataSet(counts=counts, metadata=meta_ct.loc[counts.index], design=design, refit_cooks=bool(cooks_cutoff), quiet=True, n_cpus=n_cpus)
    dds.deseq2()
    st = DeseqStats(dds, contrast=np.asarray(cvec, dtype=float), cooks_filter=bool(cooks_cutoff), independent_filter=bool(independent_filtering), quiet=True, n_cpus=n_cpus)
    st.summary()
    res = st.results_df.copy()
    res = res[["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]]
    return res


@dataclass
class DEResults:
    """Differential expression per cell type, from ``de_per_cell_type()``.

    Attributes
    ----------
    results : dict of str to pandas.DataFrame
        Cell type -> one row per gene, by p-value: ``Gene``, ``baseMean``, ``log2FoldChange``, ``lfcSE``, ``stat``,
        ``pvalue``, ``padj``, ``Z``, ``Za``, ``CellFrac`` (detection in the type's cells) and ``SampleFrac`` (fraction of
        samples with counts).
    counts : dict of str to pandas.DataFrame (n_genes x n_samples)
        Cell type -> the pseudobulk counts tested.
    skipped : pandas.DataFrame
        The cell types not tested, with columns ``celltype`` and ``reason``.
    design : Design
        The design tested.
    settings : dict
        The test, the engine and the filter settings used.
    """
    results: dict               # cell type -> DataFrame (Gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Z, Za, CellFrac, SampleFrac)
    counts: dict                # cell type -> the pseudobulk genes x samples table
    skipped: pd.DataFrame
    design: Design
    settings: dict

    def table(self) -> pd.DataFrame:
        """All cell types in one long table.

        Returns
        -------
        pandas.DataFrame
            The rows of ``results`` with a ``celltype`` column; empty when no cell type was tested.
        """
        parts = [r.assign(celltype=ct) for ct, r in self.results.items()]
        return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()

    def counts_table(self, alpha: float = 0.05) -> pd.DataFrame:
        """Per cell type the number of genes tested and the number at an adjusted p-value below `alpha`, sorted by the latter.

        Parameters
        ----------
        alpha : float in (0, 1), default 0.05
            Threshold on the adjusted p-value.

        Returns
        -------
        pandas.DataFrame
            Columns ``celltype``, ``n_genes`` (genes with an adjusted p-value) and ``n_de``.
        """
        rows = [dict(celltype=ct, n_genes=int(r["padj"].notna().sum()), n_de=int((r["padj"] < alpha).sum())) for ct, r in self.results.items()]
        return pd.DataFrame(rows).sort_values("n_de", ascending=False).reset_index(drop=True) if rows else pd.DataFrame(columns=["celltype", "n_genes", "n_de"])

    def __repr__(self):
        n = {ct: int((r["padj"] < 0.05).sum()) for ct, r in self.results.items()}
        return f"DEResults({len(self.results)} cell types, {len(self.skipped)} skipped; genes at padj < 0.05: {n})"


def de_per_cell_type(counts, gene_names, sample_of_cell, cell_type_of_cell, design: Design, meta: pd.DataFrame, test: str = "DESeq2.Wald", min_cell_frac: float = 0.05,
                     min_cell_count: int = 10, min_samp_per_level: int = 3, independent_filtering: bool = False, cooks_cutoff: bool = False, n_cpus: int = 1,
                     verbose: bool = False) -> DEResults:
    """Differential expression per cell type between the contrast's endpoints of `design` (R: estimateDEPerCellType()).

    Parameters
    ----------
    counts : scipy.sparse matrix or array (n_genes x n_cells)
        Raw counts.
    gene_names : sequence of str
        One name per row of ``counts``.
    sample_of_cell : array-like, one value per cell (column order of ``counts``)
        Sample of each cell; NaN excludes the cell.
    cell_type_of_cell : array-like, one value per cell
        Cell type of each cell; NaN excludes the cell.
    design : Design
        From ``build_design()``: the design matrix ``F`` and the contrast tested.
    meta : pandas.DataFrame (rows = samples)
        The sample table; the design's samples in it are used.
    test : {"DESeq2.Wald", "limma-voom"}, default "DESeq2.Wald"
        ``"DESeq2.Wald"`` (any case; run through pydeseq2, the optional ``de`` extra) or ``"limma-voom"`` (native: TMM, voom,
        empirical Bayes, as R's limma; a grouping term ``(1 | g)`` of the formula enters as an intra-block correlation).
    min_cell_frac : float, default 0.05
        Keep, per cell type, the genes detected in at least this fraction of its cells.
    min_cell_count : int, default 10
        Fewest cells of the type for a sample to enter its test.
    min_samp_per_level : int, default 3
        Two-level contrasts: skip a cell type with fewer samples than this at either compared level.
    independent_filtering : bool, default False
        Apply DESeq2's independent filtering to the adjusted p-values.
    cooks_cutoff : bool, default False
        Refit and filter outliers by Cook's distance.
    n_cpus : int, default 1
        Processes used by pydeseq2.
    verbose : bool, default False
        Print a line per cell type tested.

    Returns
    -------
    DEResults
        ``results`` (per cell type, one row per gene), ``counts``, ``skipped`` (with reasons), ``design`` and ``settings``.
    """
    tl_ = test.lower()
    if tl_ not in ("deseq2", "deseq2.wald", "limma-voom"):
        raise ValueError("test must be 'DESeq2.Wald' (through pydeseq2) or 'limma-voom' (native)")
    limma = tl_ == "limma-voom"
    if limma:
        from .limma import limma_voom
    samples = [s for s in design.F.index if s in meta.index]
    pb = pseudobulk_counts_per_type(counts, gene_names, sample_of_cell, cell_type_of_cell, samples, min_cell_count, min_cell_frac)
    results = {}; cms = {}; skipped = []; block_cor = {}
    for ct, (cm, cell_frac) in pb.items():
        samp = list(cm.columns)
        if len(samp) < 3:
            skipped.append((ct, "fewer than 3 samples with enough cells")); continue
        F = design.F.loc[samp]; cF = design.contrast.reindex(F.columns).fillna(0.0).to_numpy(dtype=float)
        keep = np.abs(F.to_numpy(dtype=float)).sum(axis=0) > 1e-12
        if np.any(np.abs(cF[~keep]) > 1e-12):
            skipped.append((ct, "contrast involves a level absent in this cell type")); continue
        X = F.loc[:, keep]; cvec = cF[keep]
        if not is_estimable(X.to_numpy(dtype=float), cvec) or X.shape[1] >= X.shape[0]:
            skipped.append((ct, "contrast not estimable or no residual degrees of freedom")); continue
        if design.target is not None:
            g = meta.loc[samp, design.tested].astype(str).to_numpy(); n_lev = {lv: int((g == lv).sum()) for lv in (design.reference, design.target)}
            if min(n_lev.values()) < min_samp_per_level:
                skipped.append((ct, f"fewer than {min_samp_per_level} samples at a compared level ({n_lev})")); continue
        if verbose:
            print(f"Running DE for cell type: {ct} ({cm.shape[0]} genes, {len(samp)} samples)")
        if limma:   # a grouping term (1 | g): a random intercept per level through the intra-block correlation (R: duplicateCorrelation)
            block = meta.loc[samp, design.block_vars[0]].astype(str).to_numpy() if design.block_vars else None
            res = limma_voom(cm, X, cvec, block=block); rho = res.attrs.get("block_correlation", np.nan)
            if np.isfinite(rho):
                block_cor[ct] = rho
        else:
            res = deseq2_wald(cm, meta.loc[samp], X, cvec, independent_filtering, cooks_cutoff, n_cpus)
        res = add_z_scores(res)
        res.insert(0, "Gene", res.index.astype(str))
        res["CellFrac"] = cell_frac.reindex(res.index).to_numpy()
        res["SampleFrac"] = (cm.loc[res.index] > 0).mean(axis=1).to_numpy()
        res = res.sort_values("pvalue", kind="stable")
        results[ct] = res.reset_index(drop=True); cms[ct] = cm
    return DEResults(results=results, counts=cms, skipped=pd.DataFrame(skipped, columns=["celltype", "reason"]), design=design,
                     settings=dict(test="limma-voom" if limma else "DESeq2.Wald", engine="cacoa.limma" if limma else "pydeseq2",
                                   block_correlation=block_cor, min_cell_frac=min_cell_frac, min_cell_count=min_cell_count, min_samp_per_level=min_samp_per_level,
                                   independent_filtering=independent_filtering, cooks_cutoff=cooks_cutoff))
