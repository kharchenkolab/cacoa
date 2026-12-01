"""Cell-type expression shifts with the per-gene statistic gsd (R: celltype_gsd.R, gsdShiftsPerCellType()): every cell type is
tested as one neighborhood by the cluster-free kernel (statistic "gsd": per gene the contrast of the normalized profile values
over the samples, standardized by a moderated error from the sampling-noise model and the residual variance, the gene z-scores
combined adaptively over powers), with exact relabeling p-values (BH-adjusted across cell types, and family-wise by the maximum
statistic). The magnitudes (the total shift, the standardized shift, the breadth), their jackknife errors and the per-gene
z-scores come from the same profiles, noise model and samples.

The noise curves use the core's exact smoother (R: noise.smoother = "core") and the relabelings the core's generator (R:
draws = "core"); with those options and the same seeds R gives the same results.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations

import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import _core
from .model import Design
from .noise import NoiseCurves, fit_noise_curves, poisson_table
from .plan import Plan, build_plan
from .shifts import bh_adjust, corrected_jackknife_se, induce_permutation, squared_distance_linear_var, test_label


# ---- per-gene fits and magnitudes --------------------------------------------------------------------------------------

def _reduce_design(F, cF):
    """Drop empty and aliased columns (R: qr() with pivoting); None when the contrast involves a dropped column."""
    keep = np.abs(F).sum(axis=0) > 1e-12; F = F[:, keep]; cF = cF[keep]
    if F.shape[1] == 0:
        return None
    from scipy.linalg import qr
    _, R, piv = qr(F, mode="economic", pivoting=True)
    d = np.abs(np.diag(R)); rank = int((d > 1e-7 * d[0]).sum()) if d.size else 0
    if rank < F.shape[1]:
        kp = np.sort(piv[:rank])
        if np.any(np.abs(np.delete(cF, kp)) > 0):
            return None
        F = F[:, kp]; cF = cF[kp]
    return F, cF, rank


def gsd_gene_fit(x, v, tau2, F, cF, d0: float = 3):
    """Per-gene contrast estimates of one cell type (R: gsdGeneFit()): x, v genes x present samples, tau2 per gene, F present
    samples x columns, cF the contrast; beta, the moderated error (prior d0), z, the residual sum of squares and df.

    Parameters
    ----------
    x : numpy.ndarray (n_genes x n_samples)
        Normalized profile values of the cell type's present samples.
    v : numpy.ndarray (n_genes x n_samples)
        Sampling variance of each value (from the noise model).
    tau2 : numpy.ndarray, one value per gene
        Gene-wise extra variance of the noise model.
    F : numpy.ndarray (n_samples x columns)
        The design rows of the present samples; empty and aliased columns are dropped.
    cF : numpy.ndarray, one weight per column of ``F``
        The contrast.
    d0 : float, default 3
        Prior degrees of freedom of the moderated variance.

    Returns
    -------
    dict or None
        ``beta``, ``se``, ``z`` and ``rss`` per gene, ``df`` and ``c`` (c'(F'F)^-1 c); None when the contrast involves a
        dropped column or no residual degree of freedom remains.
    """
    r = _reduce_design(np.asarray(F, dtype=float), np.asarray(cF, dtype=float))
    if r is None:
        return None
    F, cF, rank = r
    n = F.shape[0]
    if n - rank < 1:
        return None
    XtXi = np.linalg.inv(F.T @ F)
    a = F @ XtXi @ cF; cc = float(cF @ XtXi @ cF); df = n - rank
    beta = x @ a
    H = F @ XtXi @ F.T; E = x - (x @ H)
    rss = (E ** 2).sum(axis=1)
    m = (v + tau2[:, None]) @ (a ** 2)
    s2 = (d0 * m + cc * rss) / (d0 + df)
    se = np.sqrt(s2)
    return dict(beta=beta, se=se, z=beta / se, rss=rss, df=df, c=cc)


def gsd_magnitudes(f, vbar, breadth: bool = True) -> np.ndarray:
    """(total, std, n.eff) from a fit (R: gsdMagnitudes()): the bias-corrected summed squared change, the same over the summed
    donor-level variance, and the effective number of changed genes.

    Parameters
    ----------
    f : dict or None
        A fit of ``gsd_gene_fit()``; None gives NaNs.
    vbar : numpy.ndarray, one value per gene
        Mean sampling variance of each gene over the samples.
    breadth : bool, default True
        Compute the effective number of changed genes; False leaves it NaN.

    Returns
    -------
    numpy.ndarray (3)
        Total shift, standardized shift and effective number of changed genes.
    """
    if f is None:
        return np.array([np.nan, np.nan, np.nan])
    s2 = f["rss"] / f["df"]; num = f["beta"] ** 2 - f["c"] * s2
    ne = np.nan
    if breadth:
        v = f["se"] ** 2; b2 = np.sum(f["beta"] ** 2 - v); b4 = np.sum(f["beta"] ** 4 - 6 * f["beta"] ** 2 * v + 3 * v ** 2)
        if b2 > 0 and b4 > 0:
            ne = min(b2 ** 2 / b4, len(num))
    return np.array([np.sum(num), np.sum(num) / max(np.sum(s2 - vbar), 0.1 * np.sum(s2)), ne])


def gsd_linear_var(x, F, cF, beta) -> float:
    """First-order variance of the total shift from the residuals of the fit (R: gsdLinearVar()).

    Parameters
    ----------
    x : numpy.ndarray (n_genes x n_samples)
        Normalized profile values.
    F : numpy.ndarray (n_samples x columns)
        The design rows of the samples.
    cF : numpy.ndarray, one weight per column of ``F``
        The contrast.
    beta : numpy.ndarray, one value per gene
        The contrast estimates (``gsd_gene_fit()["beta"]``).

    Returns
    -------
    float
        NaN when the contrast is not estimable or fewer than 3 residual degrees of freedom remain.
    """
    r = _reduce_design(np.asarray(F, dtype=float), np.asarray(cF, dtype=float))
    if r is None:
        return np.nan
    F, cF, rank = r
    nu = F.shape[0] - rank
    if nu < 3:
        return np.nan
    XtXi = np.linalg.inv(F.T @ F); a = F @ XtXi @ cF; H = F @ XtXi @ F.T
    E = x - x @ H                       # genes x samples
    return squared_distance_linear_var(E.T @ E, E.T @ beta, a, np.diag(H), nu)


def gsd_winsorize(x, v, tau2, k: float) -> np.ndarray:
    """Label-free winsorization of each gene's sample values at the median +- k max(sqrt(v + tau2), MAD sd) (R: gsdWinsorize()).

    Parameters
    ----------
    x : numpy.ndarray (n_genes x n_samples)
        Normalized profile values of the cell type's present samples.
    v : numpy.ndarray (n_genes x n_samples)
        Sampling variance of each value (from the noise model).
    tau2 : numpy.ndarray, one value per gene
        Gene-wise extra variance of the noise model.
    k : float
        Threshold in robust standard deviations.

    Returns
    -------
    numpy.ndarray (n_genes x n_samples)
        The winsorized values.
    """
    med = np.median(x, axis=1); mad = 1.4826 * np.median(np.abs(x - med[:, None]), axis=1)
    sd = np.maximum(np.sqrt(v + tau2[:, None]), mad[:, None])
    return np.minimum(np.maximum(x, (med[:, None] - k * sd)), med[:, None] + k * sd)


# ---- the test ------------------------------------------------------------------------------------------------------------

@dataclass
class GsdShifts:
    """The gsd test per cell type, from ``gsd_shifts_per_cell_type()`` (R: gsdShiftsPerCellType()).

    Attributes
    ----------
    results : pandas.DataFrame
        One row per tested cell type (effect ``"shift"``), in the long format of the distance test: ``estimate`` (total
        shift), ``estimate.norm`` (standardized shift), ``se.jk``, ``statistic``, ``p``, ``padj``, ``p.fwer``, plan details,
        plus ``n.genes``, ``n.eff`` (breadth) and ``se.jk.norm``.
    global_p : pandas.DataFrame
        The max-statistic p-value across cell types (one row).
    genes : dict of str to pandas.DataFrame
        Cell type -> per gene ``gene``, ``beta`` (change in log10 expression), ``se`` and ``z``, by decreasing ``|z|``.
    influence : dict of str to pandas.DataFrame (rows = samples, columns = cell types), optional
        ``"shift"`` (standardized) and ``"shift.total"``: the change of the magnitude when the sample is left out; None
        without ``influence``.
    null_magnitudes : dict of str to pandas.DataFrame (rows = relabelings, columns = cell types), optional
        ``"total"`` and ``"std"`` magnitudes on ``n_null`` relabelings; None when ``n_null`` is 0.
    skipped : pandas.DataFrame
        Columns ``test``, ``celltype`` and ``reason``.
    noise_curves : NoiseCurves
        The sampling-noise model used.
    design : Design
        The design tested.
    settings : dict
        The settings of the call, including the resolved scheme and the seeds.
    perm_stats : numpy.ndarray (relabelings x cell types), optional
        The relabeled statistics of all cell types; None unless ``return_perm_stats``.
    """
    results: pd.DataFrame          # one row per tested cell type (effect "shift")
    global_p: pd.DataFrame
    genes: dict                    # cell type -> DataFrame (gene, beta, se, z), by |z|
    influence: dict | None         # "shift" and "shift.total": samples x cell types leave-one-out changes
    null_magnitudes: dict | None   # "total", "std": relabelings x cell types
    skipped: pd.DataFrame
    noise_curves: NoiseCurves
    design: Design
    settings: dict
    perm_stats: np.ndarray | None = None

    def __repr__(self):
        return f"GsdShifts({len(self.results)} cell types tested, {len(self.skipped)} skipped; {self.settings['scheme']} relabelings)\n" + repr(self.results)


def _csc_parts(cm: sp.csc_matrix):
    return (np.ascontiguousarray(cm.data, dtype=np.float64), np.ascontiguousarray(cm.indices, dtype=np.int32), np.ascontiguousarray(cm.indptr, dtype=np.int32), cm.shape[0], cm.shape[1])


def _i32(a):
    return np.ascontiguousarray(np.asarray(a, dtype=np.int32))


def _block_nuisance(meta_s: pd.DataFrame, bv: list) -> np.ndarray:
    """Treatment-coded columns of the block variables (R: model.matrix(~ ., factors)[, -1])."""
    cols = []
    for v in bv:
        levels = sorted(meta_s[v].astype(str).unique())
        for l in levels[1:]:
            cols.append((meta_s[v].astype(str) == l).to_numpy(dtype=float))
    return np.column_stack(cols) if cols else np.zeros((len(meta_s), 0))


def gsd_shifts_per_cell_type(counts: sp.spmatrix, gene_names, sample_of_cell, cell_type_of_cell, design: Design, meta: pd.DataFrame, lib,
                             min_cells_per_sample: int = 5, min_samp_per_level: int = 2, neighbourhood_gene_frac: float = 0.05, permutation: str = "auto",
                             n_permutations: int = 999, block_vars=None, seed: int | None = None, seed_null: int | None = None, robust: str = "none",
                             winsor_k: float = 3, gsd_d0: float = 3, influence: bool = True, n_null: int = 99, n_cores: int = 1,
                             noise_curves: NoiseCurves | None = None, return_perm_stats: bool = False) -> GsdShifts:
    """The gsd test per cell type, as described in the module.

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts of the tested genes.
    gene_names : sequence of str
        One name per row of ``counts``.
    sample_of_cell : array-like, one value per cell (column order of ``counts``)
        Sample of each cell; NaN, or a sample not in the design and ``meta``, excludes the cell.
    cell_type_of_cell : array-like, one value per cell
        Cell type of each cell; NaN excludes the cell.
    design : Design
        From ``build_design()``: the design matrix, the contrast and the grouping terms.
    meta : pandas.DataFrame (rows = samples)
        The sample table; the design's samples in it that have cells are used (at least 4).
    lib : array-like, one value per cell
        Library size of each cell over all genes (not only the rows of ``counts``).
    min_cells_per_sample : int, default 5
        Fewest cells of a type in a sample for the sample to enter that type's test.
    min_samp_per_level : int, default 2
        Two-level contrasts: fewest present samples per compared level for a cell type (and a relabeling) to be tested.
    neighbourhood_gene_frac : float in [0, 1), default 0.05
        Test, per cell type, the genes detected in at least this fraction of its cells.
    permutation : str, default "auto"
        Relabeling scheme: ``"auto"``, ``"block"`` or ``"freedman-lane"`` (see ``build_plan()``).
    n_permutations : int, default 999
        Number of relabelings (all of them when fewer distinct ones exist).
    block_vars : list of str, optional
        Columns of ``meta`` defining exchange cells (also nuisance factors of the magnitudes); None uses the design's
        grouping terms.
    seed : int, optional
        Seed of the relabelings and of the noise-curve fit (the core's generator); None draws one at random.
    seed_null : int, optional
        Seed of the relabelings of the magnitudes' null band; None uses ``seed + 1``.
    robust : str, default "none"
        ``"none"`` or ``"winsor"`` (label-free winsorization of each gene's sample values at ``winsor_k`` robust sd).
    winsor_k : float, default 3
        Winsorization threshold, used with ``robust="winsor"``.
    gsd_d0 : float, default 3
        Prior degrees of freedom of the moderated variance.
    influence : bool, default True
        Jackknife standard errors and leave-one-sample-out changes of the magnitudes.
    n_null : int, default 99
        Number of block relabelings at which the magnitudes are also computed (the null band); 0 skips.
    n_cores : int, default 1
        Threads of the core's kernel.
    noise_curves : NoiseCurves, optional
        A sampling-noise model fitted at the same scale (the median library size of the used cells); None fits one.
    return_perm_stats : bool, default False
        Keep the relabeled statistics (``perm_stats``).

    Returns
    -------
    GsdShifts
        ``results`` (one row per tested cell type), ``global_p``, per-gene ``genes`` tables, ``influence``,
        ``null_magnitudes``, ``skipped``, ``noise_curves`` and ``settings``.
    """
    if robust not in ("none", "winsor"):
        raise ValueError("robust must be 'none' or 'winsor'")
    if seed is None:
        seed = int(np.random.default_rng().integers(1, 2 ** 31 - 1))
    if seed_null is None:
        seed_null = seed + 1
    block_vars = list(design.block_vars) if block_vars is None else list(block_vars)
    spc = pd.Series(sample_of_cell).astype(object).to_numpy(); cg = pd.Series(cell_type_of_cell).astype(object).to_numpy()
    samples = [s for s in design.F.index if s in meta.index and s in set(map(str, spc[pd.notna(spc)]))]
    if len(samples) < 4:
        raise ValueError("fewer than 4 samples shared by the design and the cells")
    sidx = {s: i for i, s in enumerate(samples)}
    cells = np.flatnonzero([pd.notna(s) and str(s) in sidx and pd.notna(t) for s, t in zip(spc, cg)])
    cm = sp.csc_matrix(counts)[:, cells]; lib = np.asarray(lib, dtype=float)[cells]
    soc = _i32([sidx[str(s)] for s in spc[cells]])
    types = sorted(str(t) for t in set(cg[cells]))
    tcode = np.array([types.index(str(t)) for t in cg[cells]])
    units = [_i32(np.flatnonzero(tcode == k)) for k in range(len(types))]
    n_s = len(samples); B = int(n_permutations)
    scale = float(np.median(lib[lib > 0]))
    data, indices, indptr, n_genes, n_cells = _csc_parts(cm)
    meta_s = meta.loc[samples]
    # ---- the kernel (R: clusterFreeExpressionShifts(statistic = "gsd")) ----
    gplan = build_plan(design, meta, scheme=permutation, block_vars=block_vars, n_permutations=B, max_enumerate=B, samples=samples)
    P_global = gplan.draw(seed)
    Fd = design.F.loc[samples].to_numpy(dtype=float); cF = design.contrast.reindex(design.F.columns).fillna(0.0).to_numpy(dtype=float)
    level_code = np.full(n_s, -1, dtype=np.int32)
    if design.target is not None:
        g = meta_s[design.tested].astype(str).to_numpy()
        level_code = np.where(meta_s[design.tested].isna(), -1, np.where(g == design.reference, 1, np.where(g == design.target, 2, 0))).astype(np.int32)
    if noise_curves is None:
        noise_curves = fit_noise_curves(cm, lib, soc, units, scale, n_units=len(units), min_n_obs_per_samp=min_cells_per_sample, seed=seed)
    elif abs(noise_curves.scale - scale) > 1e-8 * scale:
        raise ValueError("noise_curves were fitted at a different scale")
    prof_opts = noise_curves.profile_options(dist=1, tau=True, unit_detection=neighbourhood_gene_frac)
    fl_norm = 0 if gplan.crosses_levels else 3
    gsd_opts = dict(mode=2, gamma=0.0, d0=float(gsd_d0), winsor_k=float(winsor_k) if robust == "winsor" else 0.0, fl_norm=fl_norm, symmetric=1)
    options = dict(freedman_lane=gplan.scheme == "freedman-lane", bias_correct=True, n_cores=int(n_cores), robust=0, robust_k=1.345,
                   z_grid=np.ascontiguousarray(np.round(np.arange(-6, 25 + 1e-9, 0.02), 10)), keep_perm=True, average=False, vectorize=True, standardize=True)
    pairs = np.asfortranarray(np.array(list(combinations(range(n_s), 2)), dtype=np.int32).reshape(-1, 2))
    kr = _core.cluster_free_shift_stream(data, indices, indptr, n_genes, n_cells, soc, units, int(min_cells_per_sample), "cor", True, pairs, n_s,
                                         np.asfortranarray(Fd), np.ascontiguousarray(cF), _i32(level_code), int(min_samp_per_level), _i32(gplan.stratum),
                                         _i32(gplan.in_set), np.asfortranarray((P_global + 1).astype(np.int32)), options, None, prof_opts,
                                         np.ascontiguousarray(lib), gsd_opts, False)
    stat = np.asarray(kr["stat"], dtype=float); p = np.asarray(kr["p"], dtype=float); n_perm = np.asarray(kr["n_perm"], dtype=float); nsamp = np.asarray(kr["n"])
    ex = bool(gplan.exhaustive)
    if ex:   # enumerated relabelings include the identity: the kernel's (ge + 1) / (B + 1) becomes the exact ge / B
        p = np.where(n_perm > 0, np.maximum(p * (n_perm + 1) - 1, 1) / np.maximum(n_perm, 1), p)
    P = np.asarray(kr["perm"], dtype=float)   # relabelings x cell types
    tested = np.isfinite(stat) & np.isfinite(p)
    # ---- max-statistic across cell types on the permutation-standardized statistics ----
    with np.errstate(all="ignore"), warnings.catch_warnings():   # untested cell types: all-NaN columns
        warnings.simplefilter("ignore", RuntimeWarning)
        mu = np.nanmean(P, axis=0); sdv = np.nanstd(P, axis=0, ddof=1)
    sdv[~np.isfinite(sdv) | (sdv <= 0)] = np.nan
    Zp = (P - mu) / sdv; zo = (stat - mu) / sdv
    zt = Zp[:, tested]
    with np.errstate(all="ignore"):
        mx = np.array([np.nan if np.all(np.isnan(r)) else np.nanmax(r) for r in zt]) if zt.shape[1] else np.full(zt.shape[0], np.nan)
    mx = mx[np.isfinite(mx)]
    p_fwer = np.array([np.nan if not np.isfinite(z) else (max(np.sum(mx >= z), 1) / len(mx) if ex else (1 + np.sum(mx >= z)) / (1 + len(mx))) for z in zo])
    padj = np.full(len(types), np.nan); padj[tested] = bh_adjust(p[tested])
    # ---- magnitudes, jackknife and per-gene z from the same profiles ----
    t = poisson_table()
    opts = dict(scale=scale, dist=2, noise=True, tau=True, correct=False, unit_detection=float(neighbourhood_gene_frac), mu_grid=np.ascontiguousarray(noise_curves.mu_grid),
                phi=np.ascontiguousarray(noise_curves.phi), tau2=np.ascontiguousarray(noise_curves.tau2), lam_grid=np.ascontiguousarray(t["lam_grid"]),
                s_grid=np.ascontiguousarray(t["s_grid"]), V1=np.asfortranarray(t["V1"]))
    prof = _core.cf_unit_profiles(data, indices, indptr, n_genes, n_cells, soc, units, np.ascontiguousarray(lib), n_s, int(min_cells_per_sample),
                                  np.asfortranarray(np.array([[0, 1]], dtype=np.int32)), opts)
    gene_names = list(gene_names)
    # the test's design plus the block variables not in it as nuisance factors (the magnitudes)
    formula_vars = set(__import__("re").findall(r"[A-Za-z_.][A-Za-z0-9_.]*", design.formula.split("~", 1)[1]))
    bv = [v for v in block_vars if v in meta.columns and v not in formula_vars]
    Fm, cFm = Fd, cF
    if bv:
        mm = _block_nuisance(meta_s, bv)
        Fm2 = np.column_stack([Fd, mm]); cFm2 = np.concatenate([cF, np.zeros(mm.shape[1])])
        from .shifts import is_estimable
        if is_estimable(Fm2, cFm2):
            Fm, cFm = Fm2, cFm2
    K = len(types)
    mag = np.full((K, 5), np.nan); ng = np.zeros(K, dtype=int)
    infl = np.full((n_s, K), np.nan); infl_tot = np.full((n_s, K), np.nan); gt = {}
    P0 = None
    if n_null > 0:
        pl0 = build_plan(design, meta, scheme="block", block_vars=block_vars, n_permutations=int(n_null), max_enumerate=0, samples=samples)
        P0 = pl0.draw(seed_null)
    null_total = np.full((0 if P0 is None else P0.shape[1], K), np.nan); null_std = null_total.copy()
    Pg = gplan.draw() if ex else None
    rows_key = ["\r".join(f"{v:.17g}" for v in r) for r in Fd]
    floors = np.full(K, np.nan); swaps = np.zeros(K, dtype=bool); n_dist = np.full(K, np.nan)
    for k in range(K):
        pres = np.asarray(prof[k]["present"])
        if not tested[k] or len(pres) < 2:
            continue
        try:
            sub_plan = build_plan(design, meta, scheme=permutation, block_vars=block_vars, n_permutations=B, max_enumerate=0, samples=[samples[i] for i in pres])
        except Exception:
            continue
        swaps[k] = bool(sub_plan.label_swap)
        if not ex:
            n_dist[k] = sub_plan.n_distinct; continue
        fl = gplan.scheme == "freedman-lane"
        if fl:
            keys = [",".join(map(str, induce_permutation(Pg[:, b], pres, gplan))) for b in range(Pg.shape[1])]; obs = ",".join(map(str, range(len(pres))))
        else:
            keys = ["\n".join(rows_key[i] for i in Pg[pres, b]) for b in range(Pg.shape[1])]; obs = "\n".join(rows_key[i] for i in pres)
        floors[k] = (1 + int(gplan.label_swap)) * sum(1 for kk in keys if kk == obs) / len(keys)
        n_dist[k] = len(set(keys))
    one = tested & np.isfinite(n_dist) & (n_dist <= 1)
    if one.any():
        tested[one] = False; padj[:] = np.nan; padj[tested] = bh_adjust(p[tested])
    for k in range(K):
        pr = prof[k]; pres = np.asarray(pr["present"])
        if not tested[k] or len(pres) < 3:
            continue
        x = np.asarray(pr["x"])[:, pres]; v = np.asarray(pr["v"])[:, pres]; t2 = np.asarray(pr["tau2"], dtype=float)
        if robust == "winsor":
            x = gsd_winsorize(x, v, t2, winsor_k)
        f = gsd_gene_fit(x, v, t2, Fd[pres], cF, gsd_d0)
        Fk = Fm[pres]; fm = gsd_gene_fit(x, v, t2, Fk, cFm, gsd_d0)
        if f is None or fm is None:
            continue
        vbar = v.mean(axis=1); mag[k, :3] = gsd_magnitudes(fm, vbar); ng[k] = x.shape[0]
        gn = [gene_names[i] for i in np.asarray(pr["genes"])]
        o = np.argsort(-np.abs(f["z"]), kind="stable")
        gt[types[k]] = pd.DataFrame(dict(gene=np.array(gn)[o], beta=f["beta"][o], se=f["se"][o], z=f["z"][o]))
        if influence:
            jk = np.array([gsd_magnitudes(gsd_gene_fit(np.delete(x, i, 1), np.delete(v, i, 1), t2, np.delete(Fk, i, 0), cFm, gsd_d0), np.delete(v, i, 1).mean(axis=1), breadth=False)[:2]
                           for i in range(len(pres))])
            ok = np.all(np.isfinite(jk), axis=1); nj = int(ok.sum())
            if nj >= 3:
                se = np.sqrt((nj - 1) / nj * ((jk[ok] - jk[ok].mean(axis=0)) ** 2).sum(axis=0))
                v1 = gsd_linear_var(x, Fk, cFm, fm["beta"])
                den = max(np.sum(fm["rss"] / fm["df"] - vbar), 0.1 * np.sum(fm["rss"] / fm["df"]))
                mag[k, 3] = corrected_jackknife_se(se[0], v1); mag[k, 4] = corrected_jackknife_se(se[1], v1 / den ** 2)
                infl_tot[pres, k] = jk[:, 0]; infl[pres, k] = jk[:, 1]
        if P0 is not None:
            for bb in range(P0.shape[1]):
                fp = gsd_gene_fit(x, v, t2, Fm[P0[:, bb]][pres], cFm, gsd_d0)
                if fp is not None:
                    m0 = gsd_magnitudes(fp, vbar, breadth=False); null_total[bb, k] = m0[0]; null_std[bb, k] = m0[1]
    label = test_label(design); z975 = 1.959963984540054
    n_dist_rep = np.round(np.minimum(n_dist, np.inf if ex else B))
    p_floor = np.where(np.isfinite(floors), floors, np.where(np.isfinite(n_dist) & (n_dist <= B), (1 + swaps) / n_dist, 1 / (B + 1)))
    rows = pd.DataFrame({"test": label, "test.id": 1, "celltype": types, "effect": "shift", "estimate": mag[:, 0], "estimate.norm": mag[:, 1],
                         "se.jk": mag[:, 3], "ci.low": mag[:, 0] - z975 * mag[:, 3], "ci.high": mag[:, 0] + z975 * mag[:, 3], "statistic": stat, "p": p, "padj": padj,
                         "p.fwer": p_fwer, "n": nsamp, "n.ref": np.nan, "n.alt": np.nan, "scheme": gplan.scheme, "n.perm": int(gplan.n_permutations),
                         "n.perm.distinct": n_dist_rep, "p.floor": p_floor, "flags": "", "n.genes": ng, "n.eff": mag[:, 2], "se.jk.norm": mag[:, 4]})
    rows["flags"] = np.where(rows["p.floor"] > 0.05 / 10, "few-permutations", "")
    rows = rows[tested].reset_index(drop=True)
    skipped = pd.DataFrame([(label, types[k], "a single arrangement of its samples under the relabeling" if one[k] else "too few samples with enough cells")
                            for k in range(K) if not tested[k]], columns=["test", "celltype", "reason"])
    tt = [types[k] for k in range(K) if tested[k]]; ti = np.flatnonzero(tested)
    infl_out = dict(shift=pd.DataFrame(infl[:, ti] - mag[ti, 1], index=samples, columns=tt), **{"shift.total": pd.DataFrame(infl_tot[:, ti] - mag[ti, 0], index=samples, columns=tt)}) if influence else None
    null_out = dict(total=pd.DataFrame(null_total[:, ti], columns=tt), std=pd.DataFrame(null_std[:, ti], columns=tt)) if P0 is not None else None
    gp = pd.DataFrame(dict(test=[label], **{"test.id": [1]}, effect=["shift"], p=[np.nanmin(p_fwer[tested]) if tested.any() and np.any(np.isfinite(p_fwer[tested])) else np.nan]))
    return GsdShifts(results=rows, global_p=gp, genes=gt, influence=infl_out, null_magnitudes=null_out, skipped=skipped, noise_curves=noise_curves, design=design,
                     settings=dict(statistic="gsd", permutation=permutation, scheme=gplan.scheme, exhaustive=ex, n_permutations=B, seed=seed, seed_null=seed_null,
                                   block_vars=block_vars, min_cells_per_sample=min_cells_per_sample, min_samp_per_level=min_samp_per_level,
                                   neighbourhood_gene_frac=neighbourhood_gene_frac, robust=robust, winsor_k=winsor_k, gsd_d0=gsd_d0, influence=influence, scale=scale),
                     perm_stats=P if return_perm_stats else None)
