"""The cluster-free expression-shift map (R: clusterFreeExpressionShifts(statistic = "gsd"), scanShiftScales()): per
neighborhood of the cell graph the gsd statistic of the normalized sample profiles under the model's relabelings (the core's
stream kernel), the statistics scattered to the cells of the tested neighborhoods ("averaged"), p-values against the pooled
relabeled values of every cell, the permutation false-discovery rate, and the scan over diffusion scales (a cell's statistic is
its smallest pooled p over the scales, its q the pooled FDR of that quantity; the chosen scale is tested by relabeling).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import _core
from .graph import GraphLaplacian, Neighbourhoods, check_auto_scales, default_neighbourhood_size, diffusion_neighbourhood_lists, graph_neighbour_lists0, laplacian, random_order, resolve_scales, solve_kernel_beta
from .model import Design
from .noise import NoiseCurves, fit_noise_curves
from .plan import build_plan
from .shifts import bh_adjust

Z_GRID = np.round(np.arange(-6, 25 + 1e-9, 0.02), 10)


def _i32(a):
    return np.ascontiguousarray(np.asarray(a, dtype=np.int32))


def _csc_parts(cm):
    cm = sp.csc_matrix(cm)
    return (np.ascontiguousarray(cm.data, dtype=np.float64), np.ascontiguousarray(cm.indices, dtype=np.int32), np.ascontiguousarray(cm.indptr, dtype=np.int32), cm.shape[0], cm.shape[1])


def qnorm_upper(p) -> np.ndarray:
    """qnorm(p, lower.tail = FALSE) as R computes it (the core's lower-tail qnorm, negated); NaN where p is not finite.

    Parameters
    ----------
    p : float or array-like of float
        Upper-tail probabilities; clamped to [1e-300, 1 - 1e-16].

    Returns
    -------
    numpy.ndarray of float
        The upper-tail normal quantiles, of the shape of `p`.
    """
    p = np.asarray(p, dtype=float); out = np.full(p.shape, np.nan); ok = np.isfinite(p)
    out[ok] = -np.asarray(_core.qnorm(np.ascontiguousarray(np.minimum(np.maximum(p[ok], 1e-300), 1 - 1e-16))))
    return out


def pooled_permutation_p(stat, grid, hist) -> np.ndarray:
    """One-sided pooled permutation p from the kernel's histogram of the relabeled statistics of every cell (R:
    pooledPermutationP()).

    Parameters
    ----------
    stat : numpy.ndarray of float (n_cells,)
        Observed statistic per cell; large values are extreme.
    grid : numpy.ndarray of float (bins - 1,)
        Increasing bin edges of the histogram.
    hist : numpy.ndarray of float (rows x bins)
        Counts of the relabeled statistics per bin (column 0: below ``grid[0]``), summed over the rows.

    Returns
    -------
    numpy.ndarray of float (n_cells,)
        ``(1 + pooled relabeled values in the cell's bin or above) / (1 + all pooled values)``; NaN where `stat` is not finite.
    """
    z = np.asarray(stat, dtype=float); grid = np.asarray(grid, dtype=float); counts = np.asarray(hist, dtype=float).sum(axis=0)
    p = np.full(len(z), np.nan); N = counts.sum()
    if N == 0:
        return p
    cum = np.cumsum(counts[::-1])[::-1]
    ok = np.isfinite(z); k = np.searchsorted(grid, z[ok], side="right")   # the bin holding the cell's z (0: below grid[0])
    p[ok] = (cum[k] + 1) / (N + 1)
    return p


def permutation_fdr(stat, grid, hist):
    """Permutation FDR of a one-sided statistic from the pooled histogram: the expected null count at or above each
    threshold over the observed count, the q-value its running minimum (R: permutationFDR()).

    Parameters
    ----------
    stat : numpy.ndarray of float (n_cells,)
        Observed statistic per cell; large values are extreme.
    grid : numpy.ndarray of float (thresholds,)
        Increasing thresholds (the histogram's bin edges).
    hist : numpy.ndarray of float (relabelings x (thresholds + 1))
        Counts of the relabeled statistics per bin and relabeling (column 0: below ``grid[0]``).

    Returns
    -------
    q : numpy.ndarray of float (n_cells,)
        q-value per cell (NaN where `stat` is not finite).
    curve : pandas.DataFrame or None
        Per threshold ``threshold``, ``n_observed``, ``n_null`` (mean over relabelings) and ``fdr``; None when no value is finite.
    """
    s = np.asarray(stat, dtype=float); ok = np.isfinite(s); q = np.full(len(s), np.nan)
    if not ok.any():
        return q, None
    grid = np.asarray(grid, dtype=float); H = np.asarray(hist, dtype=float)
    cum = np.cumsum(H[:, ::-1], axis=1)[:, ::-1]
    n_null = cum[:, 1:].mean(axis=0)
    so = np.sort(s[ok]); n_obs = len(so) - np.searchsorted(so, grid, side="right")
    with np.errstate(all="ignore"):
        fdr = np.minimum(1, n_null / np.maximum(n_obs, 1))
    fdr[n_obs == 0] = np.nan
    run = np.where(np.isnan(fdr), 1, fdr); qmin = np.minimum.accumulate(run)
    k = np.searchsorted(grid, s[ok], side="right")
    q[ok] = np.where(k == 0, 1, qmin[np.maximum(k, 1) - 1])
    return q, pd.DataFrame(dict(threshold=grid, n_observed=n_obs, n_null=n_null, fdr=fdr))


def group_test_from_accum(kr: dict, levels: list, min_cells: int = 10) -> pd.DataFrame | None:
    """Exact group-level test of the per-cell statistics: the group mean against its relabeled values (R: groupTestFromAccum()).

    Parameters
    ----------
    kr : dict
        Output of the core's shift kernel run with groups: ``group_n``, ``group_obs``, ``group_sum`` and ``group_count``.
    levels : list of str
        The group labels, in the order of the kernel's group codes.
    min_cells : int, default 10
        Groups with fewer tested cells are not tested (NaN).

    Returns
    -------
    pandas.DataFrame or None
        One row per group: ``group``, ``n.tested``, ``mean.z``, ``p.perm`` (one-sided) and ``padj`` (BH); None when the kernel
        returned no group sums for these levels.
    """
    gn = np.asarray(kr.get("group_n", []), dtype=float)
    if gn.size == 0 or gn.size != len(levels):
        return None
    gobs = np.asarray(kr["group_obs"], dtype=float); gs = np.asarray(kr["group_sum"], dtype=float); gc = np.asarray(kr["group_count"], dtype=float)
    with np.errstate(all="ignore"):
        pm = gs / gc
    pm[gc == 0] = np.nan
    mean_obs = np.where(gn > 0, gobs / np.maximum(gn, 1), np.nan)
    p = np.full(len(levels), np.nan)
    for g in range(len(levels)):
        ok = np.isfinite(pm[:, g])
        if gn[g] < min_cells or not ok.any():
            continue
        p[g] = (np.sum(pm[ok, g] >= mean_obs[g] - 1e-12) + 1) / (ok.sum() + 1)
    return pd.DataFrame({"group": levels, "n.tested": gn.astype(int), "mean.z": mean_obs, "p.perm": p, "padj": bh_adjust(p)})


@dataclass
class ClusterFreeShifts:
    """The gsd shift statistic per cell of one neighborhood set (the output of `cluster_free_shifts()`).

    Attributes
    ----------
    stat : numpy.ndarray of float (n_cells,)
        The neighborhood statistic per cell (with ``post = "averaged"``, the mean over the tested neighborhoods containing it).
    p_value : numpy.ndarray of float (n_cells,)
        The cell's own relabeling p (exact when the relabelings are enumerated).
    p_pooled : numpy.ndarray of float (n_cells,)
        p against the pooled relabeled values of every cell (no floor).
    z_std : numpy.ndarray of float (n_cells,)
        The statistic standardized by its relabeled values (NaN where the cell is not tested).
    z_pooled : numpy.ndarray of float (n_cells,)
        Upper-tail normal z of `p_pooled`.
    z_adj : numpy.ndarray of float (n_cells,) or None
        Non-negative z of `p_adj`; None without adjustment.
    p_adj : numpy.ndarray of float (n_cells,) or None
        q-value per cell; None without adjustment.
    shifts : numpy.ndarray of float (n_cells,)
        The shift estimate (the mean squared per-gene z of the neighborhood; averaged over the tested neighborhoods with
        ``post = "averaged"``).
    n_samples : numpy.ndarray (n_cells,)
        Samples present in the cell's neighborhood.
    n_perm : numpy.ndarray of float (n_cells,)
        Relabelings under which the cell was tested.
    perm_hist : dict
        ``grid`` and ``hist``: the pooled histogram of the relabeled statistics.
    stats_perm : numpy.ndarray of float (relabelings x cells) or None
        Relabeled statistics, kept with ``return_perm=True``.
    group_test : pandas.DataFrame or None
        Group-level test (`group_test_from_accum()`) when groups were given.
    noise_curves : NoiseCurves
        The noise model used.
    fdr_curve : pandas.DataFrame or None
        The FDR curve of ``adjust_method = "perm-fdr"``.
    settings : dict
        The settings of the run.
    genes : GeneEvidence, optional
        Per-cell gene evidence (with ``keep_genes=True``); None otherwise.
    """
    stat: np.ndarray
    p_value: np.ndarray          # per-cell relabeling p
    p_pooled: np.ndarray
    z_std: np.ndarray            # the statistic standardized by its relabeled values
    z_pooled: np.ndarray
    z_adj: np.ndarray | None
    p_adj: np.ndarray | None
    shifts: np.ndarray           # the shift estimate (averaged over the tested neighborhoods when post = "averaged")
    n_samples: np.ndarray
    n_perm: np.ndarray
    perm_hist: dict
    stats_perm: np.ndarray | None
    group_test: pd.DataFrame | None
    noise_curves: NoiseCurves
    fdr_curve: pd.DataFrame | None
    settings: dict
    genes: "GeneEvidence | None" = None


@dataclass
class GeneEvidence:
    """Per cell and gene the contrast estimate of the shift map's gsd statistic, scattered from the tested neighborhoods to their
    cells: `beta` (cells x genes, the precision-weighted mean over the neighborhoods containing the cell), `prec` (the summed
    precision 1 / se^2) and `units` (the per-unit triplets as the kernel returned them).

    Attributes
    ----------
    beta : scipy.sparse.csr_matrix (n_cells x n_genes)
        Precision-weighted mean contrast estimate of each gene over the tested neighborhoods containing the cell.
    prec : scipy.sparse.csr_matrix (n_cells x n_genes)
        Summed precision 1 / se^2 over those neighborhoods (same sparsity as `beta`).
    units : pandas.DataFrame
        Per tested neighborhood and gene: ``unit`` (0-based center), ``gene`` (0-based index), ``beta`` and ``se``.
    genes : list of str, optional
        The gene of each column of ``beta`` / ``prec``.
    """
    beta: sp.csr_matrix
    prec: sp.csr_matrix
    units: pd.DataFrame
    genes: list | None = None   # the gene of each column (set by shift_map)

    def z(self) -> sp.csr_matrix:
        """beta times the square root of the precision: the cell's z-score of the gene's change.

        Returns
        -------
        scipy.sparse.csr_matrix (n_cells x n_genes)
            The z-scores (stored entries of `beta` only).
        """
        z = self.beta.copy(); z.data = z.data * np.sqrt(self.prec.data); return z


def scatter_gene_evidence(unit, gene, beta, se, cell_lists, n_cells: int, n_genes: int) -> GeneEvidence:
    """From the kernel's (unit, gene, beta, se) triplets, the cells x genes matrices of the precision-weighted mean change and the
    summed precision over the tested neighborhoods containing each cell (`cell_lists[u]`: the cells of unit u).

    Parameters
    ----------
    unit : numpy.ndarray of int (triplets,)
        0-based unit (center cell) of each triplet.
    gene : numpy.ndarray of int (triplets,)
        0-based gene index of each triplet.
    beta : numpy.ndarray of float (triplets,)
        Contrast estimate.
    se : numpy.ndarray of float (triplets,)
        Its standard error; triplets with non-finite or non-positive se (or non-finite beta) are dropped.
    cell_lists : list of array-like of int
        Per unit (indexed like `unit`) the 0-based cells it is scattered to.
    n_cells : int
        Number of cells (also the number of possible units).
    n_genes : int
        Number of genes.

    Returns
    -------
    GeneEvidence
        ``beta`` and ``prec`` (n_cells x n_genes) and the kept triplets as ``units``.
    """
    ok = np.isfinite(se) & (se > 0) & np.isfinite(beta)
    unit, gene, beta, se = unit[ok], gene[ok], beta[ok], se[ok]
    prec = 1.0 / (se ** 2)
    n_units = n_cells
    Wu = sp.csr_matrix((prec, (unit, gene)), shape=(n_units, n_genes)); Bu = sp.csr_matrix((beta * prec, (unit, gene)), shape=(n_units, n_genes))
    us = np.unique(unit)
    rows = np.concatenate([np.asarray(cell_lists[u], dtype=int) for u in us]) if len(us) else np.zeros(0, dtype=int)
    cols = np.concatenate([np.full(len(cell_lists[u]), u) for u in us]) if len(us) else np.zeros(0, dtype=int)
    M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_cells, n_units))   # cells x units membership
    W = sp.csr_matrix(M @ Wu); BW = sp.csr_matrix(M @ Bu); W.sort_indices(); BW.sort_indices()
    B = BW.copy(); B.data = BW.data / W.data
    return GeneEvidence(beta=B, prec=W, units=pd.DataFrame(dict(unit=unit, gene=gene, beta=beta, se=se)))


def cluster_free_shifts(counts, sample_codes, nn: list, design: Design, meta: pd.DataFrame, lib, samples: list, centres=None, nns_graph: list | None = None,
                        post: str = "averaged", centres_per_cell: int | None = 2, n_permutations: int = 199, seed: int = 1, max_enumerate: int = 0,
                        noise_curves: NoiseCurves | None = None, n_fit_units: int = 200, min_n_obs_per_samp: int = 3, min_samp_per_level: int = 2,
                        permutation: str = "auto", block_vars=None, neighbourhood_gene_frac: float = 0.05, gsd_d0: float = 3, gsd_symmetric: bool = True,
                        residual_scale: str | None = None, robust: str = "none", winsor_k: float = 3, groups=None, return_perm: bool = False, adjust: bool = True,
                        adjust_method: str = "perm-fdr", pooled_statistic: str = "standardized", z_grid=Z_GRID, n_cores: int = 1, keep_genes: bool = False) -> ClusterFreeShifts:
    """The gsd statistic per neighborhood unit (lists of 0-based cell indices; an empty list is not tested) of a genes x cells
    count matrix, under the relabelings of the design (the core's draws from `seed`), with the pooled p-values and the permutation
    FDR (R: clusterFreeExpressionShifts(statistic = "gsd")).

    Cells with a negative sample code are dropped and the lists re-indexed.

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts of the tested genes.
    sample_codes : numpy.ndarray of int (n_cells,)
        0-based index into `samples` per cell; -1: none.
    nn : list of array-like of int
        Per cell its neighborhood unit (0-based cell indices).
    design : Design
        The model.
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    lib : numpy.ndarray of float (n_cells,)
        Library size per cell (over all genes).
    samples : list of str
        Samples coded by `sample_codes`; rows of the design (at least 4).
    centres : array-like of int, optional
        Test only these units (0-based cells) and scatter each one's statistic to its cells (``post = "averaged"`` only); None
        chooses centers by `centres_per_cell`.
    nns_graph : list of array-like of int, optional
        The 1-hop lists of the cells (self first), used for the averaging and the center cover; None uses `nn`.
    post : {"averaged", "none"}, default "averaged"
        "averaged": a cell's statistic is the mean over the tested neighborhoods containing it, observed and relabeled alike;
        otherwise each unit's statistic stays at its cell.
    centres_per_cell : int, optional, default 2
        With "averaged" and no `centres`: test only centers chosen so that each cell has about this many among its graph
        neighbors; None (or inf) tests every unit.
    n_permutations : int, default 199
        Number of relabelings.
    seed : int, default 1
        Seed of the relabelings, the center order and the noise-fit units.
    max_enumerate : int, default 0
        Enumerate all relabelings when there are at most this many (and at most `n_permutations`); 0: always random draws.
    noise_curves : NoiseCurves, optional
        Fitted noise curves at the same transform scale; None fits them on `n_fit_units` units.
    n_fit_units : int, default 200
        Units used to fit the noise curves.
    min_n_obs_per_samp : int, default 3
        Minimum cells of a sample in a neighborhood for the sample to count there.
    min_samp_per_level : int, default 2
        Minimum present samples per compared level for a neighborhood to be tested (per relabeling).
    permutation : {"auto", "block", "freedman-lane"}, default "auto"
        Relabeling scheme (`build_plan()`).
    block_vars : list of str, optional
        Sample-table columns within which samples are relabeled; None uses the design's grouping variables.
    neighbourhood_gene_frac : float, default 0.05
        In each neighborhood use the genes detected in at least this share of its cells; 0 uses every gene present.
    gsd_d0 : float, default 3
        Prior degrees of freedom of the model variance in the moderated per-gene variance.
    gsd_symmetric : bool, default True
        Standardizations over relabelings inside the statistic include the observed data set; False: relabeled data sets only.
    residual_scale : {"independent", "relabeling", "average", "observed"}, optional
        Residual-exchange scaling of the relabeled statistics (Freedman-Lane); None: "independent", or "average" when the
        residuals cross the levels of a fitted factor.
    robust : {"none", "winsor"}, default "none"
        "winsor": label-free winsorization of each gene's sample values in the neighborhood before the test.
    winsor_k : float, default 3
        Winsorization threshold in robust sd units.
    groups : array-like (n_cells,), optional
        Group label per cell (e.g. cell type) for the exact group-level test (``group_test``); None skips it.
    return_perm : bool, default False
        Keep the relabelings x cells matrix of relabeled statistics (``stats_perm``).
    adjust : bool, default True
        Compute q-values across cells (``p_adj``, ``z_adj``).
    adjust_method : {"perm-fdr", "bh"}, default "perm-fdr"
        "perm-fdr": pooled permutation FDR (`permutation_fdr()`); "bh": Benjamini-Hochberg on the pooled p.
    pooled_statistic : {"standardized", "raw"}, default "standardized"
        Statistic pooled over cells for the pooled p and FDR: the standardized z or the raw statistic.
    z_grid : numpy.ndarray of float, default -6 to 25 in steps of 0.02
        Thresholds at which the pooled relabeled values are counted.
    n_cores : int, default 1
        Threads of the core.
    keep_genes : bool, default False
        Keep per tested neighborhood each gene's contrast estimate and error, scattered to the cells (``genes``).

    Returns
    -------
    ClusterFreeShifts
        Per cell ``stat``, ``z_std``, ``p_pooled``, ``p_adj`` (q) and ``shifts``; relabeling summaries, noise curves, settings.
    """
    cm = sp.csc_matrix(counts); n_cells = cm.shape[1]
    soc = np.asarray(sample_codes, dtype=np.int64)
    if len(soc) != n_cells or len(nn) != n_cells:
        raise ValueError("sample_codes and nn must have one entry per column of counts")
    samples = list(samples); n = len(samples)
    if n < 4:
        raise ValueError("fewer than 4 samples shared by the design and the cells")
    if np.any(soc < 0):   # cells of samples outside the design are dropped and the lists re-indexed
        keep = soc >= 0; remap = np.full(n_cells, -1); remap[keep] = np.arange(keep.sum())
        cm = cm[:, keep]; lib = np.asarray(lib, dtype=float)[keep]; soc = soc[keep]
        rl = lambda lists: [remap[np.asarray(v, dtype=int)][remap[np.asarray(v, dtype=int)] >= 0].astype(np.int32) for v in lists]
        nn = rl(nn); nns_graph = None if nns_graph is None else rl(nns_graph); n_cells = cm.shape[1]
        if centres is not None:
            centres = remap[np.asarray(centres, dtype=int)]; centres = centres[centres >= 0]
    lib = np.asarray(lib, dtype=float)
    nn = [np.asarray(v, dtype=np.int32) for v in nn]
    block_vars = list(design.block_vars) if block_vars is None else list(block_vars)
    meta_s = meta.loc[samples]
    gplan = build_plan(design, meta, scheme=permutation, block_vars=block_vars, n_permutations=n_permutations, max_enumerate=max_enumerate, samples=samples)
    P_global = gplan.draw(seed); B = P_global.shape[1]
    Fd = design.F.loc[samples].to_numpy(dtype=float); cF = design.contrast.reindex(design.F.columns).fillna(0.0).to_numpy(dtype=float)
    level_code = np.full(n, -1, dtype=np.int32)
    if design.target is not None:
        g = meta_s[design.tested].astype(str).to_numpy()
        level_code = np.where(meta_s[design.tested].isna(), -1, np.where(g == design.reference, 1, np.where(g == design.target, 2, 0))).astype(np.int32)
    grp_code = None; grp_levels = None
    if groups is not None:
        gs = pd.Series(np.asarray(groups, dtype=object)); grp_levels = sorted(str(v) for v in gs.dropna().unique())
        grp_code = np.array([grp_levels.index(str(v)) if pd.notna(v) else -1 for v in gs], dtype=np.int32)
    nn_graph = nns_graph if nns_graph is not None else nn
    scale = float(np.median(lib[lib > 0]))
    if noise_curves is None:
        noise_curves = fit_noise_curves(cm, lib, soc, nn, scale, n_units=n_fit_units, min_n_obs_per_samp=min_n_obs_per_samp, seed=seed)
    elif abs(noise_curves.scale - scale) > 1e-8 * scale:
        raise ValueError("noise_curves were fitted at a different scale")
    prof_opts = noise_curves.profile_options(dist=1, tau=True, unit_detection=neighbourhood_gene_frac)
    # the tested centers and the scatter lists
    nn_test = list(nn); avg_lists = nn_graph; index_units = None
    if centres is not None:
        if post != "averaged":
            raise ValueError("centres apply to post = 'averaged'")
        is_idx = np.zeros(n_cells, dtype=bool); is_idx[np.asarray(centres, dtype=int)] = True; index_units = np.flatnonzero(is_idx)
        avg_lists = [np.unique(np.concatenate([[i], nn[i]])).astype(np.int32) if is_idx[i] else np.zeros(0, dtype=np.int32) for i in range(n_cells)]
        nn_test = [nn[i] if is_idx[i] else np.zeros(0, dtype=np.int32) for i in range(n_cells)]
    elif post == "averaged" and centres_per_cell is not None and np.isfinite(centres_per_cell):
        cover = np.zeros(n_cells, dtype=int); is_idx = np.zeros(n_cells, dtype=bool)
        for i in random_order(n_cells, seed):
            if cover[i] < centres_per_cell:
                is_idx[i] = True; cover[nn_graph[i]] += 1
        index_units = np.flatnonzero(is_idx)
        avg_lists = [np.unique(np.concatenate([[i], nn[i]])).astype(np.int32) if is_idx[i] else np.zeros(0, dtype=np.int32) for i in range(n_cells)]
        nn_test = [nn[i] if is_idx[i] else np.zeros(0, dtype=np.int32) for i in range(n_cells)]
    fl_norm = {"average": 0, "relabeling": 1, "observed": 2, "independent": 3}[residual_scale or ("average" if gplan.crosses_levels else "independent")]
    gsd_opts = dict(mode=2, gamma=0.0, d0=float(gsd_d0), winsor_k=float(winsor_k) if robust == "winsor" else 0.0, fl_norm=fl_norm, symmetric=int(bool(gsd_symmetric)), keep_genes=int(bool(keep_genes)))
    options = dict(freedman_lane=gplan.scheme == "freedman-lane", bias_correct=True, n_cores=int(n_cores), robust=0, robust_k=1.345, z_grid=np.ascontiguousarray(z_grid, dtype=float),
                   keep_perm=bool(return_perm), average=post == "averaged", vectorize=True, standardize=pooled_statistic == "standardized")
    if grp_code is not None:
        options["group"] = grp_code
    pairs = np.asfortranarray(np.array(list(combinations(range(n), 2)), dtype=np.int32).reshape(-1, 2))
    data, indices, indptr, n_genes, n_cells = _csc_parts(cm)
    kr = _core.cluster_free_shift_stream(data, indices, indptr, n_genes, n_cells, _i32(soc), [np.asarray(v, dtype=np.int32) for v in nn_test], int(min_n_obs_per_samp), "cor", True,
                                         pairs, n, np.asfortranarray(Fd), np.ascontiguousarray(cF), _i32(level_code), int(min_samp_per_level), _i32(gplan.stratum), _i32(gplan.in_set),
                                         np.asfortranarray((P_global + 1).astype(np.int32)), options,
                                         [np.asarray(v, dtype=np.int32) for v in avg_lists] if post == "averaged" else None, prof_opts, np.ascontiguousarray(lib), gsd_opts,
                                         index_units is not None)
    stat = np.asarray(kr["stat"], dtype=float); pval = np.asarray(kr["p"], dtype=float); shifts = np.asarray(kr["shift"], dtype=float)
    n_samp = np.asarray(kr["n"]); n_perm = np.asarray(kr["n_perm"], dtype=float); z_std = np.asarray(kr["z"], dtype=float)
    if gplan.exhaustive:
        pval = np.where(n_perm > 0, np.maximum(pval * (n_perm + 1) - 1, 1) / np.maximum(n_perm, 1), pval)
    grid = np.asarray(kr["grid"], dtype=float); hist = np.asarray(kr["hist"], dtype=float)
    s_base = z_std if pooled_statistic == "standardized" else stat
    p_pooled = pooled_permutation_p(s_base, grid, hist)
    z_pooled = qnorm_upper(p_pooled)
    stats_perm = np.asarray(kr["perm"], dtype=float) if return_perm and "perm" in kr else None
    if post == "averaged":   # the shift estimate follows the statistic: the mean over the tested neighborhoods that contain the cell
        tested = np.isfinite(z_std)
        if index_units is None:
            sh = np.where(np.isfinite(shifts), shifts, 0.0)
            shifts = np.array([np.mean([shifts[j] for j in nn_graph[i] if np.isfinite(shifts[j])] or [np.nan]) for i in range(n_cells)])
        else:
            ii = np.repeat(np.arange(n_cells), [len(v) for v in avg_lists]); jj = np.concatenate([np.asarray(v) for v in avg_lists]) if len(ii) else np.zeros(0, dtype=int)
            ok = np.isfinite(shifts[ii]) if len(ii) else np.zeros(0, dtype=bool)
            M = sp.csr_matrix((np.ones(ok.sum()), (jj[ok], ii[ok])), shape=(n_cells, n_cells)); s0 = np.where(np.isfinite(shifts), shifts, 0.0)
            shifts = np.asarray(M @ s0).ravel() / np.maximum(np.asarray(M.sum(axis=1)).ravel(), 1)
        shifts[~tested] = np.nan
    z_adj = p_adj = None; fdr_curve = None
    valid = np.flatnonzero(np.isfinite(z_std))
    if adjust and len(valid):
        if adjust_method == "perm-fdr":
            p_adj, fdr_curve = permutation_fdr(s_base, grid, hist)
        elif adjust_method == "bh":
            p_adj = np.full(n_cells, np.nan); ok = np.isfinite(p_pooled); p_adj[ok] = bh_adjust(p_pooled[ok])
        else:
            raise ValueError("adjust_method must be 'perm-fdr' or 'bh'")
        z_adj = np.maximum(qnorm_upper(p_adj), 0); z_adj[~np.isfinite(p_adj)] = np.nan
    gt = group_test_from_accum(kr, grp_levels, min_cells=1) if grp_levels else None
    genes = None
    if keep_genes and "gene_unit" in kr:   # the per-unit gene evidence scattered to the cells of the tested units (precision-weighted)
        genes = scatter_gene_evidence(np.asarray(kr["gene_unit"]), np.asarray(kr["gene_index"]), np.asarray(kr["gene_beta"], dtype=float), np.asarray(kr["gene_se"], dtype=float),
                                      avg_lists if post == "averaged" else [np.array([i]) for i in range(n_cells)], n_cells, cm.shape[0])
    return ClusterFreeShifts(genes=genes, stat=stat, p_value=pval, p_pooled=p_pooled, z_std=z_std, z_pooled=z_pooled, z_adj=z_adj, p_adj=p_adj, shifts=shifts, n_samples=n_samp, n_perm=n_perm,
                             perm_hist=dict(grid=grid, hist=hist), stats_perm=stats_perm, group_test=gt, noise_curves=noise_curves, fdr_curve=fdr_curve,
                             settings=dict(statistic="gsd", exhaustive=bool(gplan.exhaustive), n_distinct=gplan.n_distinct, neighbourhood_gene_frac=neighbourhood_gene_frac,
                                           n_neighbourhoods_tested=len(index_units) if index_units is not None else int(sum(len(v) >= min_n_obs_per_samp for v in nn)),
                                           scale=scale, permutation=gplan.scheme, block_vars=block_vars, n_permutations=B, seed=seed, min_n_obs_per_samp=min_n_obs_per_samp,
                                           adjust=adjust, adjust_method=adjust_method, post=post, gsd_d0=gsd_d0, n_cells_tested=len(valid)))


# ---- the scan over scales (R: scanShiftScales) ------------------------------------------------------------------------------

def pooled_scan_step(s_obs, sp_, n_cores: int = 1):
    """Pooled p of the observed statistics and of every relabeled value (large values extreme), and the scale's permutation FDR.

    Parameters
    ----------
    s_obs : numpy.ndarray of float (n_cells,)
        Observed statistic (tail-transformed: large values extreme).
    sp_ : numpy.ndarray of float (relabelings x cells)
        Relabeled statistics on the same scale.
    n_cores : int, default 1
        Threads of the core.

    Returns
    -------
    p : numpy.ndarray of float (n_cells,)
        Pooled p of each observed value against all relabeled values.
    pp : numpy.ndarray of float (relabelings x cells)
        Pooled p of each relabeled value.
    q : numpy.ndarray of float (n_cells,)
        Pooled permutation FDR (q-value) of the scale.
    """
    B = sp_.shape[0]
    r = _core.pooled_scan_step(np.ascontiguousarray(s_obs, dtype=float), np.asfortranarray(sp_, dtype=np.float64), 0, int(n_cores))
    p = np.asarray(r["p"], dtype=float); pp = np.asarray(r["pp"], dtype=float).reshape(B, -1, order="F"); ge = np.asarray(r["ge"], dtype=float)
    R = np.searchsorted(np.sort(p), p, side="right"); fdr = np.minimum(1, (ge / B) / R)
    o = np.argsort(-p, kind="stable"); q = fdr.copy(); q[o] = np.minimum.accumulate(fdr[o])
    return p, pp, q


def pooled_min_p_fdr(m_obs, m_perm, B: int, n_cores: int = 1):
    """Pooled FDR of the scan statistic: each cell's smallest pooled p over the scales against the same quantity under every
    relabeling (R: pooledMinPFDR()).

    Parameters
    ----------
    m_obs : numpy.ndarray of float (n_cells,)
        Observed smallest p over the scales.
    m_perm : numpy.ndarray of float (relabelings x cells)
        The same under each relabeling (NaN entries ignored).
    B : int
        Number of relabelings.
    n_cores : int, default 1
        Threads of the core.

    Returns
    -------
    q : numpy.ndarray of float (n_cells,)
        Scan q-value.
    p : numpy.ndarray of float (n_cells,)
        Pooled p of `m_obs` (small values extreme).
    """
    mp = np.asarray(m_perm, dtype=float).ravel(order="F"); mp = mp[~np.isnan(mp)]
    r = _core.pooled_min_counts(np.ascontiguousarray(m_obs, dtype=float), np.ascontiguousarray(mp), int(n_cores))
    cnt = np.asarray(r["cnt"], dtype=float); R = np.asarray(r["R"], dtype=float); Nn = float(r["Nn"])
    fdr = np.minimum(1, (cnt / B) / R); o = np.argsort(-np.asarray(m_obs, dtype=float), kind="stable"); q = fdr.copy(); q[o] = np.minimum.accumulate(fdr[o])
    return q, (cnt + 1) / (Nn + 1)


def choose_scan_scale(Q: np.ndarray, p: np.ndarray, best: np.ndarray, alpha: float = 0.1, saturated: float = 0.9, top: float = 0.01) -> int:
    """The scale calling the most cells at `alpha` (the first one calling `saturated` of the tested cells, if any); when none
    calls a cell, the scale most often best among the top share of the cells by scan p (R: chooseScanScale()).

    Parameters
    ----------
    Q : numpy.ndarray of float (n_cells x n_scales)
        Single-scale q-values, scales in increasing order.
    p : numpy.ndarray of float (n_cells,)
        Scan p per cell.
    best : numpy.ndarray of int (n_cells,)
        Index of each cell's best scale.
    alpha : float, default 0.1
        FDR level of the calls.
    saturated : float, default 0.9
        Share of the tested cells at which a scale counts as saturated (the finest such scale is taken).
    top : float, default 0.01
        Share of the cells (smallest scan p) used when no scale calls a cell.

    Returns
    -------
    int
        Index of the chosen scale.
    """
    K = Q.shape[1]; n = np.nansum(Q < alpha, axis=0); tested = int(np.sum(np.any(np.isfinite(Q), axis=1)))
    if not np.any(n > 0):
        rk = np.empty(len(p), dtype=int); rk[np.argsort(p, kind="stable")] = np.arange(1, len(p) + 1)
        called = rk <= int(np.ceil(top * len(p)))
        return int(np.argmax(np.bincount(best[called], minlength=K)))
    sat = np.flatnonzero(n >= saturated * tested)
    return int(sat[0]) if len(sat) else int(np.argmax(n))


def auto_scale_test(n_obs: np.ndarray, n_perm: np.ndarray, tested: int, saturated: float = 0.9) -> dict:
    """Relabeling test of the automatic scale choice: the number of cells the choice calls against the same number under every
    relabeling (R: autoScaleTest()).

    Parameters
    ----------
    n_obs : numpy.ndarray of int (n_scales,)
        Cells called per scale on the observed data.
    n_perm : numpy.ndarray of int (relabelings x scales)
        Cells called per scale under each relabeling.
    tested : int
        Number of tested cells.
    saturated : float, default 0.9
        The choice takes the first scale calling at least this share of `tested`, else the largest count.

    Returns
    -------
    dict
        ``p`` (relabeling p; 1 when the choice calls no cell), ``n`` (observed calls of the choice) and ``n_null`` (per
        relabeling).
    """
    def pick(v):
        sat = np.flatnonzero(v >= saturated * tested); return v[sat[0]] if len(sat) else v.max()
    nn_ = pick(n_obs); nb = np.array([pick(r) for r in n_perm])
    return dict(p=(1 + np.sum(nb >= nn_)) / (len(nb) + 1) if nn_ > 0 else 1.0, n=int(nn_), n_null=nb)


@dataclass
class ScaleScan:
    """The shift test at one or several scales (the output of `scan_shift_scales()`).

    Attributes
    ----------
    q : numpy.ndarray of float (n_cells,)
        Scan q-value: the pooled permutation FDR of the cell's smallest p over the scales.
    p : numpy.ndarray of float (n_cells,)
        Pooled permutation p of that smallest p.
    best : numpy.ndarray of int (n_cells,)
        Index of the scale of the smallest p per cell.
    P : numpy.ndarray of float (n_cells x n_scales)
        Pooled p per scale.
    E : numpy.ndarray of float (n_cells x n_scales)
        Shift estimate per scale.
    Q : numpy.ndarray of float (n_cells x n_scales)
        Single-scale q-value per scale.
    Z : numpy.ndarray of float (n_cells x n_scales)
        Statistic standardized by its relabeled values, per scale.
    scales : pandas.DataFrame
        Per scale: ``scale``, ``beta`` (kernel strength), ``size`` (median neighborhood size) and ``n_centres``.
    neighbourhoods : list of Neighbourhoods
        The neighborhoods per scale.
    group_test : list
        Per scale the group-level test table, or None without groups.
    auto : dict
        Relabeling test of the scale choice (`auto_scale_test()`): ``p``, ``n``, ``n_null``.
    n_all : numpy.ndarray of int ((relabelings + 1) x scales)
        Cells called at FDR 0.1 per scale; row 0 observed, then each relabeling.
    settings : dict
        Settings of the first scale's `cluster_free_shifts()` run.
    B : int
        Number of relabelings.
    genes : list
        Per scale the `GeneEvidence` (None unless ``keep_genes``).
    noise_curves : list
        Per scale the fitted (or given) `NoiseCurves`.
    """
    q: np.ndarray
    p: np.ndarray
    best: np.ndarray
    P: np.ndarray
    E: np.ndarray
    Q: np.ndarray
    Z: np.ndarray
    scales: pd.DataFrame
    neighbourhoods: list
    group_test: list
    auto: dict
    n_all: np.ndarray
    settings: dict
    B: int
    genes: list = field(default_factory=list)   # per scale, the GeneEvidence (None unless keep_genes)
    noise_curves: list = field(default_factory=list)   # per scale, the fitted (or given) noise curves


def scan_shift_scales(counts, sample_codes, gl: GraphLaplacian, A, design: Design, meta: pd.DataFrame, samples: list, lib, scale, beta=None, cover: int = 2, min_size: int | None = None,
                      neighbourhoods: list | None = None, n_permutations: int = 499, seed: int = 1, groups=None, n_cores: int = 1, **options) -> ScaleScan:
    """The gsd statistic on diffusion neighborhoods at one or several scales, every scale under the same relabelings; a cell's
    scan statistic is its smallest pooled p over the scales and its q the pooled FDR of that statistic (R: scanShiftScales()).

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts of the tested genes.
    sample_codes : numpy.ndarray of int (n_cells,)
        0-based index into `samples` per cell; -1: none.
    gl : GraphLaplacian
        The graph's Laplacian.
    A : scipy.sparse matrix (n_cells x n_cells)
        Adjacency of the cell graph (its 1-hop lists are used for the averaging).
    design : Design
        The model.
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    samples : list of str
        Samples coded by `sample_codes`; rows of the design.
    lib : numpy.ndarray of float (n_cells,)
        Library size per cell (over all genes).
    scale : float or sequence of float
        Scales as shares of the cells (used as given).
    beta : sequence of float, optional
        Kernel strength per scale; None (or NaN entries) solves it per scale.
    cover : int, default 2
        Neighborhoods per cell the joins aim at (`diffusion_neighbourhood_lists()`).
    min_size : int, optional
        Smallest neighborhood in cells; None uses `default_neighbourhood_size()`.
    neighbourhoods : list of Neighbourhoods, optional
        Precomputed neighborhoods per scale; None builds them (then `beta`, `cover` and `min_size` apply).
    n_permutations : int, default 499
        Number of relabelings.
    seed : int, default 1
        Seed of the relabelings and of the neighborhoods.
    groups : array-like (n_cells,), optional
        Group label per cell for the group-level test per scale; None skips it.
    n_cores : int, default 1
        Threads of the core.
    **options
        Forwarded to `cluster_free_shifts()` (e.g. ``noise_curves``, ``keep_genes``, ``permutation``, ``block_vars``, ``gsd_d0``);
        its ``post``, ``return_perm``, ``adjust``, ``adjust_method`` and ``pooled_statistic`` are fixed here.

    Returns
    -------
    ScaleScan
        Scan ``q`` and ``p``, the per-scale ``P``, ``Q``, ``Z``, ``E``, ``best``, ``scales``, ``neighbourhoods`` and ``auto``.
    """
    N = gl.n; scale = np.atleast_1d(np.asarray(scale, dtype=float)); K = len(scale)
    beta = np.full(K, np.nan) if beta is None else np.asarray(beta, dtype=float)
    n_s = len(samples)
    if min_size is None:
        min_size = default_neighbourhood_size(N, n_s)
    P = np.full((N, K), np.nan); E = P.copy(); Q = P.copy(); Z = P.copy(); m_perm = None; B = None; gt = [None] * K; settings = None; n_all = None; genes = [None] * K; ncv = [None] * K
    nn1 = graph_neighbour_lists0(A); nbs = []
    info = pd.DataFrame(dict(scale=scale, beta=beta, size=np.nan, n_centres=0))
    for j in range(K):
        nb = neighbourhoods[j] if neighbourhoods is not None else diffusion_neighbourhood_lists(gl, scale[j], cover=cover, seed=seed, beta=None if not np.isfinite(beta[j]) else beta[j],
                                                                                              min_size=min_size, n_cores=n_cores)
        info.loc[j, "beta"] = nb.beta; info.loc[j, "size"] = float(np.median(nb.size)); info.loc[j, "n_centres"] = len(nb.centres); nbs.append(nb)
        nn = nb.per_cell_lists(N)
        s = cluster_free_shifts(counts, sample_codes, nn, design, meta, lib, samples, centres=nb.centres, nns_graph=nn1, post="averaged", n_permutations=n_permutations, seed=seed,
                                return_perm=True, adjust=True, adjust_method="perm-fdr", pooled_statistic="standardized", groups=groups, n_cores=n_cores, **options)
        sp_ = s.stats_perm; B = sp_.shape[0]; st = s.stat
        mu = sp_.mean(axis=0); sdv = np.sqrt(np.maximum((sp_ ** 2).mean(axis=0) - mu ** 2, 0) * B / (B - 1)); sdv[~np.isfinite(sdv) | (sdv <= 0)] = np.nan
        with np.errstate(all="ignore"):
            z_obs = (st - mu) / sdv; sp_ = (sp_ - mu) / sdv
        if n_all is None:
            n_all = np.zeros((B + 1, K), dtype=int)
        n_all[:, j] = np.asarray(_core.scan_call_counts_std(np.ascontiguousarray(z_obs), np.asfortranarray(sp_), 0.1, int(n_cores)))
        p, pp, q = pooled_scan_step(z_obs, sp_, n_cores)
        P[:, j] = p; Q[:, j] = q; E[:, j] = s.shifts; Z[:, j] = z_obs
        m_perm = pp if m_perm is None else np.minimum(m_perm, pp)
        gt[j] = s.group_test; ncv[j] = s.noise_curves; genes[j] = s.genes
        if j == 0:
            settings = s.settings
    m_obs = np.nanmin(P, axis=1); best = np.argmin(P, axis=1)
    q, p = pooled_min_p_fdr(m_obs, m_perm, B, n_cores)
    auto = auto_scale_test(n_all[0], n_all[1:], int(np.sum(np.any(np.isfinite(Q), axis=1))))
    return ScaleScan(q=q, p=p, best=best, P=P, E=E, Q=Q, Z=Z, scales=info, neighbourhoods=nbs, group_test=gt, auto=auto, n_all=n_all, settings=settings, B=B, genes=genes, noise_curves=ncv)


@dataclass
class ShiftMap:
    """The expression-shift map (the output of `shift_map()`).

    Attributes
    ----------
    cells : pandas.DataFrame
        Per cell (indexed by cell name): ``stat`` (standardized statistic), ``p`` (pooled p), ``q`` (q-value), ``shift`` (shift
        estimate), ``best`` (scale of the smallest p), ``z_pooled`` and ``z_adj`` (non-negative z of p and q).
    scan : ScaleScan
        The full scan over the scales.
    scale : float, optional
        The scale reported; None in scan mode.
    scale_mode : {"auto", "single", "scan"}
        How the scale was chosen.
    settings : dict
        Settings of the run (scales, kernel strengths, relabelings, seed, ...).
    genes : GeneEvidence, optional
        Per-cell gene evidence at the reported scale (``keep_genes=True``); None otherwise.
    """
    cells: pd.DataFrame            # per cell: stat (z), p, q, shift, scale (best)
    scan: ScaleScan
    scale: float | None
    scale_mode: str
    settings: dict
    genes: "GeneEvidence | None" = None   # the per-cell gene evidence at the reported scale (keep_genes)

    def __repr__(self):
        n = int(np.sum(self.cells["q"] < 0.1)); t = int(np.sum(np.isfinite(self.cells["q"])))
        return f"ShiftMap({self.scale_mode}; {n} of {t} cells at q < 0.1)\n" + repr(self.cells.head())


def shift_map(counts, gene_names, sample_of_cell, design: Design, meta: pd.DataFrame, A, cell_names=None, groups=None, scale="auto", auto_scales=(0.01, 0.03, 0.05),
              auto_scale_test_: bool = True, effect_scale: str = "finest", n_permutations: int = 499, seed: int = 1, k: int | None = None, n_cores: int = 1, **options) -> ShiftMap:
    """The expression-shift map on diffusion neighborhoods of the cell graph `A` (symmetric adjacency over the columns of
    `counts`, genes x cells of the tested genes): the scale scan with `scale = "auto"` choosing among `auto_scales` (the choice
    tested by relabeling), one scale, or several scales reported as the scan (R: estimateShiftMap()).

    Cells of samples missing from the design or the sample table are dropped before the analysis.

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts of the tested genes.
    gene_names : sequence of str (n_genes,)
        Names of the rows of `counts`; they label the columns of the per-gene evidence (``genes.genes``).
    sample_of_cell : array-like of str (n_cells,)
        The sample of each cell.
    design : Design
        The model (`build_design()`); its rows are the samples.
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    A : scipy.sparse matrix (n_cells x n_cells), symmetric
        The cell graph (e.g. ``adata.obsp["connectivities"]``).
    cell_names : array-like (n_cells,), optional
        Index of the result table; None uses 0..cells-1.
    groups : array-like (n_cells,), optional
        Group label per cell (e.g. cell type) for a group-level test per scale (``scan.group_test``); None skips it.
    scale : "auto", float or sequence of float, default "auto"
        Neighborhood scale as a share of the cells: "auto" chooses among `auto_scales`; one value tests that scale; several
        run the scan. Scales are raised to the floor of `default_neighbourhood_size()` cells.
    auto_scales : sequence of float, default (0.01, 0.03, 0.05)
        Candidate scales of "auto" (at least two distinct values in (0, 1)).
    auto_scale_test_ : bool, default True
        Under "auto", raise each q-value to the relabeling p of the scale choice (`auto_scale_test()`).
    effect_scale : {"finest", "best"}, default "finest"
        Scan mode: the statistic and shift reported are those of the smallest scale ("finest") or of each cell's best scale ("best").
    n_permutations : int, default 499
        Number of relabelings.
    seed : int, default 1
        Seed of the relabelings and the neighborhoods.
    k : int, optional
        Smallest neighborhood in cells (R: `k`): a weakly connected center, whose kernel stays on itself, gets its `k` cells of
        largest kernel weight; None uses ``default_neighbourhood_size()``.
    n_cores : int, default 1
        Threads of the core.
    **options
        ``lib`` (library size per retained cell; default: the column sums of `counts`), then forwarded to `scan_shift_scales()`
        (``cover``, ``neighbourhoods``) and `cluster_free_shifts()` (e.g. ``keep_genes``, ``noise_curves``, ``permutation``).

    Returns
    -------
    ShiftMap
        ``cells`` (per cell stat, p, q, shift, best scale, z-scores), ``scan``, ``scale``, ``scale_mode``, ``settings`` and
        ``genes``.
    """
    from ._checks import check_choice
    check_choice("effect_scale", effect_scale, ("finest", "best"))
    cm = sp.csc_matrix(counts); N = cm.shape[1]
    spc = pd.Series(np.asarray(sample_of_cell, dtype=object)).astype(str).where(pd.Series(sample_of_cell).notna(), None)
    samples = [s for s in design.F.index if s in meta.index and s in set(spc.dropna())]
    sidx = {s: i for i, s in enumerate(samples)}
    codes = np.array([sidx.get(s, -1) if s is not None else -1 for s in spc], dtype=np.int64)
    keep = codes >= 0
    if not keep.all():   # cells of other samples leave the graph and the matrix
        A = sp.csc_matrix(A)[keep][:, keep]; cm = cm[:, keep]; codes = codes[keep]
        if groups is not None:
            groups = np.asarray(groups, dtype=object)[keep]
        if cell_names is not None:
            cell_names = np.asarray(cell_names)[keep]
    N = cm.shape[1]; lib = np.asarray(cm.sum(axis=0)).ravel() if "lib" not in options else options.pop("lib")
    gl = laplacian(A); n_s = len(samples)
    floor = default_neighbourhood_size(N, n_s)
    if isinstance(scale, str) and scale == "auto":
        auto = True; scales = resolve_scales(check_auto_scales(auto_scales), N, floor)
    else:
        auto = False; scales = resolve_scales(scale, N, floor)
    K = len(scales)
    beta = [solve_kernel_beta(gl, round(sc * N), n_vec=16, n_cores=n_cores)["beta"] for sc in scales]
    min_size = int(k) if k is not None else floor   # R: k.floor, the smallest neighborhood (a weakly connected center's)
    sc = scan_shift_scales(cm, codes, gl, A, design, meta, samples, lib, scales, beta=beta, min_size=min_size, n_permutations=n_permutations, seed=seed, groups=groups, n_cores=n_cores, **options)
    if auto or K == 1:
        j = 0 if K == 1 else choose_scan_scale(sc.Q, sc.p, sc.best)
        q = sc.Q[:, j].copy(); p = sc.P[:, j]; eff = sc.E[:, j]; st = sc.Z[:, j]; scale_used = float(scales[j])
        if K > 1 and auto_scale_test_:
            q = np.maximum(q, sc.auto["p"])
        mode = "auto" if auto else "single"
    else:
        q = sc.q; p = sc.p; ks = np.zeros(N, dtype=int) if effect_scale == "finest" else sc.best
        eff = sc.E[np.arange(N), ks]; st = sc.Z[np.arange(N), ks]; scale_used = None; mode = "scan"
    def tz(pv):   # (R: z.pooled from the pooled p, z.adj from q; one-sided, non-negative)
        z = np.maximum(qnorm_upper(np.minimum(np.maximum(pv, 1e-300), 1 - 1e-16)), 0); z[~np.isfinite(pv)] = np.nan
        return z
    cells = pd.DataFrame(dict(stat=st, p=p, q=q, shift=eff, best=scales[sc.best], z_pooled=tz(p), z_adj=tz(q)), index=cell_names if cell_names is not None else np.arange(N))
    jg = (0 if K == 1 else j) if (auto or K == 1) else 0
    ev = sc.genes[jg] if sc.genes and sc.genes[jg] is not None else None
    if ev is not None:
        ev.genes = [str(g) for g in gene_names]   # the columns of the evidence: the rows of `counts`
    return ShiftMap(cells=cells, scan=sc, scale=scale_used, scale_mode=mode, settings=dict(sc.settings, scales=list(scales), beta=beta, min_size=min_size, n_permutations=sc.B, seed=seed),
                    genes=ev)
