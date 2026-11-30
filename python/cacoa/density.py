"""The cell-density map (R: cell_density.R, estimateDensityMap()): per sample the heat-kernel density of its cells on the cell
graph (the cell counted as one cell of its own neighborhood), the log density, and per cell the linear model of the log
densities over the samples with the model's contrast, tested by the relabelings of the model's plan with a moderated statistic
(the per-cell residual variances shrunk towards a trend on the mean log density: limma's prior, fitted with the core's lowess),
on diffusion neighborhoods at one or several scales with the scan machinery of the shift map.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.special import digamma, polygamma

from . import _core
from .graph import GraphLaplacian, check_auto_scales, heat_smooth, laplacian, probe_signs, probe_summaries, resolve_scales, solve_kernel_beta
from .model import Design
from .plan import build_plan
from .shifts import bh_adjust
from .shiftmap import auto_scale_test, choose_scan_scale, pooled_min_p_fdr, pooled_scan_step, qnorm_upper


def own_cell_density(d, si, self_, off_size):
    """The kernel density with the cell counted as one cell of its own neighborhood (R: ownCellDensity()).

    Parameters
    ----------
    d : numpy.ndarray of float (n_cells x n_samples)
        Per cell the heat arriving from each sample's cells (the smoothed sample indicators).
    si : numpy.ndarray of int (n_cells,)
        0-based sample of each cell (column of `d`).
    self_ : numpy.ndarray of float (n_cells,)
        Per cell the heat staying on it (kernel diagonal, `probe_summaries()` ``self``); removed from its own sample's column.
    off_size : numpy.ndarray of float (n_cells,)
        Per cell the effective number of other cells its arriving heat comes from (`probe_summaries()` ``off_size``).

    Returns
    -------
    numpy.ndarray of float (n_cells x n_samples)
        The densities: the heat from other cells rescaled to `off_size` cells plus one for the cell itself, over ``off_size + 1``.
    """
    n = d.shape[0]; ii = (np.arange(n), si); a = d.copy(); a[ii] = np.maximum(a[ii] - self_, 0)
    asum = a.sum(axis=1)
    with np.errstate(all="ignore"):
        h = a * np.where(asum > 0, off_size / asum, 0)[:, None]
    h[ii] += 1
    return h / (off_size + 1)[:, None]


def heat_log_density(gl: GraphLaplacian, sample_codes, n_samples: int, beta: float, alpha: float = 0.3, m: int = 50, n_cores: int = 1, self_=None, off_size=None, n_vec: int = 16, seed: int = 7):
    """Per cell and sample the log2 heat-kernel density (R: heatLogDensity()): the sample indicators smoothed by the kernel, the
    own-cell correction from the probes (given, or computed here with numpy's probes), per cell of the sample, plus alpha / N.

    Parameters
    ----------
    gl : GraphLaplacian
        The graph's Laplacian.
    sample_codes : numpy.ndarray of int (n_cells,)
        0-based sample of each cell, in 0..n_samples-1.
    n_samples : int
        Number of samples.
    beta : float
        Kernel strength.
    alpha : float, default 0.3
        Pseudo-count as a fraction of the mean density: ``alpha / cells`` is added before the log.
    m : int, default 50
        Order of the Chebyshev expansion.
    n_cores : int, default 1
        Threads of the core.
    self_ : numpy.ndarray of float (n_cells,), optional
        Kernel diagonal per cell at `beta` (from `solve_kernel_beta()`); None estimates it here from probes.
    off_size : numpy.ndarray of float (n_cells,), optional
        Effective size of the heat from other cells at `beta`; None estimates it here (both `self_` and `off_size` must be
        given to skip the probes).
    n_vec : int, default 16
        Probe vectors when the correction is estimated here.
    seed : int, default 7
        Seed of those probes.

    Returns
    -------
    numpy.ndarray of float (n_cells x n_samples)
        log2 of the density per cell of each sample, plus ``alpha / cells``.
    """
    si = np.asarray(sample_codes, dtype=int); N = gl.n
    sig = np.zeros((N, n_samples)); sig[np.arange(N), si] = 1
    if self_ is None or off_size is None:
        R = np.column_stack([np.ones(N), probe_signs(N, n_vec, seed)])
        KR = heat_smooth(np.column_stack([R, sig]), beta, gl, m=m, n_cores=n_cores)
        ps = probe_summaries(R, KR[:, :n_vec + 1]); self_ = ps["self"]; off_size = ps["off_size"]; d = KR[:, n_vec + 1:]
    else:
        d = heat_smooth(sig, beta, gl, m=m, n_cores=n_cores)
    d[~np.isfinite(d) | (d < 0)] = 0
    d = own_cell_density(d, si, np.asarray(self_, dtype=float), np.asarray(off_size, dtype=float))
    ns = sig.sum(axis=0); ns[ns <= 0] = 1; d = d / ns[None, :]
    return np.log2(d + alpha / N)


# ---- the moderated statistic's prior (R: fitFPrior(), moderationPrior()) ----

def trigamma_inverse(x: float, iters: int = 50) -> float:
    """The inverse of trigamma (limma's Newton iteration).

    Parameters
    ----------
    x : float
        Positive value of the trigamma function.
    iters : int, default 50
        Most Newton steps.

    Returns
    -------
    float
        y with trigamma(y) = x.
    """
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(iters):
        tri = polygamma(1, y); dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if -dif / y < 1e-8:
            break
    return float(y)


def fit_f_prior(v, df1, covariate=None, d0_max: float = np.inf, span: float = 0.3) -> dict:
    """The scaled-F prior of the per-column variances: prior variance (a lowess trend on the covariate when given) and prior df.

    Parameters
    ----------
    v : numpy.ndarray of float (columns,)
        Residual variances; non-finite or non-positive values are left out of the fit.
    df1 : float or numpy.ndarray of float (columns,)
        Their residual degrees of freedom.
    covariate : numpy.ndarray of float (columns,), optional
        Covariate of the trend (e.g. the mean log density); None fits a constant prior variance.
    d0_max : float, default inf
        Cap on the returned prior df.
    span : float, default 0.3
        Span of the lowess trend.

    Returns
    -------
    dict
        ``var`` (prior variance per column), ``df`` (prior df, capped), ``df_fit`` (uncapped), ``trend`` (log-variance trend per
        column) and ``n`` (variances used).
    """
    v = np.asarray(v, dtype=float); ok = np.isfinite(v) & (v > 0)
    if ok.sum() < 10:
        raise ValueError("too few variances for the prior")
    df1 = np.broadcast_to(np.asarray(df1, dtype=float), v.shape).copy(); ok &= np.isfinite(df1) & (df1 > 0)
    z = np.log(v[ok]); d1 = df1[ok]
    trend = np.full(len(v), z.mean())
    if covariate is not None:
        cv = np.asarray(covariate, dtype=float); fin = ok & np.isfinite(cv)
        if fin.sum() >= 10 and np.std(cv[fin], ddof=1) > 0:
            fit = np.asarray(_core.lowess(np.ascontiguousarray(cv[fin]), np.ascontiguousarray(np.log(v[fin])), span, 3, -1.0))
            # R: approx(lo$x, lo$y, xout = cv, rule = 2, ties = mean): the lowess values at the covariates themselves, extended flat
            xs = np.sort(cv[fin]); order = np.argsort(cv[fin], kind="stable"); ys = fit[order]
            uniq, idx = np.unique(xs, return_index=True); means = np.array([ys[xs == u].mean() for u in uniq])
            tr = np.interp(cv, uniq, means, left=means[0], right=means[-1]); tr[~np.isfinite(cv)] = np.nan
            trend = np.where(np.isfinite(tr), tr, trend)
    e = z - trend[ok] - (digamma(d1 / 2) - np.log(d1 / 2))
    m = e.mean(); ex = np.var(e, ddof=1) - np.mean(polygamma(1, d1 / 2))
    d0_fit = 2 * trigamma_inverse(ex) if np.isfinite(ex) and ex > 0 else np.inf
    shift = m + ((digamma(d0_fit / 2) - np.log(d0_fit / 2)) if np.isfinite(d0_fit) else 0)
    return dict(var=np.exp(trend + shift), df=float(min(d0_fit, d0_max)), df_fit=float(d0_fit), trend=trend, n=int(ok.sum()))


def moderation_prior(Y, Z, mode: str = "none", d0: float = 3, d0_max: float = np.inf) -> dict:
    """Label-free prior of the moderated permutation statistic: per column the variance after removing the nuisance part of the
    design (an intercept, and Z when given); "fixed", "squeeze" or "trend" (the prior variance a trend on the column means).

    Parameters
    ----------
    Y : numpy.ndarray of float (n_samples x columns)
        Responses (e.g. log densities, columns are cells).
    Z : numpy.ndarray of float (n_samples x q), optional
        Nuisance design removed besides the intercept; None removes the intercept only.
    mode : {"none", "fixed", "squeeze", "trend"}, default "none"
        "none": no prior; "fixed": the median variance with `d0` df; "squeeze": limma's constant prior (`fit_f_prior()`); "trend":
        its prior variance a trend on the column means.
    d0 : float, default 3
        Prior df of "fixed".
    d0_max : float, default inf
        Cap on the fitted prior df of "squeeze" and "trend".

    Returns
    -------
    dict
        ``var`` (prior variance per column; empty for "none") and ``df`` (prior df; 0 for "none").
    """
    if mode == "none":
        return dict(var=np.zeros(0), df=0.0)
    n = Y.shape[0]; Zr = np.ones((n, 1)) if Z is None else np.column_stack([np.ones(n), Z])
    U, sv, _ = np.linalg.svd(Zr, full_matrices=False); keep = sv > 1e-7 * sv[0]; U = U[:, keep]; rank = int(keep.sum()); dft = n - rank   # the column space (Z may hold the intercept's direction)
    if dft < 1:
        raise ValueError("no residual degrees of freedom for the moderation prior")
    ok = np.isfinite(Y).all(axis=0)
    v = np.full(Y.shape[1], np.nan)
    res = Y[:, ok] - U @ (U.T @ Y[:, ok]); v[ok] = (res ** 2).sum(axis=0) / dft
    good = np.isfinite(v) & (v > 0)
    if good.sum() < 10:
        raise ValueError("too few columns with variance for the moderation prior")
    if mode == "fixed":
        return dict(var=np.full(Y.shape[1], np.median(v[good])), df=float(d0))
    pr = fit_f_prior(v, dft, covariate=Y.mean(axis=0) if mode == "trend" else None, d0_max=d0_max)
    s0 = pr["var"].copy(); s0[~np.isfinite(s0)] = np.median(s0[np.isfinite(s0)])
    return dict(var=s0, df=float(min(pr["df"], 1e6)))


# ---- the per-cell test ----

def diff_cell_density_permutations(log_density, design: Design, meta: pd.DataFrame, samples: list, n_permutations: int = 999, seed: int = 1, alternative: str = "two-sided",
                                   perm_method: str | None = None, block_vars=None, moderate_perm: str = "trend", moderate_d0: float = 3, moderate_d0_max: float = 4,
                                   n_cores: int = 1, return_sampled_stats: bool = True) -> dict:
    """The per-cell contrast of the log densities over the samples under the relabelings of the plan (R:
    diffCellDensityPermutations() through performLMPermutations()): the t statistic (moderated by the prior), the effect, the
    relabeled statistics.

    Parameters
    ----------
    log_density : numpy.ndarray of float (n_cells x n_samples)
        Log densities (`heat_log_density()`), columns in the order of `samples`.
    design : Design
        The model (`build_design()`).
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    samples : list of str
        Samples of the columns of `log_density`; rows of the design.
    n_permutations : int, default 999
        Number of relabelings.
    seed : int, default 1
        Seed of the relabelings.
    alternative : {"two-sided", "greater", "less"}, default "two-sided"
        Alternative of the per-cell test.
    perm_method : {"auto", "block", "freedman-lane"}, optional
        Relabeling scheme (`build_plan()`); None is "auto".
    block_vars : list of str, optional
        Sample-table columns within which samples are relabeled; None uses the design's grouping variables.
    moderate_perm : {"none", "fixed", "squeeze", "trend"}, default "trend"
        Prior of the moderated t statistic (`moderation_prior()`).
    moderate_d0 : float, default 3
        Prior df of the "fixed" prior.
    moderate_d0_max : float, default 4
        Cap on the fitted prior df.
    n_cores : int, default 1
        Threads of the core.
    return_sampled_stats : bool, default True
        Also return the relabeled statistics (needed by the scan).

    Returns
    -------
    dict
        Per cell ``stat``, ``p``, ``effect`` (log2 fold change), ``se``, ``df``; ``stats_perm`` (relabelings x cells, None unless
        `return_sampled_stats`), ``plan`` (the `Plan`) and ``prior`` (the moderation prior).
    """
    block_vars = list(design.block_vars) if block_vars is None else list(block_vars)
    plan = build_plan(design, meta, scheme=perm_method or "auto", block_vars=block_vars, n_permutations=n_permutations, samples=samples)
    P = plan.draw(seed)
    fl = plan.scheme == "freedman-lane"
    Y = np.asarray(log_density, dtype=float).T   # samples x cells
    if fl:
        D = design.X.loc[samples].to_numpy(dtype=float); Z = None if design.Z is None else design.Z.loc[samples].to_numpy(dtype=float); cvec = np.ones(1)
    else:
        D = design.F.loc[samples].to_numpy(dtype=float); Z = None; cvec = design.contrast.reindex(design.F.columns).fillna(0.0).to_numpy(dtype=float)
    mod = moderation_prior(Y, Z if fl else None, moderate_perm, moderate_d0, moderate_d0_max)
    two_sided = alternative == "two-sided"
    cells = [np.asarray(c, dtype=np.int32) for c in plan.cells] or [np.arange(len(samples), dtype=np.int32)]
    r = _core.fit_and_randomize(np.asfortranarray(D), np.asfortranarray(Y), np.ascontiguousarray(cvec), None if Z is None else np.asfortranarray(Z), np.asfortranarray(P.astype(np.int32)),
                                n_randomizations=P.shape[1], alternative=alternative, return_residuals=False, return_sampled_stats=return_sampled_stats, statistic="t", n_cores=int(n_cores),
                                closed_form=True, use_abs=two_sided, prior_var=np.ascontiguousarray(mod["var"]) if len(mod["var"]) else None, prior_df=float(mod["df"]),
                                perm_units=np.ascontiguousarray(plan.unit, dtype=np.int32), perm_slots=np.ascontiguousarray(plan.slot, dtype=np.int32), perm_groups=cells)
    stat = np.asarray(r["stat"], dtype=float); p = np.asarray(r["p_value"], dtype=float); effect = np.asarray(r["effect"], dtype=float)
    if plan.exhaustive and P.shape[1] > 0:
        k = np.round(p * (P.shape[1] + 1) - 1); p = np.minimum(1, np.maximum(k, 1) / P.shape[1])
    sp_ = np.asarray(r["sampled_stats"], dtype=float) if "sampled_stats" in r else None
    if sp_ is not None:
        sp_ = sp_.copy(); sp_[~np.isfinite(sp_)] = np.nan
    return dict(stat=stat, p=p, effect=effect, se=np.asarray(r["se"], dtype=float), df=np.asarray(r["df"]), stats_perm=sp_, plan=plan, prior=mod)


def average_over_neighbours(stat, stats_perm, A, effect=None):
    """The statistic averaged over a cell and its graph neighbors (the row-normalized self-plus-neighbors operator), observed and
    relabeled alike.

    Parameters
    ----------
    stat : numpy.ndarray of float (n_cells,)
        Observed statistic; non-finite values count as 0.
    stats_perm : numpy.ndarray of float (relabelings x cells)
        Relabeled statistics; non-finite values count as 0.
    A : scipy.sparse matrix (n_cells x n_cells)
        Adjacency of the cell graph; edge weights are ignored.
    effect : numpy.ndarray of float (n_cells,), optional
        Effect averaged alike; None skips it.

    Returns
    -------
    dict
        ``stat`` (n_cells,), ``stats_perm`` (relabelings x cells) and, when `effect` is given, ``effect`` (n_cells,).
    """
    An = sp.csr_matrix(A, dtype=float).copy(); An.data[:] = 1; An.setdiag(1); An = sp.csr_matrix(An)
    An = sp.diags(1 / np.asarray(An.sum(axis=1)).ravel()) @ An
    s = np.where(np.isfinite(stat), stat, 0.0); Pm = np.where(np.isfinite(stats_perm), stats_perm, 0.0)
    out = dict(stat=np.asarray(An @ s).ravel(), stats_perm=np.asarray((An @ Pm.T).T))
    if effect is not None:
        e = np.where(np.isfinite(effect), effect, 0.0); out["effect"] = np.asarray(An @ e).ravel()
    return out


def group_permutation_test(stat, stats_perm, groups, alternative: str = "two.sided", min_cells: int = 10) -> pd.DataFrame:
    """Group-level test of a per-cell statistic: per group the mean over its cells against the same mean under every relabeling,
    with BH across groups.

    Parameters
    ----------
    stat : numpy.ndarray of float (n_cells,)
        Observed statistic.
    stats_perm : numpy.ndarray of float (relabelings x cells)
        Relabeled statistics.
    groups : array-like (n_cells,)
        Group label per cell (e.g. cell type); missing values are left out.
    alternative : {"two.sided", "greater"}, default "two.sided"
        "two.sided" compares absolute means; "greater" is one-sided on large values.
    min_cells : int, default 10
        Groups with fewer cells of finite statistic are not tested (NaN).

    Returns
    -------
    pandas.DataFrame
        One row per group: ``group``, ``n.tested``, ``mean.stat``, ``p.perm`` and ``padj`` (BH).
    """
    from ._checks import check_choice
    check_choice("alternative", alternative, ("two.sided", "greater"))
    g = pd.Series(np.asarray(groups, dtype=object)); levels = sorted(str(v) for v in g.dropna().unique()); B = stats_perm.shape[0]
    ok = np.isfinite(stat); rows = []
    for lv in levels:
        idx = np.flatnonzero(ok & (g.astype(str).to_numpy() == lv) & g.notna().to_numpy())
        if len(idx) < min_cells:
            rows.append((lv, len(idx), np.nan, np.nan)); continue
        obs = stat[idx].mean(); perm = np.nanmean(stats_perm[:, idx], axis=1)
        p = ((np.sum(np.abs(perm) >= abs(obs) - 1e-12) if alternative == "two.sided" else np.sum(perm >= obs - 1e-12)) + 1) / (B + 1)
        rows.append((lv, len(idx), obs, p))
    out = pd.DataFrame(rows, columns=["group", "n.tested", "mean.stat", "p.perm"]); out["padj"] = bh_adjust(out["p.perm"].to_numpy())
    return out


@dataclass
class DensityScan:
    """The density test at one or several scales (the output of `scan_density_scales()`).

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
        Effect (log2 fold change of the density) per scale.
    Q : numpy.ndarray of float (n_cells x n_scales)
        Single-scale q-value (pooled permutation FDR) per scale.
    scales : pandas.DataFrame
        Per scale: ``scale``, ``beta`` (kernel strength) and ``size`` (median effective size; NaN when beta was given).
    group_test : list
        Per scale the `group_permutation_test()` table, or None without groups.
    auto : dict
        Relabeling test of the scale choice (`auto_scale_test()`): ``p``, ``n``, ``n_null``.
    n_all : numpy.ndarray of int ((relabelings + 1) x scales)
        Cells called at FDR 0.1 per scale; row 0 observed, then each relabeling.
    B : int
        Number of relabelings.
    """
    q: np.ndarray
    p: np.ndarray
    best: np.ndarray
    P: np.ndarray
    E: np.ndarray
    Q: np.ndarray
    scales: pd.DataFrame
    group_test: list
    auto: dict
    n_all: np.ndarray
    B: int


def scan_density_scales(gl: GraphLaplacian, A, sample_codes, n_samples: int, design: Design, meta: pd.DataFrame, samples: list, scale, beta=None, self_=None, off_size=None,
                        alpha: float = 0.3, post: str = "averaged", alternative: str = "two-sided", n_permutations: int = 499, seed: int = 1, groups=None, n_cores: int = 1, **options) -> DensityScan:
    """The density test on diffusion kernels at one or several scales, every scale under the same relabelings (R:
    scanDensityScales()).

    Parameters
    ----------
    gl : GraphLaplacian
        The graph's Laplacian.
    A : scipy.sparse matrix (n_cells x n_cells)
        Adjacency of the cell graph (for the neighbor averaging).
    sample_codes : numpy.ndarray of int (n_cells,)
        0-based index into `samples` per cell.
    n_samples : int
        Number of samples (``len(samples)``).
    design : Design
        The model.
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    samples : list of str
        Samples tested, rows of the design.
    scale : float or sequence of float
        Scales as shares of the cells (used as given; no floor applied here).
    beta : sequence of float, optional
        Kernel strength per scale; None (or NaN entries) solves it per scale.
    self_ : list of numpy.ndarray, optional
        Per scale the kernel diagonal per cell at the given `beta`; None estimates it from probes.
    off_size : list of numpy.ndarray, optional
        Per scale the effective size of the heat from other cells; None estimates it from probes.
    alpha : float, default 0.3
        Pseudo-count of the log density as a fraction of the mean density.
    post : {"averaged", "none"}, default "averaged"
        "averaged": the statistic averaged over each cell and its graph neighbors before the pooled FDR; otherwise not averaged.
    alternative : {"two-sided", "greater", "less"}, default "two-sided"
        Alternative of the test.
    n_permutations : int, default 499
        Number of relabelings.
    seed : int, default 1
        Seed of the relabelings.
    groups : array-like (n_cells,), optional
        Group label per cell for a group-level test per scale; None skips it.
    n_cores : int, default 1
        Threads of the core.
    **options
        Forwarded to `diff_cell_density_permutations()` (``perm_method``, ``block_vars``, ``moderate_perm``, ``moderate_d0``,
        ``moderate_d0_max``, ``return_sampled_stats``).

    Returns
    -------
    DensityScan
        Scan ``q`` and ``p``, the per-scale ``P``, ``Q``, ``E``, ``best``, ``scales``, ``group_test`` and ``auto``.
    """
    N = gl.n; scale = np.atleast_1d(np.asarray(scale, dtype=float)); K = len(scale)
    beta = np.full(K, np.nan) if beta is None else np.asarray(beta, dtype=float)
    tail = (lambda x: np.abs(x)) if alternative == "two-sided" else ((lambda x: x) if alternative == "greater" else (lambda x: -x))
    tail_code = 1 if alternative == "two-sided" else (0 if alternative == "greater" else 2)
    P = np.full((N, K), np.nan); E = P.copy(); Q = P.copy(); m_perm = None; gt = [None] * K; B = None; n_all = None
    info = pd.DataFrame(dict(scale=scale, beta=beta, size=np.nan))
    for j in range(K):
        if not np.isfinite(info.loc[j, "beta"]):
            sb = solve_kernel_beta(gl, round(scale[j] * N), n_vec=16, n_cores=n_cores); info.loc[j, "beta"] = sb["beta"]; info.loc[j, "size"] = float(np.median(sb["size"])); sj, oj = sb["self"], sb["off_size"]
        else:
            sj = None if self_ is None else self_[j]; oj = None if off_size is None else off_size[j]
        y = heat_log_density(gl, sample_codes, n_samples, float(info.loc[j, "beta"]), alpha=alpha, n_cores=n_cores, self_=sj, off_size=oj)
        d = diff_cell_density_permutations(y, design, meta, samples, n_permutations=n_permutations, seed=seed, alternative=alternative, n_cores=n_cores, **options)
        sp_ = d["stats_perm"]; B = sp_.shape[0]; st = d["stat"]; ef = d["effect"]
        if post == "averaged":
            av = average_over_neighbours(st, sp_, A, effect=ef); st = av["stat"]; sp_ = av["stats_perm"]; ef = av["effect"]
        if groups is not None:
            gt[j] = group_permutation_test(st, sp_, groups, "two.sided" if alternative == "two-sided" else "greater")
        if n_all is None:
            n_all = np.zeros((B + 1, K), dtype=int)
        n_all[:, j] = np.asarray(_core.scan_call_counts_raw(np.ascontiguousarray(st), np.asfortranarray(sp_), tail_code, 0.1, int(n_cores)))
        s_obs = tail(st); sp_t = tail(sp_)
        p, pp, q = pooled_scan_step(s_obs, sp_t, n_cores)
        P[:, j] = p; Q[:, j] = q; E[:, j] = ef
        m_perm = pp if m_perm is None else np.minimum(m_perm, pp)
    m_obs = np.nanmin(P, axis=1); best = np.argmin(P, axis=1)
    q, p = pooled_min_p_fdr(m_obs, m_perm, B, n_cores)
    auto = auto_scale_test(n_all[0], n_all[1:], int(np.sum(np.any(np.isfinite(Q), axis=1))))
    return DensityScan(q=q, p=p, best=best, P=P, E=E, Q=Q, scales=info, group_test=gt, auto=auto, n_all=n_all, B=B)


@dataclass
class DensityMap:
    """The cell-density map (the output of `density_map()`).

    Attributes
    ----------
    cells : pandas.DataFrame
        Per cell (indexed by cell name): ``p`` (pooled p), ``q`` (q-value), ``effect`` (log2 fold change of the density), ``best``
        (scale of the smallest p), ``z_pooled`` (signed z of p) and ``z_adj`` (signed z of q).
    scan : DensityScan
        The full scan over the scales.
    scale : float, optional
        The scale reported; None in scan mode.
    scale_mode : {"auto", "single", "scan"}
        How the scale was chosen.
    settings : dict
        Scales, kernel strengths, relabelings, seed, alternative, kernel_alpha and moderation.
    """
    cells: pd.DataFrame
    scan: DensityScan
    scale: float | None
    scale_mode: str
    settings: dict

    def __repr__(self):
        n = int(np.sum(self.cells["q"] < 0.1)); t = int(np.sum(np.isfinite(self.cells["q"])))
        return f"DensityMap({self.scale_mode}; {n} of {t} cells at q < 0.1)\n" + repr(self.cells.head())


def density_map(A, sample_of_cell, design: Design, meta: pd.DataFrame, cell_names=None, groups=None, scale="auto", auto_scales=(0.01, 0.03, 0.05), auto_scale_test_: bool = True,
                effect_scale: str = "finest", alternative: str = "two-sided", kernel_alpha: float = 0.3, n_permutations: int = 999, seed: int = 1, n_cores: int = 1, **options) -> DensityMap:
    """The density map on the cell graph `A` (symmetric adjacency): the scale scan with `scale = "auto"` choosing among
    `auto_scales`, one scale, or several scales reported as the scan (R: estimateDensityMap() with the diffusion neighborhoods).

    Cells of samples missing from the design or the sample table are dropped before the analysis.

    Parameters
    ----------
    A : scipy.sparse matrix (n_cells x n_cells), symmetric
        The cell graph (e.g. ``adata.obsp["connectivities"]``).
    sample_of_cell : array-like of str (n_cells,)
        The sample of each cell.
    design : Design
        The model (`build_design()`); its rows are the samples.
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    cell_names : array-like (n_cells,), optional
        Index of the result table; None uses 0..cells-1.
    groups : array-like (n_cells,), optional
        Group label per cell (e.g. cell type) for a group-level test per scale (``scan.group_test``); None skips it.
    scale : "auto", float or sequence of float, default "auto"
        Neighborhood scale as a share of the cells: "auto" chooses among `auto_scales`; one value tests that scale; several run
        the scan. Scales are raised to at least 10 cells.
    auto_scales : sequence of float, default (0.01, 0.03, 0.05)
        Candidate scales of "auto" (at least two distinct values in (0, 1)).
    auto_scale_test_ : bool, default True
        Under "auto", raise each q-value to the relabeling p of the scale choice (`auto_scale_test()`).
    effect_scale : {"finest", "best"}, default "finest"
        Scan mode: the effect reported is that of the smallest scale ("finest") or of each cell's best scale ("best").
    alternative : {"two-sided", "greater", "less"}, default "two-sided"
        Alternative of the test.
    kernel_alpha : float, default 0.3
        Pseudo-count of the log density as a fraction of the mean density.
    n_permutations : int, default 999
        Number of relabelings.
    seed : int, default 1
        Seed of the relabelings.
    n_cores : int, default 1
        Threads of the core.
    **options
        Forwarded to `scan_density_scales()` (``post``) and from there to `diff_cell_density_permutations()` (``perm_method``,
        ``block_vars``, ``moderate_perm``, ``moderate_d0``, ``moderate_d0_max``).

    Returns
    -------
    DensityMap
        ``cells`` (per cell p, q, effect, best scale, z-scores), ``scan``, ``scale``, ``scale_mode`` and ``settings``.
    """
    from ._checks import check_choice
    check_choice("effect_scale", effect_scale, ("finest", "best")); check_choice("alternative", alternative, ("two-sided", "greater", "less"))
    spc = pd.Series(np.asarray(sample_of_cell, dtype=object))
    samples = [s for s in design.F.index if s in meta.index and s in set(spc.dropna().astype(str))]
    sidx = {s: i for i, s in enumerate(samples)}
    codes = np.array([sidx.get(str(s), -1) if pd.notna(s) else -1 for s in spc], dtype=np.int64)
    keep = codes >= 0
    if not keep.all():
        A = sp.csc_matrix(A)[keep][:, keep]; codes = codes[keep]
        if groups is not None:
            groups = np.asarray(groups, dtype=object)[keep]
        if cell_names is not None:
            cell_names = np.asarray(cell_names)[keep]
    gl = laplacian(A); N = gl.n
    if isinstance(scale, str) and scale == "auto":
        auto = True; scales = resolve_scales(check_auto_scales(auto_scales), N, 10)
    else:
        auto = False; scales = resolve_scales(scale, N, 10)
    K = len(scales)
    kb = [solve_kernel_beta(gl, round(sc * N), n_vec=16, n_cores=n_cores) for sc in scales]
    sc = scan_density_scales(gl, A, codes, len(samples), design, meta, samples, scales, beta=[b["beta"] for b in kb], self_=[b["self"] for b in kb], off_size=[b["off_size"] for b in kb],
                             alpha=kernel_alpha, alternative=alternative, n_permutations=n_permutations, seed=seed, groups=groups, n_cores=n_cores, **options)
    if auto or K == 1:
        j = 0 if K == 1 else choose_scan_scale(sc.Q, sc.p, sc.best)
        q = sc.Q[:, j].copy(); p = sc.P[:, j]; eff = sc.E[:, j]; scale_used = float(scales[j])
        if K > 1 and auto_scale_test_:
            q = np.maximum(q, sc.auto["p"])
        mode = "auto" if auto else "single"
    else:
        q = sc.q; p = sc.p; eff = sc.E[:, 0] if effect_scale == "finest" else sc.E[np.arange(N), sc.best]; scale_used = None; mode = "scan"
    sg = np.sign(eff); sg[~np.isfinite(sg) | (sg == 0)] = 1
    pa = np.minimum(np.maximum(q, 1e-300), 1 - 1e-16)
    z_adj = sg * qnorm_upper(pa / 2) if alternative == "two-sided" else (np.maximum(qnorm_upper(pa), 0) if alternative == "greater" else np.minimum(-qnorm_upper(pa), 0))
    z_adj[~np.isfinite(q)] = np.nan

    def tz(pv):   # (R: the z-scores of estimateDensityMap(), `pooled` from p and `adj` from q)
        pa = np.minimum(np.maximum(pv, 1e-300), 1 - 1e-16)
        z = sg * qnorm_upper(pa / 2) if alternative == "two-sided" else (np.maximum(qnorm_upper(pa), 0) if alternative == "greater" else np.minimum(-qnorm_upper(pa), 0))
        z[~np.isfinite(pv)] = np.nan
        return z
    cells = pd.DataFrame(dict(p=p, q=q, effect=eff, best=scales[sc.best], z_pooled=tz(p), z_adj=z_adj), index=cell_names if cell_names is not None else np.arange(N))
    return DensityMap(cells=cells, scan=sc, scale=scale_used, scale_mode=mode, settings=dict(scales=list(scales), beta=[b["beta"] for b in kb], n_permutations=sc.B, seed=seed, alternative=alternative,
                                                                                                   kernel_alpha=kernel_alpha, moderate="trend"))
