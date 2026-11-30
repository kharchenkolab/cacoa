"""The composition test (R: lmCoda()): cell-type counts per sample on the centered log-ratio scale, fitted on the sample design
with the contrast and tested by relabeling in the core. The observed loadings, standard errors and statistics are those of the
R package; the relabelings are drawn here (free permutations of the samples, or within the levels of `strata`), so p-values
agree with R's within Monte Carlo error.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import _core
from .model import Design


@dataclass
class Composition:
    """The composition test of a design, from ``composition()`` (R: lmCoda()).

    Attributes
    ----------
    loadings : pandas.Series indexed by cell type
        The contrast's effect on each cell type's clr value (natural log).
    se : pandas.Series indexed by cell type
        Standard errors of the loadings.
    stat : pandas.Series indexed by cell type
        Studentized loadings (loading / se).
    p_value : pandas.Series indexed by cell type
        Two-sided relabeling p-values (add-one unless the relabelings are enumerated).
    p_adjusted : pandas.Series indexed by cell type
        Benjamini-Hochberg adjusted ``p_value``.
    df : int
        Residual degrees of freedom of the fit.
    global_stat : float
        Sum of the squared statistics over the cell types.
    global_p : float
        Relabeling p-value of ``global_stat`` (NaN without relabelings).
    clr : pandas.DataFrame (rows = samples, columns = cell types)
        The centered log ratios that were fitted.
    n_randomizations : int
        Number of relabelings used.
    null_loadings : pandas.DataFrame (rows = cell types, columns = relabelings), optional
        The relabeled statistics at the observed standard errors (R: loadings$perm); None without relabelings.
    reference : list of str
        The reference block: the largest set of cell types unchanged relative to each other (R: referenceBlock()).
    reference_mean : float
        Mean loading of the reference block.
    p_reference : pandas.Series indexed by cell type, optional
        P-value of each cell type's change relative to the reference block, on the same relabelings.
    padj_reference : pandas.Series indexed by cell type, optional
        Benjamini-Hochberg adjusted ``p_reference``.
    se_reference : pandas.Series indexed by cell type, optional
        Standard error of the loading relative to the reference block.
    loo : pandas.DataFrame (rows = samples, columns = cell types), optional
        The loadings refitted with each sample left out (R: codaLooLoadings()); None for fewer than 4 samples or a random
        baseline.
    predicted : pandas.DataFrame (rows = cell types), optional
        Fitted proportions at the contrast's endpoints: ``baseline``, ``target``, ``delta`` and the ``*_lo`` / ``*_hi`` bounds.
    tree : pandas.DataFrame, optional
        The nodes of the contrast tree (``contrast_tree()``).
    counts : pandas.DataFrame (rows = samples, columns = cell types), optional
        The counts tested.
    levels : tuple of str, default ("reference", "target")
        Labels of the contrast's two endpoints.
    design : Design, optional
        The design tested (used by ``sample_diagnostics()``).
    random : dict, optional
        With ``random_baseline=True``: the grouping variable (``group``), the variance ratio ``theta`` and ``icc`` per cell
        type, and the GLS ``global_stat`` and ``global_p``; None otherwise.
    """
    loadings: pd.Series        # clr contrast effect per cell type
    se: pd.Series
    stat: pd.Series            # studentized loading
    p_value: pd.Series         # relabeling p-value per cell type (add-one)
    p_adjusted: pd.Series      # Benjamini-Hochberg over cell types
    df: int
    global_stat: float         # sum of the squared statistics
    global_p: float
    clr: pd.DataFrame          # samples x cell types
    n_randomizations: int
    null_loadings: pd.DataFrame | None = None   # cell types x relabelings: the randomized t statistics at the observed standard errors (R: loadings$perm)
    reference: list = field(default_factory=list)   # the reference block (R: referenceBlock())
    reference_mean: float = 0.0                 # the block's mean loading
    p_reference: pd.Series | None = None        # each cell type against the reference block, same relabelings (R: referenceRelativeP())
    padj_reference: pd.Series | None = None
    se_reference: pd.Series | None = None       # standard error of the loading relative to the reference block
    loo: pd.DataFrame | None = None             # samples x cell types: the loadings refitted with each sample left out (R: codaLooLoadings())
    predicted: pd.DataFrame | None = None       # cell types x (baseline, target, delta, *_lo, *_hi): the fitted compositions at the contrast's endpoints
    tree: pd.DataFrame | None = None            # the contrast tree's nodes (R: contrastTree()$nodes)
    counts: pd.DataFrame | None = None          # samples x cell types: the counts tested
    levels: tuple = ("reference", "target")     # the contrast's endpoints, for labels
    design: object = None                       # the model's Design (for the per-sample diagnostics)
    random: dict | None = None                  # random baseline (random_baseline=True): group, theta and icc per cell type, the global test

    def table(self, center: str = "none") -> pd.DataFrame:
        """One row per cell type: the loading (natural log; `center="reference"`: relative to the reference block), its standard
        error, the relabeling p-value and the Benjamini-Hochberg adjusted one, and whether it is in the reference block.

        Parameters
        ----------
        center : str, default "none"
            ``"none"``: the loadings as fitted, with ``p_value``; ``"reference"``: relative to the reference block, with
            ``se_reference`` and ``p_reference`` (as ``"none"`` when there is no reference block).

        Returns
        -------
        pandas.DataFrame (rows = cell types)
            Columns ``loading``, ``se``, ``stat``, ``p``, ``padj`` and ``reference`` (bool).
        """
        if center not in ("none", "reference"):
            raise ValueError("center must be 'none' or 'reference'")
        ref = center == "reference" and self.p_reference is not None
        l = self.loadings - self.reference_mean if ref else self.loadings
        return pd.DataFrame({"loading": l, "se": self.se_reference if ref else self.se, "stat": self.stat,
                             "p": self.p_reference if ref else self.p_value, "padj": self.padj_reference if ref else self.p_adjusted,
                             "reference": self.loadings.index.isin(self.reference)})

    def sample_diagnostics(self) -> pd.DataFrame:
        """Per sample and cell type (R: codaSampleDiagnostics()): the counts and proportions, the clr value and its fit (log2),
        the fitted proportion, the studentized residual of the log ratio and the influence on the loading (the change of the
        loading when the sample is left out, in standard errors), and the sample's leverage.

        Returns
        -------
        pandas.DataFrame
            One row per sample and cell type: ``sample``, ``celltype``, ``count``, ``n_cells``, ``proportion``, ``clr``,
            ``fitted_clr``, ``fitted_proportion``, ``residual``, ``influence`` and ``leverage``.
        """
        F = self.design.F.loc[self.clr.index].to_numpy(); c = self.design.contrast.reindex(self.design.F.columns).to_numpy(); Y = self.clr.to_numpy()
        Q, R = np.linalg.qr(F); rk = np.linalg.matrix_rank(F); df = F.shape[0] - rk
        coef = np.linalg.lstsq(F, Y, rcond=None)[0]; fit = F @ coef; rs = Y - fit
        h = np.minimum(np.sum(np.linalg.svd(F, full_matrices=False)[0][:, :rk] ** 2, axis=1), 1); s = np.sqrt(np.sum(rs ** 2, axis=0) / max(df, 1))
        rstud = rs / s / np.sqrt(np.maximum(1 - h, 1e-8))[:, None]
        XtXi = np.linalg.pinv(F.T @ F); a = F @ XtXi @ c; se = np.sqrt(c @ XtXi @ c) * s
        infl = (-(a / np.maximum(1 - h, 1e-8))[:, None] * rs) / se
        fp = np.exp(fit); fp = fp / fp.sum(axis=1, keepdims=True); cn = self.counts.loc[self.clr.index, self.clr.columns].to_numpy(dtype=float); n = cn.sum(axis=1)
        cts = list(self.clr.columns); sm = list(self.clr.index); ns, nc = len(sm), len(cts)
        return pd.DataFrame({"sample": np.repeat(sm, nc), "celltype": np.tile(cts, ns), "count": cn.ravel(), "n_cells": np.repeat(n, nc), "proportion": (cn / n[:, None]).ravel(),
                             "clr": Y.ravel() / np.log(2), "fitted_clr": fit.ravel() / np.log(2), "fitted_proportion": fp.ravel(), "residual": rstud.ravel(),
                             "influence": infl.ravel(), "leverage": np.repeat(h, nc)})

    def jackknife_interval(self, center: str = "reference", level: float = 0.95) -> pd.DataFrame | None:
        """The jackknife interval of each loading (natural log) from the leave-one-out refits, centered on the reference block
        or not (R: plotCodaLoadings(interval = "jackknife")).

        Parameters
        ----------
        center : str, default "reference"
            ``"reference"``: loadings relative to the reference block (when there is one); any other value: as fitted.
        level : float in (0, 1), default 0.95
            Coverage of the normal interval.

        Returns
        -------
        pandas.DataFrame (rows = cell types) or None
            Columns ``lo`` and ``hi``; None without leave-one-out loadings.
        """
        from scipy.stats import norm
        if self.loo is None:
            return None
        lo = self.loo[self.loadings.index]
        if center == "reference" and self.reference:
            lo = lo.sub(lo[self.reference].mean(axis=1), axis=0)
        nj = len(lo); sej = np.sqrt((nj - 1) / nj * ((lo - lo.mean()) ** 2).sum()); zq = norm.ppf(1 - (1 - level) / 2)
        v = self.loadings - (self.reference_mean if center == "reference" and self.reference else 0)
        return pd.DataFrame({"lo": v - zq * sej, "hi": v + zq * sej})


def clr_coordinates(counts: pd.DataFrame, zero_pseudocount: float = 0.5, scale_pseudocount: bool = True) -> pd.DataFrame:
    """Centered log ratios of the cell-type counts per sample, with the pseudocount scaled by the sample's cell number
    (R: computeILRMatrix() mapped back through the basis).

    Parameters
    ----------
    counts : pandas.DataFrame (rows = samples, columns = cell types)
        Cell counts; every sample needs a positive total.
    zero_pseudocount : float, default 0.5
        Pseudocount added to every count.
    scale_pseudocount : bool, default True
        Scale the pseudocount by the sample's total over the median total; False adds it as is.

    Returns
    -------
    pandas.DataFrame (rows = samples, columns = cell types)
        Centered log ratios (natural log); each row sums to zero.
    """
    x = counts.to_numpy(dtype=float)
    n_s = x.sum(axis=1)
    if np.any(n_s <= 0):
        raise ValueError("some samples have zero total count")
    x = x + (zero_pseudocount * n_s / np.median(n_s))[:, None] if scale_pseudocount else x + zero_pseudocount
    freqs = x / x.sum(axis=1, keepdims=True)
    lg = np.log(freqs)
    return pd.DataFrame(lg - lg.mean(axis=1, keepdims=True), index=counts.index, columns=counts.columns)


def draw_permutations(n: int, n_randomizations: int, strata=None, seed: int | None = None, labels=None) -> np.ndarray:
    """n x B matrix of 0-based permutations of the samples, within the levels of `strata` when given, drawn by the core's
    portable generator (the same seed gives the same draws in R once R takes its draws from the core).

    Parameters
    ----------
    n : int
        Number of samples.
    n_randomizations : int
        Number of permutations B.
    strata : array-like of length n, optional
        Stratum of each sample; samples are permuted only within a stratum. None permutes all samples freely.
    seed : int, optional
        Seed of the core's generator; None uses 1.
    labels : array-like of length n, optional
        Label of each sample, passed to the core's plan codes; it does not change the random draws.

    Returns
    -------
    numpy.ndarray (n x B), Fortran order
        0-based permutation indices, one column per permutation.
    """
    stratum = np.zeros(n, dtype=np.int32) if strata is None else pd.factorize(np.asarray(strata))[0].astype(np.int32)
    label = np.arange(n, dtype=np.int32) if labels is None else pd.factorize(np.asarray(labels))[0].astype(np.int32)
    return np.asfortranarray(_core.draw_permutations(np.ones(n, dtype=np.int32), stratum, label, None, None, None, int(n_randomizations), 1 if seed is None else int(seed)))


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (R: p.adjust(method = "BH")).

    Parameters
    ----------
    p : numpy.ndarray (1-D)
        P-values, without missing values (see ``cacoa.shifts.bh_adjust`` for NaN-tolerant adjustment).

    Returns
    -------
    numpy.ndarray
        The adjusted p-values, in the input order.
    """
    p = np.asarray(p, dtype=float); n = len(p); o = np.argsort(-p); q = np.empty(n)
    q[o] = np.minimum.accumulate(n / np.arange(n, 0, -1) * p[o])
    return np.minimum(q, 1.0)


def composition(counts: pd.DataFrame, design: Design, n_randomizations: int = 999, seed: int | None = None, strata=None,
                scheme: str = "auto", meta: pd.DataFrame | None = None, zero_pseudocount: float = 0.5, scale_pseudocount: bool = True,
                n_cores: int = 1, random_baseline: bool = False) -> Composition:
    """Composition test of `design` on the cell-type counts per sample (rows = samples of the design, columns = cell types).
    With `meta` (the sample table) the relabelings follow the model's plan (R: permutationPlan(); the scheme "auto" as there);
    otherwise free permutations, or within `strata`.

    `random_baseline=True` (R: `lmCoda(random.baseline = TRUE)`) fits the model's grouping term `(1 | g)` as a random baseline
    per level of `g` instead of restricting the relabelings to the levels: generalized least squares with the variance ratio
    estimated by REML per cell type, tested by its t statistic on `n_randomizations` free relabelings of the whitened residuals,
    on which the whole fit (the variance ratio included) is repeated. Every level that holds one value of the tested variable
    then contributes to the estimate. Needs `meta` and one grouping term; the result has no leave-one-out loadings (R draws the
    model interval) and carries `random` (the grouping variable, the variance ratio and the intraclass correlation per cell type).

    Parameters
    ----------
    counts : pandas.DataFrame (rows = samples, columns = cell types)
        Cell counts per sample and cell type; rows must include the design's samples (other rows are ignored).
    design : Design
        From ``build_design()``: the design matrices and the contrast.
    n_randomizations : int, default 999
        Number of relabelings for the p-values (all of them when the plan enumerates fewer); 0 fits without p-values.
    seed : int, optional
        Seed of the relabelings (the core's generator); None uses 1.
    strata : pandas.Series indexed by sample, or array-like in the design's row order, optional
        Without ``meta``: permute the samples only within its levels; None permutes freely. Ignored with ``meta``.
    scheme : str, default "auto"
        ``"block"`` (fit the full design ``F``, exchange its rows), ``"freedman-lane"`` (fit the contrast column with the
        nuisance columns, exchange residuals) or ``"auto"``: the plan's choice with ``meta``, else Freedman-Lane.
    meta : pandas.DataFrame (rows = samples), optional
        The sample table; when given, the relabelings follow ``build_plan(design, meta, scheme)``. None: free or stratified
        permutations. Required for ``random_baseline``.
    zero_pseudocount : float, default 0.5
        Pseudocount of the clr transform (``clr_coordinates()``).
    scale_pseudocount : bool, default True
        Scale the pseudocount by the sample's total over the median total.
    n_cores : int, default 1
        Threads of the core's fit and relabelings.
    random_baseline : bool, default False
        Fit the grouping term ``(1 | g)`` as a random baseline per level (GLS, REML variance ratio) on free relabelings.

    Returns
    -------
    Composition
        Loadings, standard errors, statistics and relabeling p-values per cell type, the global test, the reference block
        and reference-relative p-values, the contrast tree, the leave-one-out loadings and the predicted compositions.
    """
    if random_baseline:
        if meta is None or len(design.block_vars) != 1:
            raise ValueError("random_baseline=True needs the sample table (meta) and one grouping term (1 | g) in the formula")
        if n_randomizations < 1:
            raise ValueError("random_baseline=True needs relabelings (n_randomizations >= 1)")
    counts = counts.loc[design.F.index]
    Yc = clr_coordinates(counts, zero_pseudocount, scale_pseudocount)
    n = len(Yc)
    plan = None
    if meta is not None:
        from .plan import build_plan
        plan = build_plan(design, meta, scheme=scheme, n_permutations=n_randomizations)
        scheme = plan.scheme
    elif scheme == "auto":
        scheme = "freedman-lane"
    if scheme == "freedman-lane":
        X, Z, cvec = design.X.to_numpy(), (None if design.Z is None else design.Z.to_numpy()), np.array([1.0])
    elif scheme == "block":
        X, Z, cvec = design.F.to_numpy(), None, design.contrast.to_numpy()
    else:
        raise ValueError("scheme must be 'freedman-lane' or 'block'")
    if strata is not None:
        strata = np.asarray(pd.Series(strata).loc[design.F.index] if isinstance(strata, pd.Series) else strata)
    if plan is not None and n_randomizations > 0:
        P = plan.draw(1 if seed is None else int(seed)); n_randomizations = P.shape[1]
    else:
        P = draw_permutations(n, n_randomizations, strata, seed) if n_randomizations > 0 else None
    r = _core.fit_and_randomize(np.asfortranarray(X), np.asfortranarray(Yc.to_numpy()), np.ascontiguousarray(cvec),
                                None if Z is None else np.asfortranarray(Z), None if P is None else np.asfortranarray(P),
                                n_randomizations, "two-sided", False, n_randomizations > 0, "none", "drop", "t", int(n_cores), True)
    types = Yc.columns
    stat = pd.Series(r["stat"], index=types); p = pd.Series(r["p_value"], index=types)
    gstat = float(np.sum(stat.to_numpy() ** 2)); gp = float("nan")
    exhaustive = plan is not None and plan.exhaustive
    if exhaustive:   # the identity is among the enumerated relabelings: count over the set itself (R: relabelingPValue())
        p = pd.Series(np.minimum(1.0, np.maximum(np.round(p.to_numpy() * (n_randomizations + 1) - 1), 1.0) / n_randomizations), index=types)
    if n_randomizations > 0:
        T = np.nansum(r["sampled_stats"] ** 2, axis=1)   # per relabeling, over the cell types
        add1 = 0.0 if exhaustive else 1.0
        gp = (np.sum(T >= gstat - 1e-12) + add1) / (n_randomizations + add1)
    loadings = pd.Series(r["effect"], index=types); se = pd.Series(r["se"], index=types); df = int(r["df"][0])
    extra = {}
    if n_randomizations > 0:
        tp = np.asarray(r["sampled_stats"], dtype=float).T * np.asarray(r["se"], dtype=float)[:, None]; ep = np.asarray(r["sampled_effects"], dtype=float).T
        bad = ~np.isfinite(tp); tp[bad] = ep[bad]
    rnd = None
    if random_baseline:   # R: lmCoda(random.baseline = TRUE): GLS loadings and their t statistics on free relabelings from the core's generator
        g = meta.loc[Yc.index, design.block_vars[0]]
        if g.isna().any():
            raise ValueError("missing values in the grouping variable")
        gc = pd.factorize(g.astype(str), sort=True)[0].astype(np.int32)
        B = int(n_randomizations); Pm = draw_permutations(n, B, seed=1 if seed is None else int(seed))
        from . import random_intercept_contrast
        rnd = random_intercept_contrast(Yc.to_numpy(), design.F.loc[Yc.index].to_numpy(), design.contrast.reindex(design.F.columns).to_numpy(), gc, Pm, n_cores=n_cores)
        est = np.asarray(rnd["est"], dtype=float); sev = np.asarray(rnd["se"], dtype=float); tt = est / sev; tpm = np.asarray(rnd["t_perm"], dtype=float)
        loadings = pd.Series(est, index=types); se = pd.Series(sev, index=types); stat = pd.Series(tt, index=types); df = int(rnd["df"])
        p = pd.Series((np.sum(np.abs(tpm) >= np.abs(tt)[:, None] - 1e-12, axis=1) + 1) / (B + 1), index=types)
        gstat = float(np.sum(tt ** 2)); gperm = np.sum(tpm ** 2, axis=0); gp = float((np.sum(gperm >= gstat) + 1) / (B + 1))
        tp = tpm * sev[:, None]; n_randomizations = B
        theta = pd.Series(np.asarray(rnd["theta"], dtype=float), index=types)
        extra["random"] = {"group": design.block_vars[0], "theta": theta, "icc": theta / (1 + theta), "global_stat": gstat, "global_p": gp}
    if n_randomizations > 0:
        P = pd.DataFrame(tp, index=types); extra["null_loadings"] = P
        ref = reference_block(loadings, P)
        extra["reference"] = ref; extra["reference_mean"] = float(loadings[ref].mean())
        pr = reference_relative_p(loadings, P, ref); extra["p_reference"] = pr; extra["padj_reference"] = pd.Series(bh_adjust(pr.to_numpy()), index=types)
        extra["tree"] = contrast_tree(loadings, P)
    Fm = design.F.loc[Yc.index].to_numpy(); cF = design.contrast.reindex(design.F.columns).to_numpy(); Y = Yc.to_numpy()
    ser, loo = _reference_se_and_loo(Fm, cF, Y, extra.get("reference", []), types)
    if rnd is not None:   # the reference-relative errors from the GLS fit of each log ratio (R: remlVarianceRatio() per cell type); no jackknife
        loo = None
        if extra.get("reference"):   # (without a reference block R keeps the least-squares errors here)
            ser = _reference_se_random(Fm, cF, Y, extra["reference"], types, gc)
    if ser is not None:
        extra["se_reference"] = ser
    if loo is not None:
        extra["loo"] = pd.DataFrame(loo, index=Yc.index, columns=types)
    try:
        extra["predicted"] = predicted_composition(design, Yc)
    except Exception:   # a design without endpoints (an unsupported contrast): no predicted compositions
        pass
    lv = (str(design.reference), str(design.target)) if design.target is not None else (f"{design.tested} - 1", design.tested)
    return Composition(loadings=loadings, se=se, stat=stat, p_value=p,
                       p_adjusted=pd.Series(bh_adjust(p.to_numpy()), index=types), df=df, global_stat=gstat, global_p=gp,
                       clr=Yc, n_randomizations=n_randomizations, counts=counts, levels=lv, design=design, **extra)


def _balance_vector(plus, minus, types) -> np.ndarray:
    """The orthonormal balance vector of the partition (plus, minus) over `types` (R: balanceVector())."""
    n1, n2 = len(plus), len(minus); v = pd.Series(0.0, index=types); v[list(plus)] = 1 / n1; v[list(minus)] = -1 / n2
    return v.to_numpy() * np.sqrt(n1 * n2 / (n1 + n2))


def reference_block(l: pd.Series, P: pd.DataFrame, p_thresh: float = 0.05, size_frac: float = 0.5, tol: float = 1e-12) -> list:
    """The largest block of cell types unchanged relative to each other (R: referenceBlock()): agglomerative merging of the
    groups whose balance has the largest permutation p-value, while it is at least `p_thresh`; among the blocks within
    `size_frac` of the largest, the one whose mean loading is nearest zero. A relabeling counts when its balance is at least
    the observed one within `tol` (the identity and its exact ties always count).

    Parameters
    ----------
    l : pandas.Series indexed by cell type
        The observed loadings.
    P : pandas.DataFrame (rows = cell types, columns = relabelings)
        The null loadings (``Composition.null_loadings``); rows must include the index of ``l``.
    p_thresh : float in (0, 1), default 0.05
        Merging stops when the largest balance p-value between two groups is below this.
    size_frac : float in (0, 1], default 0.5
        Candidate blocks are those at least this fraction of the largest block's size.
    tol : float, default 1e-12
        Tolerance of the comparison of relabeled and observed balances.

    Returns
    -------
    list of str
        The cell types of the reference block, in the order of ``l``.
    """
    types = list(l.index); Pm = P.loc[types].to_numpy(); lv = l.to_numpy(); B = Pm.shape[1]

    def pair_p(a, b):
        v = _balance_vector(a, b, types); d = float(np.sum(v * lv)); dp = v @ Pm
        return (np.sum(np.abs(dp) >= abs(d) - tol) + 1) / (B + 1)
    clusters = [[t] for t in types]
    while len(clusters) > 1:
        n = len(clusters); best, bi, bj = -1.0, 0, 1
        for i in range(n - 1):
            for j in range(i + 1, n):
                pij = pair_p(clusters[i], clusters[j])
                if pij > best:
                    best, bi, bj = pij, i, j
        if best < p_thresh:
            break
        clusters[bi] = clusters[bi] + clusters[bj]; del clusters[bj]
    sizes = np.array([len(c) for c in clusters]); cand = [i for i in range(len(clusters)) if sizes[i] >= size_frac * sizes.max()]
    cand.sort(key=lambda i: (abs(float(np.mean(l[clusters[i]]))), -sizes[i]))
    members = set(clusters[cand[0]])
    return [t for t in types if t in members]


def reference_relative_p(l: pd.Series, P: pd.DataFrame, ref: list) -> pd.Series:
    """Each cell type's change relative to the reference block against the same statistic on the null loadings (R:
    referenceRelativeP()).

    Parameters
    ----------
    l : pandas.Series indexed by cell type
        The observed loadings.
    P : pandas.DataFrame (rows = cell types, columns = relabelings)
        The null loadings; rows must include the index of ``l``.
    ref : list of str
        The reference block (``reference_block()``).

    Returns
    -------
    pandas.Series indexed by cell type
        Two-sided add-one p-values of the loading minus the block's mean loading.
    """
    Pm = P.loc[l.index]; stat = l - l[ref].mean(); null = Pm - Pm.loc[ref].mean(axis=0)
    B = Pm.shape[1]
    return pd.Series((np.sum(np.abs(null.to_numpy()) >= np.abs(stat.to_numpy())[:, None] - 1e-12, axis=1) + 1) / (B + 1), index=l.index)


def contrast_tree(l: pd.Series, P: pd.DataFrame, alpha: float = 0.05) -> pd.DataFrame:
    """The contrast tree (R: contrastTree(split = "effect")): a sequential binary partition of the cell types, each set split
    where the balance of the loadings in sorted order is largest; per node the effect, the log2 ratio of the two sides,
    the permutation p-value, BH-adjusted, and the share of the shift explained.

    Parameters
    ----------
    l : pandas.Series indexed by cell type
        The observed loadings.
    P : pandas.DataFrame (rows = cell types, columns = relabelings)
        The null loadings; rows must include the index of ``l``.
    alpha : float in (0, 1), default 0.05
        Threshold on the adjusted p-value for the ``significant`` column.

    Returns
    -------
    pandas.DataFrame
        One row per node: ``node``, ``parent``, ``depth``, ``n_plus``, ``n_minus``, ``plus``, ``minus`` (comma-joined cell
        types), ``effect``, ``log_ratio``, ``log2_ratio``, ``sd_null``, ``p``, ``share``, ``padj``, ``significant`` and
        ``cum_share``.
    """
    types = list(l.index); Pm = P.loc[types]; B = Pm.shape[1]; total = float(np.sum(l.to_numpy() ** 2)); rows = []
    queue = [(list(l.sort_values(kind="stable").index), 0, 0)]
    while queue:
        m, parent, depth = queue.pop(0); lm = l[m].to_numpy(); Pmm = Pm.loc[m].to_numpy(); best = None
        for j in range(1, len(m)):
            minus, plus = m[:j], m[j:]; v = _balance_vector(plus, minus, m); eff = float(np.sum(v * lm))
            if best is None or eff ** 2 > best[0]:
                best = (eff ** 2, plus, minus, eff, v @ Pmm)
        _, plus, minus, eff, null = best; k = len(rows) + 1
        lr = float(l[plus].mean() - l[minus].mean())
        rows.append(dict(node=k, parent=parent, depth=depth, n_plus=len(plus), n_minus=len(minus), plus=",".join(plus), minus=",".join(minus), effect=eff,
                         log_ratio=lr, log2_ratio=lr / np.log(2), sd_null=float(np.std(null, ddof=1)), p=(np.sum(np.abs(null) >= abs(eff) - 1e-12) + 1) / (B + 1),
                         share=eff ** 2 / total if total > 0 else np.nan))
        if len(minus) > 1:
            queue.append((minus, k, depth + 1))
        if len(plus) > 1:
            queue.append((plus, k, depth + 1))
    d = pd.DataFrame(rows); d["padj"] = bh_adjust(d["p"].to_numpy()); d["significant"] = d["padj"] <= alpha
    o = np.argsort(-d["share"].to_numpy(), kind="stable"); cs = np.empty(len(d)); cs[o] = np.cumsum(d["share"].to_numpy()[o]); d["cum_share"] = cs
    return d


def _reference_se_and_loo(F: np.ndarray, c: np.ndarray, Y: np.ndarray, ref: list, types):
    """The standard error of each loading relative to the reference block (least squares on the clr values, as R's lmCoda())
    and the leave-one-sample-out loadings (R: codaLooLoadings())."""
    n, k = F.shape; rank = np.linalg.matrix_rank(F); df = n - rank; ser = loo = None
    if df >= 1:
        XtXi = np.linalg.pinv(F.T @ F); cc = float(c @ XtXi @ c); coef = np.linalg.lstsq(F, Y, rcond=None)[0]; rs = Y - F @ coef
        idx = [list(types).index(t) for t in ref]
        rr = rs - rs[:, idx].mean(axis=1, keepdims=True) if idx else rs
        ser = pd.Series(np.sqrt(cc * np.sum(rr ** 2, axis=0) / df), index=types)
    if n >= 4:
        loo = np.vstack([c @ np.linalg.lstsq(np.delete(F, i, axis=0), np.delete(Y, i, axis=0), rcond=None)[0] for i in range(n)])
    return ser, loo


REML_GRID = np.concatenate([[0.0], 10 ** np.linspace(-2, 2, 25)])


def group_whitener(g: np.ndarray, theta: float):
    """V^(-1/2) of a random intercept per group with variance ratio theta, as a function of a samples x k matrix (R:
    groupWhitener()): M - k_b mean_b(M), k_b = 1 - 1 / sqrt(1 + m_b theta) per group b of size m_b.

    Parameters
    ----------
    g : numpy.ndarray of int, one entry per sample
        0-based group codes (levels of the grouping variable).
    theta : float, >= 0
        Variance ratio of the random intercept to the residual variance.

    Returns
    -------
    callable
        A function of an array with one row (first-axis entry) per sample, returning the whitened array of the same shape.
    """
    m = np.bincount(g)[g].astype(float); k = 1 - 1 / np.sqrt(1 + m * theta)

    def W(M):
        M = np.asarray(M, dtype=float); M2 = M.reshape(len(g), -1); S = np.zeros((g.max() + 1, M2.shape[1])); np.add.at(S, g, M2)
        out = M2 - (S[g] / m[:, None]) * k[:, None]
        return out.reshape(M.shape)
    return W


def reml_variance_ratio(Y: np.ndarray, F: np.ndarray, g: np.ndarray, grid=REML_GRID) -> float:
    """The restricted maximum likelihood estimate of theta for the columns of Y (one common value), profiled over `grid` (R:
    remlVarianceRatio()).

    Parameters
    ----------
    Y : numpy.ndarray (samples x k, or one value per sample)
        Responses sharing the variance ratio.
    F : numpy.ndarray (n_samples x coefficients)
        The fixed-effect design.
    g : numpy.ndarray of int, one entry per sample
        0-based group codes.
    grid : numpy.ndarray, default REML_GRID
        Candidate values of theta (default: 0 and 25 log-spaced values from 0.01 to 100).

    Returns
    -------
    float
        The candidate with the smallest REML criterion (the first of ``grid`` when none can be evaluated).
    """
    Y = np.asarray(Y, dtype=float).reshape(len(g), -1); n = F.shape[0]; mb = np.bincount(g).astype(float); best, arg = np.inf, grid[0]
    for th in grid:
        W = group_whitener(g, th); Fw = W(F); Q, R = np.linalg.qr(Fw); p = np.linalg.matrix_rank(Fw)
        res = W(Y) - Q @ (Q.T @ W(Y)); rss = np.sum(res ** 2, axis=0)
        if n - p < 1 or np.any(rss <= 0):
            continue
        crit = float(np.sum((n - p) * np.log(rss / (n - p))) + Y.shape[1] * (np.sum(np.log(1 + mb * th)) + 2 * np.sum(np.log(np.abs(np.diag(R)[:p])))))
        if crit < best:
            best, arg = crit, th
    return float(arg)


def _reference_se_random(F: np.ndarray, c: np.ndarray, Y: np.ndarray, ref: list, types, g: np.ndarray) -> pd.Series:
    """Standard errors of the loadings relative to the reference block under the random baseline: per cell type the GLS fit of
    its log ratio to the block, with its own REML variance ratio (R: lmCoda(random.baseline = TRUE), `se.ref`)."""
    idx = [list(types).index(t) for t in ref]; Yr = Y - Y[:, idx].mean(axis=1, keepdims=True); out = np.empty(Y.shape[1])
    for j in range(Y.shape[1]):
        th = reml_variance_ratio(Yr[:, j], F, g); W = group_whitener(g, th); Fw = W(F); yw = W(Yr[:, j])
        XtXi = np.linalg.inv(Fw.T @ Fw); res = yw - Fw @ (XtXi @ (Fw.T @ yw)); rank = np.linalg.matrix_rank(Fw)
        out[j] = np.sqrt(float(c @ XtXi @ c) * float(res @ res) / (len(g) - rank))
    return pd.Series(out, index=types)


def endpoint_rows(design: Design) -> tuple:
    """The design rows of the contrast's two endpoints (R: the contrast's `endpoints_F`): the tested variable at the reference
    and target levels (or at its mean and mean + 1), the other factors at their first level, numeric covariates at their mean.

    Parameters
    ----------
    design : Design
        From ``build_design()``.

    Returns
    -------
    tuple of two numpy.ndarray
        (reference row, target row), each with one entry per column of ``design.F``.
    """
    cols = list(design.F.columns); F = design.F

    def row(level=None, value=None):
        out = []
        for col in cols:
            v = 1.0
            for part in col.split(":"):
                if part == "(Intercept)":
                    continue
                if design.target is not None and part.startswith(design.tested) and part[len(design.tested):] in (design.reference, design.target):
                    v *= 1.0 if part[len(design.tested):] == level else 0.0
                elif part == design.tested and value is not None:
                    v *= value
                elif part in design.numeric_ref:
                    v *= design.numeric_ref[part]
                elif part in cols and len(np.unique(F[part])) > 2:   # a numeric covariate's column: its mean
                    v *= float(F[part].mean())
                else:   # a dummy of another factor: its first level
                    v *= 0.0
            out.append(v)
        return np.array(out)
    if design.target is not None:
        return row(level=design.reference), row(level=design.target)
    a, b = design.numeric_endpoints
    return row(value=a), row(value=b)


def predicted_composition(design: Design, Yc: pd.DataFrame, level: float = 0.95, n_draws: int = 4000, seed: int = 1) -> pd.DataFrame:
    """The fitted compositions at the contrast's endpoints with intervals (R: lmCoda()$contrast$predicted): the least-squares
    fit of the clr values at the endpoint rows, mapped to proportions; the intervals from draws of the multivariate t of
    the fit in an orthonormal log-ratio basis (R's predictedCompositionCI(); the draws differ, so the bounds agree with R's
    within Monte Carlo error).

    Parameters
    ----------
    design : Design
        From ``build_design()``; its rows must include those of ``Yc``.
    Yc : pandas.DataFrame (rows = samples, columns = cell types)
        The clr values (``clr_coordinates()``).
    level : float in (0, 1), default 0.95
        Coverage of the intervals.
    n_draws : int, default 4000
        Number of draws for the intervals.
    seed : int, default 1
        Seed of numpy's generator for the draws.

    Returns
    -------
    pandas.DataFrame (rows = cell types)
        ``baseline`` and ``target`` proportions, ``delta`` (target - baseline) and, with at least 2 residual degrees of
        freedom, ``baseline_lo``, ``baseline_hi``, ``target_lo`` and ``target_hi``.
    """
    from scipy.linalg import helmert
    F = design.F.loc[Yc.index].to_numpy(); Y = Yc.to_numpy(); n, D = Y.shape
    H = helmert(D).T                                   # D x (D-1), orthonormal and orthogonal to the ones
    Z = Y @ H; coef = np.linalg.lstsq(F, Z, rcond=None)[0]; df = n - np.linalg.matrix_rank(F)
    den, num = endpoint_rows(design)
    soft = lambda z: (lambda e: e / e.sum(axis=-1, keepdims=True))(np.exp(z @ H.T))
    out = pd.DataFrame({"baseline": soft(den @ coef), "target": soft(num @ coef)}, index=Yc.columns); out["delta"] = out["target"] - out["baseline"]
    if df >= 2:
        R = Z - F @ coef; Sigma = R.T @ R / df; XtXi = np.linalg.pinv(F.T @ F)
        w, V = np.linalg.eigh(Sigma); L = V * np.sqrt(np.clip(w, 0, None)); rng = np.random.default_rng(seed)
        for name, x in (("baseline", den), ("target", num)):
            v = float(x @ XtXi @ x); U = rng.standard_normal((n_draws, D - 1)) @ L.T * np.sqrt(v); W = np.sqrt(rng.chisquare(df, n_draws) / df)
            Pd = soft(U / W[:, None] + x @ coef); q = np.quantile(Pd, [(1 - level) / 2, 1 - (1 - level) / 2], axis=0)
            out[name + "_lo"] = q[0]; out[name + "_hi"] = q[1]
    return out
