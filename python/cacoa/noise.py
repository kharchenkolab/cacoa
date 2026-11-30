"""The sampling-noise model of the normalized neighborhood profiles (R: shift_noise.R): the Poisson variance table, the binned
curves and their smoother, and the fit of the phi (within-unit heterogeneity) and tau2 (between-sample floor) curves on a set
of units. The smoother is the core's exact local quadratic fit (R: `smoother = "core"`); R's default loess surface is
interpolated and differs from it by up to a few percent, so R results made with the default are not reproduced exactly.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
from scipy.stats import poisson

from . import _core

MU_GRID = np.round(np.arange(-7, -1 + 1e-9, 0.05), 10)

_table = None


def poisson_table() -> dict:
    """Var(log10(s Y + 1)) for Y ~ Poisson(lambda) on grids of log10(lambda) in [-3, 3] and log10(s) in [-5, 4]
    (R: shiftPoissonTable()). Computed once per session.

    Returns
    -------
    dict
        ``lam_grid`` (log10 lambda, step 0.05), ``s_grid`` (log10 s, step 0.1) and ``V1`` (lambda x s matrix of variances).
    """
    global _table
    if _table is not None:
        return _table
    lam = np.round(np.arange(-3, 3 + 1e-9, 0.05), 10); sg = np.round(np.arange(-5, 4 + 1e-9, 0.1), 10)
    V = np.empty((len(lam), len(sg)))
    for i, l in enumerate(lam):
        L = 10.0 ** l; ymax = int(poisson.ppf(1 - 1e-13, L)); y = np.arange(ymax + 1); p = poisson.pmf(y, L); p = p / p.sum()
        tt = np.log10(np.outer(y, 10.0 ** sg) + 1)
        m = (p[:, None] * tt).sum(axis=0); V[i] = (p[:, None] * tt ** 2).sum(axis=0) - m ** 2
    _table = dict(lam_grid=lam, s_grid=sg, V1=np.maximum(V, 0))
    return _table


def local_quadratic_fit(x, y, w, xout, span: float = 0.5) -> np.ndarray:
    """The core's exact local quadratic fit (weighted, tricube neighborhood of `span`) evaluated at `xout`.

    Parameters
    ----------
    x : array-like of float (points,)
        Predictor.
    y : array-like of float (points,)
        Response.
    w : array-like of float (points,)
        Weights.
    xout : array-like of float
        Where to evaluate the fit.
    span : float, default 0.5
        Share of the points in each local fit.

    Returns
    -------
    numpy.ndarray of float
        The fitted values at `xout` (flattened).
    """
    f = lambda a: np.ascontiguousarray(np.asarray(a, dtype=np.float64).ravel())
    return np.asarray(_core.local_quadratic_fit(f(x), f(y), f(w), span, f(xout)))


def binned_noise_curve(mu, val, mu_grid=MU_GRID, cap: float = 0.999, min_bin: int = 20):
    """Per bin of mu (width 0.1) the mean of the values capped at the bin's 99.9 % quantile, smoothed over the bin centers
    (weights sqrt(bin size)) and evaluated on mu_grid, held flat outside the fitted range (R: binnedNoiseCurve(smoother =
    "core")).

    Parameters
    ----------
    mu : array-like of float (points,)
        log10 of the mean expression share per point; non-finite points are dropped.
    val : array-like of float (points,)
        Values to bin (e.g. the phi or tau2 moment estimates).
    mu_grid : array-like of float, default -7 to -1 in steps of 0.05
        Where the curve is evaluated.
    cap : float, default 0.999
        Quantile at which the values of a bin are capped.
    min_bin : int, default 20
        Bins with fewer points are left out (at least 4 bins must remain).

    Returns
    -------
    curve : numpy.ndarray of float (len(mu_grid),)
        The smoothed curve, floored at 0.
    bins : dict
        ``b`` (bin centers), ``m`` (capped bin means) and ``n`` (bin sizes) of the bins used.
    """
    mu = np.asarray(mu, dtype=float); val = np.asarray(val, dtype=float)
    ok = np.isfinite(mu) & np.isfinite(val); key = np.floor(mu[ok] / 0.1).astype(np.int64); v = val[ok]
    uk, code = np.unique(key, return_inverse=True)
    order = np.argsort(code, kind="stable"); vs = v[order]; cnt = np.bincount(code, minlength=len(uk)); ends = np.cumsum(cnt); starts = ends - cnt
    m = np.array([np.mean(np.minimum(vs[s:e], np.quantile(vs[s:e], cap))) for s, e in zip(starts, ends)])
    b = np.array([float(f"{k * 0.1 + 0.05:.15g}") for k in uk])   # R: the bin centers through as.character() (15 significant digits)
    keep = cnt >= min_bin
    b, m, n = b[keep], m[keep], cnt[keep]
    if len(b) < 4:
        raise ValueError("too few expressed genes to fit the noise curves")
    at = np.minimum(np.maximum(np.asarray(mu_grid, dtype=float), b.min()), b.max())
    curve = np.maximum(local_quadratic_fit(b, m, np.sqrt(n), at), 0)
    return curve, dict(b=b, m=m, n=n)


@dataclass
class NoiseCurves:
    """The sampling-noise model of the normalized neighborhood profiles (the output of `fit_noise_curves()`).

    Attributes
    ----------
    mu_grid : numpy.ndarray of float
        Grid of mu = log10 of the mean expression share.
    phi : numpy.ndarray of float (len(mu_grid),)
        Within-unit heterogeneity (squared CV of the per-cell rates) on the grid.
    tau2 : numpy.ndarray of float (len(mu_grid),)
        Between-sample variance floor on the grid.
    scale : float
        Transform scale of the profiles (x = log10(scale p + 1)).
    n_units : int
        Units used for the fit.
    bins : dict, default {}
        The binned values behind each curve (``phi``, ``tau2``; see `binned_noise_curve()`).
    smoother : str, default "core"
        Smoother of the curves.
    """
    mu_grid: np.ndarray
    phi: np.ndarray
    tau2: np.ndarray
    scale: float
    n_units: int
    bins: dict = field(default_factory=dict)
    smoother: str = "core"

    def profile_options(self, dist: int = 2, tau: bool = True, unit_detection: float = 0.0, correct: bool = False) -> dict:
        """The profile options of the kernels with this noise model (R: prof.opts).

        Parameters
        ----------
        dist : {1, 2}, default 2
            Profile distance of the kernel: 1 correlation (gene-centered), 2 Euclidean.
        tau : bool, default True
            Include the between-sample floor tau2(mu) in the gene weights.
        unit_detection : float, default 0.0
            In each unit use the genes detected in at least this share of its cells, in [0, 1); 0 uses every gene.
        correct : bool, default False
            Subtract the predicted noise (known-noise correction).

        Returns
        -------
        dict
            The options passed to the core's shift kernels: the scale, the flags, the noise curves and the Poisson table.
        """
        t = poisson_table()
        return dict(scale=float(self.scale), dist=int(dist), noise=True, tau=bool(tau), correct=bool(correct), unit_detection=float(unit_detection),
                    mu_grid=np.ascontiguousarray(self.mu_grid, dtype=float), phi=np.ascontiguousarray(self.phi, dtype=float), tau2=np.ascontiguousarray(self.tau2, dtype=float),
                    lam_grid=np.ascontiguousarray(t["lam_grid"]), s_grid=np.ascontiguousarray(t["s_grid"]), V1=np.asfortranarray(t["V1"]))


def _csc_parts(counts: sp.spmatrix):
    cm = sp.csc_matrix(counts)
    return (np.ascontiguousarray(cm.data, dtype=np.float64), np.ascontiguousarray(cm.indices, dtype=np.int32), np.ascontiguousarray(cm.indptr, dtype=np.int32), cm.shape[0], cm.shape[1])


def fit_noise_curves(counts: sp.spmatrix, lib, sample_codes, units: list, scale: float, n_units: int = 200, min_n_obs_per_samp: int = 3, seed: int = 1,
                     mu_grid=MU_GRID) -> NoiseCurves:
    """phi(mu) and tau2(mu) on a random subset of the units (R: fitShiftNoiseCurves(smoother = "core")). Label-free: the counts,
    library sizes and samples of the cells, never the sample groups. The unit draw and its order come from the core's generator,
    as in R.

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts of the genes of the shift profiles.
    lib : numpy.ndarray of float (n_cells,)
        Library size per cell over all genes.
    sample_codes : numpy.ndarray of int (n_cells,)
        0-based sample per cell; -1: none.
    units : list of array-like of int
        Neighborhood units: 0-based cell indices per unit.
    scale : float
        Transform scale of the profiles (x = log10(scale p + 1); the shift map uses the median library size).
    n_units : int, default 200
        Units used for the fit (drawn among those with at least ``3 * min_n_obs_per_samp`` cells).
    min_n_obs_per_samp : int, default 3
        Minimum cells of a sample in a unit for the sample to count.
    seed : int, default 1
        Seed of the unit draw.
    mu_grid : array-like of float, default -7 to -1 in steps of 0.05
        Grid of mu = log10 mean expression share on which the curves are evaluated.

    Returns
    -------
    NoiseCurves
        ``phi`` and ``tau2`` on ``mu_grid``, with ``scale``, ``n_units`` and the ``bins``.
    """
    sizes = np.array([len(u) for u in units]); cand = np.flatnonzero(sizes >= 3 * min_n_obs_per_samp)
    if len(cand) == 0:
        raise ValueError("no neighborhood unit is large enough to fit the noise curves")
    order = np.asarray(_core.random_order(int(len(cand)), int(seed)), dtype=int)   # R: cand[randomOrder(...)][1:n.units], the core's generator
    cand = cand[order[:min(n_units, len(cand))]]
    use = [np.ascontiguousarray(np.asarray(units[i], dtype=np.int32)) for i in cand]
    data, indices, indptr, n_genes, n_cells = _csc_parts(counts)
    soc = np.ascontiguousarray(np.asarray(sample_codes, dtype=np.int32)); lb = np.ascontiguousarray(np.asarray(lib, dtype=np.float64))
    n_s = int(soc.max()) + 1
    ph = _core.cf_phi_moments(data, indices, indptr, n_genes, n_cells, soc, use, lb, n_s, int(min_n_obs_per_samp))
    if ph["n_units"] == 0:
        raise ValueError("no unit has 3 samples with enough cells to fit the noise curves")
    phi, phi_bins = binned_noise_curve(ph["mu"], ph["v"], mu_grid)
    t = poisson_table()
    opts = dict(scale=float(scale), dist=2, noise=True, tau=False, correct=False, mu_grid=np.ascontiguousarray(mu_grid, dtype=float), phi=np.ascontiguousarray(phi), tau2=np.zeros(len(mu_grid)),
                lam_grid=np.ascontiguousarray(t["lam_grid"]), s_grid=np.ascontiguousarray(t["s_grid"]), V1=np.asfortranarray(t["V1"]))
    pairs = np.zeros((0, 2), dtype=np.int32, order="F")
    td = []
    for start in range(0, len(use), 16):
        for r in _core.cf_unit_profiles(data, indices, indptr, n_genes, n_cells, soc, use[start:start + 16], lb, n_s, int(min_n_obs_per_samp), pairs, opts):
            pres = np.asarray(r["present"]);
            if len(pres) < 3:
                continue
            x = np.asarray(r["x"])[:, pres]; v = np.asarray(r["v"])[:, pres]
            td.append(np.column_stack([np.asarray(r["mu"]), x.var(axis=1, ddof=1) - v.mean(axis=1)]))
    td = np.vstack(td)
    tau2, tau_bins = binned_noise_curve(td[:, 0], td[:, 1], mu_grid)
    return NoiseCurves(mu_grid=np.asarray(mu_grid, dtype=float), phi=phi, tau2=tau2, scale=float(scale), n_units=len(use), bins=dict(phi=phi_bins, tau2=tau_bins))
