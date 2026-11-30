"""Cell-type expression shifts: the distance model (R: pairwise_effects.R, pairwise_inference.R, expression_shifts_api.R).

Per cell type the sample x sample distances of the pseudobulk profiles are Gower-centered (G = -1/2 J D^2 J) and the
individual-level model y_i = B' x_i + e_i, E||e_i||^2 = z_i' gamma is fitted through G: the shift is the bias-corrected squared
distance between the contrast's endpoints, var the change of the arm dispersions, total = shift + var / 2. The shift is tested by
its pivotal F under the relabelings of the model's plan (block exchange of the design rows, or the exchange of residuals of the
reduced design: Freedman-Lane), the dispersion change by its studentized value, two-sided. One set of relabelings is drawn for the
whole sample set and induced on every cell type's samples, so the statistics are coupled across cell types and combine by their
maximum (family-wise p-values). The jackknife gives standard errors; the half of the relabelings least associated with the tested
contrast gives the noise band of the normalized effects.

Ported subset: the unweighted estimator (no robust fit, no imputation of absent samples), a contrast between two levels or the
slope of a numeric variable (no whole-factor term tests).
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from formulaic import model_matrix

from . import _core
from .model import Design, _r_name
from .plan import Plan, build_plan

EFFECTS = ("shift", "var", "total")
STAT_COLS = ("F", "shift", "var", "total", "var.t")
RCOND = math.sqrt(np.finfo(float).eps)   # MASS::ginv's tolerance


def _f(a):
    return np.asfortranarray(np.asarray(a, dtype=np.float64))


def _v(a):
    return np.ascontiguousarray(np.asarray(a, dtype=np.float64).ravel())


# ---- the estimator (R: pairwise_effects.R) --------------------------------------------------------------------------------

def as_squared_distance(D, dist: str = "cor") -> np.ndarray:
    """The matrix playing the role of D^2: "cor" and "l1" as they are, "l2" squared.

    Parameters
    ----------
    D : array-like (n_samples x n_samples)
        Sample distances.
    dist : str, default "cor"
        The distance of ``D``: ``"cor"``, ``"l2"`` or ``"l1"``.

    Returns
    -------
    numpy.ndarray (n_samples x n_samples)
        ``D ** 2`` for ``"l2"``, else ``D``.
    """
    D = np.asarray(D, dtype=float)
    return D ** 2 if dist == "l2" else D


def gower_center(D2) -> np.ndarray:
    """The Gower-centered matrix G = -1/2 J D2 J (J the centering matrix), symmetrized.

    Parameters
    ----------
    D2 : array-like (n_samples x n_samples)
        Squared distances (``as_squared_distance()``).

    Returns
    -------
    numpy.ndarray (n_samples x n_samples)
        G.
    """
    D2 = np.asarray(D2, dtype=float)
    n = D2.shape[0]
    if n == 0:
        return D2
    rm = D2.mean(axis=1); gm = rm.mean()
    G = -0.5 * (D2 - rm[:, None] - rm[None, :] + gm)
    return (G + G.T) / 2


def uncenter_gower(G) -> np.ndarray:
    """The squared distances of a Gower matrix: g_ii + g_jj - 2 g_ij, negative values set to 0, zero diagonal.

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        A Gower-centered (or any inner-product) matrix.

    Returns
    -------
    numpy.ndarray (n_samples x n_samples)
        Squared distances.
    """
    g = np.diag(G)
    D2 = g[:, None] + g[None, :] - 2 * G
    D2[D2 < 0] = 0
    np.fill_diagonal(D2, 0)
    return D2


@dataclass
class HatInfo:
    """Hat-matrix information of a design X (n samples x q columns), from ``hat_info()``.

    Attributes
    ----------
    XtXi : numpy.ndarray (q x q)
        Generalized inverse (X'X)^+.
    A : numpy.ndarray (q x n)
        (X'X)^+ X': maps sample values to coefficients.
    H : numpy.ndarray (n x n)
        Hat matrix X (X'X)^+ X'.
    h : numpy.ndarray (n)
        Leverages, diag(H) capped at 1.
    rank : int
        Numerical rank of X.
    """
    XtXi: np.ndarray
    A: np.ndarray        # q x n: (X'X)^+ X'
    H: np.ndarray
    h: np.ndarray
    rank: int


def hat_info(X) -> HatInfo:
    """Hat-matrix information of a (possibly rank-deficient) design, from the SVD of its unit-norm columns.

    Parameters
    ----------
    X : array-like (n_samples x columns)
        The design matrix.

    Returns
    -------
    HatInfo
        (X'X)^+, (X'X)^+ X', the hat matrix, the leverages and the rank.
    """
    X = np.asarray(X, dtype=float); n, q = X.shape
    if q == 0:
        return HatInfo(np.zeros((0, 0)), np.zeros((0, n)), np.zeros((n, n)), np.zeros(n), 0)
    sc = np.sqrt((X ** 2).sum(axis=0)); sc[sc == 0] = 1
    U, d, Vt = np.linalg.svd(X / sc, full_matrices=False)
    keep = d > 1e-9 * d[0]
    U = U[:, keep]; V = Vt[keep].T; d = d[keep]
    A = (V @ (U.T / d[:, None])) / sc[:, None]
    XtXi = (V @ (V.T / d[:, None] ** 2)) / sc[:, None] / sc[None, :]
    H = U @ U.T
    return HatInfo(XtXi, A, H, np.minimum(np.diag(H), 1.0), int(keep.sum()))


def contrast_null_basis(cvec) -> np.ndarray:
    """Orthonormal basis of {b : c'b = 0}; X @ basis is the reduced design with c'beta = 0 imposed.

    Parameters
    ----------
    cvec : array-like, one weight per design column
        The contrast.

    Returns
    -------
    numpy.ndarray (columns x columns - 1)
        The basis vectors as columns.
    """
    Q = np.linalg.qr(np.asarray(cvec, dtype=float)[:, None], mode="complete")[0]
    return Q[:, 1:]


def is_estimable(X, cvec, tol: float = 1e-8) -> bool:
    """Whether the contrast c'beta is estimable on the design X (c lies in the row space of X).

    Parameters
    ----------
    X : array-like (n_samples x columns)
        The design matrix.
    cvec : array-like, one weight per column of ``X``
        The contrast; an empty or all-zero contrast is not estimable.
    tol : float, default 1e-8
        Relative tolerance of the distance of c from the row space (and of the zero test of c).

    Returns
    -------
    bool
    """
    cvec = np.asarray(cvec, dtype=float)
    if cvec.size == 0 or np.all(np.abs(cvec) < tol):
        return False
    X = np.asarray(X, dtype=float)
    sc = np.sqrt((X ** 2).sum(axis=0)); sc[sc == 0] = 1
    cs = cvec / sc
    _, d, Vt = np.linalg.svd(X / sc, full_matrices=False)
    r = int((d > 1e-9 * d[0]).sum()); V = Vt[:r].T
    proj = V @ (V.T @ cs)
    return float(np.sqrt(((proj - cs) ** 2).sum())) <= tol * max(1.0, float(np.sqrt((cs ** 2).sum())))


def fit_dispersion(R, Z, r):
    """Least squares of the squared residual norms r on (R o R) Z (E[r] = (R o R) Z gamma); the pooled solution when the columns
    cannot be told apart (a paired location model makes the arms' columns coincide).

    Parameters
    ----------
    R : numpy.ndarray (n_samples x n_samples)
        Residual projection I - H of the location design.
    Z : numpy.ndarray (n_samples x k)
        The dispersion design.
    r : numpy.ndarray, one value per sample
        Squared residual norms, diag(R G R).

    Returns
    -------
    tuple (numpy.ndarray, bool)
        gamma (k dispersion coefficients) and whether the columns were identifiable (False: the pooled value in every entry).
    """
    W = (R * R) @ Z
    sc = np.sqrt((W ** 2).sum(axis=0)); sc[sc == 0] = 1
    sv = np.linalg.svd(W / sc, compute_uv=False)
    k = W.shape[1]
    identifiable = k == 1 or (len(sv) == k and sv[-1] > 1e-6 * sv[0])
    if identifiable:
        try:
            g = np.linalg.pinv(W.T @ W, rcond=RCOND) @ (W.T @ r)
        except np.linalg.LinAlgError:
            g = np.full(k, np.nan)
    else:
        w1 = W.sum(axis=1)
        g = np.full(k, (w1 * r).sum() / (w1 ** 2).sum())
    return g, bool(identifiable)


def log_ratio2(a, b) -> float:
    """log2(a / b), or NaN unless both are finite and positive.

    Parameters
    ----------
    a, b : float
        The numerator and the denominator.

    Returns
    -------
    float
    """
    return math.log2(a / b) if np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 else np.nan


def estimate_pairwise_effects(G, X, cvec, Z=None, z_end=None, bias_correct: bool = True) -> dict:
    """Shift / var / total of a contrast from the Gower matrix G, the location design X and the dispersion design Z, with
    `z_end = (num, den)` the rows of Z at the contrast's endpoints (R: estimatePairwiseEffects()).

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    X : array-like (n_samples x columns)
        The location design.
    cvec : array-like, one weight per column of ``X``
        The contrast.
    Z : array-like (n_samples x k), optional
        The dispersion design; None uses one intercept column (a common dispersion).
    z_end : tuple of two array-likes of length k, optional
        The rows of ``Z`` at the target (num) and reference (den) endpoints; None uses rows of ones.
    bias_correct : bool, default True
        Subtract the expected contribution of the residual dispersion from the shift.

    Returns
    -------
    dict
        ``shift``, ``var``, ``total``, ``ratio``, their normalized forms (``shift_norm``, ``var_norm``, ``total_norm``), the
        endpoint dispersions ``s_alt`` and ``s_ref``, ``shift_raw``, and the fit's parts (``M``, ``gamma``, ``s``, ``v``, ``h``,
        ``n``, ``rank``, ``disp_identifiable``).
    """
    X = np.asarray(X, dtype=float); n = X.shape[0]; G = np.asarray(G, dtype=float)
    if Z is None:
        Z = np.ones((n, 1))
    Z = np.asarray(Z, dtype=float)
    if z_end is None:
        z_end = (np.ones(Z.shape[1]), np.ones(Z.shape[1]))
    cvec = np.asarray(cvec, dtype=float)
    if G.shape[0] != n:
        raise ValueError("G and X must have the same number of rows")
    if cvec.size != X.shape[1]:
        raise ValueError("the contrast must have one weight per column of X")
    hi = hat_info(X); h = hi.h
    R = np.eye(n) - hi.H; RG = R @ G
    r = (RG * R).sum(axis=1)                       # diag(R G R)
    ok = h < 1 - 1e-8
    v = np.full(n, np.nan); v[ok] = r[ok] / (1 - h[ok])
    M = hi.A @ G @ hi.A.T
    shift_raw = float(cvec @ M @ cvec)
    gamma, identifiable = fit_dispersion(R, Z, r)
    s = Z @ gamma
    if bias_correct:
        M = M - hi.A @ (s[:, None] * hi.A.T)
    znum = np.asarray(z_end[0], dtype=float); zden = np.asarray(z_end[1], dtype=float)
    s_alt = float(np.sum(znum * gamma)); s_ref = float(np.sum(zden * gamma))
    shift = float(cvec @ M @ cvec); var = 2 * (s_alt - s_ref); total = shift + 0.5 * var
    return dict(shift=shift, var=var, total=total, ratio=1 + shift / (s_alt + s_ref), s_alt=s_alt, s_ref=s_ref, shift_raw=shift_raw,
                shift_norm=shift / (s_alt + s_ref), var_norm=log_ratio2(s_alt, s_ref), total_norm=total / (2 * s_ref),
                M=M, gamma=gamma, s=s, v=v, h=h, n=n, rank=hi.rank, disp_identifiable=identifiable)


def contrast_F(G, hi: HatInfo, cvec) -> float:
    """The pivotal F of the contrast: [a' G a / c'(X'X)^- c] / [tr(R G) / (n - q)], a = X (X'X)^- c.

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    hi : HatInfo
        ``hat_info()`` of the location design.
    cvec : numpy.ndarray, one weight per design column
        The contrast.

    Returns
    -------
    float
    """
    n = G.shape[0]; a = hi.A.T @ cvec
    ss = (a @ G @ a) / (cvec @ hi.XtXi @ cvec)
    rss = np.trace(G) - (hi.H * G).sum()
    return float(ss / (rss / (n - hi.rank)))


def dispersion_t(W, r, gamma, d) -> float:
    """Studentized dispersion change d' gamma / se, from the residual variance of the fit of r on W = (R o R) Z.

    Parameters
    ----------
    W : numpy.ndarray (n_samples x k)
        (R o R) Z: the regressors of the dispersion fit.
    r : numpy.ndarray, one value per sample
        Squared residual norms, diag(R G R).
    gamma : numpy.ndarray (k)
        The fitted dispersion coefficients (``fit_dispersion()``).
    d : numpy.ndarray (k)
        The difference of the dispersion design's endpoint rows (num - den).

    Returns
    -------
    float
        NaN without residual degrees of freedom or with a non-positive variance.
    """
    dfw = W.shape[0] - W.shape[1]
    if dfw <= 0.5 or not np.all(np.isfinite(gamma)):
        return np.nan
    res = r - W @ gamma; s2 = (res ** 2).sum() / dfw
    v = float(d @ np.linalg.pinv(W.T @ W, rcond=RCOND) @ d) * s2
    if not np.isfinite(v) or v <= 0:
        return np.nan
    return float(np.sum(d * gamma) / math.sqrt(v))


def observed_stats(G, X, Z, cvec, z_end, bias_correct: bool = True) -> np.ndarray:
    """(F, shift, var, total, var.t) of the observed arrangement (R: permutedStats(p = NULL)).

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    X : numpy.ndarray (n_samples x columns)
        The location design.
    Z : numpy.ndarray (n_samples x k)
        The dispersion design.
    cvec : numpy.ndarray, one weight per column of ``X``
        The contrast.
    z_end : tuple of two numpy.ndarray of length k
        The rows of ``Z`` at the target and reference endpoints; non-finite values leave the dispersion statistics NaN.
    bias_correct : bool, default True
        Bias-correct the shift (see ``estimate_pairwise_effects()``).

    Returns
    -------
    numpy.ndarray (5)
        F, shift, var, total and the studentized dispersion change var.t.
    """
    e = estimate_pairwise_effects(G, X, cvec, Z, z_end, bias_correct)
    hi = hat_info(X); n = X.shape[0]
    F = contrast_F(G, hi, cvec)
    need_var = bool(np.all(np.isfinite(z_end[0])) and np.all(np.isfinite(z_end[1])))
    if not need_var:
        return np.array([F, np.nan, np.nan, np.nan, np.nan])
    R = np.eye(n) - hi.H; r = ((R @ G) * R).sum(axis=1)
    vt = dispersion_t((R * R) @ Z, r, e["gamma"], np.asarray(z_end[0], dtype=float) - np.asarray(z_end[1], dtype=float))
    return np.array([F, e["shift"], e["var"], e["total"], vt])


def squared_distance_linear_var(K, Ka, a, h, nu) -> float:
    """First-order sampling variance of a bias-corrected squared distance between fitted positions
    (see correctedJackknifeSE() in R).

    Parameters
    ----------
    K : numpy.ndarray (n_samples x n_samples)
        Inner products of the residuals (R G R for distances; E'E for gene values).
    Ka : numpy.ndarray, one value per sample
        Inner products of each sample's residual with the contrast estimate (R G a; E' beta).
    a : numpy.ndarray, one value per sample
        The contrast's weights over the samples, X (X'X)^- c.
    h : numpy.ndarray, one value per sample
        Leverages.
    nu : float
        Residual degrees of freedom; NaN is returned below 3.

    Returns
    -------
    float
    """
    if not np.isfinite(nu) or nu < 3:
        return np.nan
    cc = (a ** 2).sum(); trS = cc * np.trace(K) / nu; trS2 = cc ** 2 * (K ** 2).sum() / nu ** 2
    trS2u = max(nu ** 2 / ((nu - 1) * (nu + 2)) * (trS2 - trS ** 2 / nu), 0)
    ok = h < 1 - 1e-8
    return float(4 * ((a[ok] ** 2 * Ka[ok] ** 2 / (1 - h[ok])).sum() - trS2u))


def corrected_jackknife_se(se_jk, v1) -> float:
    """The jackknife error of the shift with its second-order part counted once: sqrt((se_jk^2 + v1) / 2), v1 clipped to
    [0, se_jk^2].

    Parameters
    ----------
    se_jk : float
        The plain jackknife standard error.
    v1 : float
        The first-order variance (``squared_distance_linear_var()``); when either is not finite ``se_jk`` is returned.

    Returns
    -------
    float
    """
    if not np.isfinite(se_jk) or not np.isfinite(v1):
        return se_jk
    return math.sqrt((se_jk ** 2 + min(max(v1, 0), se_jk ** 2)) / 2)


def loo_pairwise_effects(G, X, cvec, Z, z_end, bias_correct: bool = True, min_n: int = 4):
    """Refit without each sample: n x 3 effects and their jackknife standard errors.

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    X : numpy.ndarray (n_samples x columns)
        The location design.
    cvec : numpy.ndarray, one weight per column of ``X``
        The contrast.
    Z : numpy.ndarray (n_samples x k)
        The dispersion design.
    z_end : tuple of two numpy.ndarray of length k
        The rows of ``Z`` at the target and reference endpoints.
    bias_correct : bool, default True
        Bias-correct the shift.
    min_n : int, default 4
        With at most this many samples nothing is refitted (all NaN).

    Returns
    -------
    tuple (numpy.ndarray (n_samples x 3), numpy.ndarray (3))
        Shift, var and total refitted without each sample (NaN where the contrast is not estimable), and their jackknife
        standard errors.
    """
    n = X.shape[0]; eff = np.full((n, 3), np.nan)
    if n <= min_n:
        return eff, np.full(3, np.nan)
    D2 = uncenter_gower(G)
    for i in range(n):
        rows = np.arange(n) != i
        Xi = X[rows]; keep = np.abs(Xi).sum(axis=0) > 0
        if not is_estimable(Xi[:, keep], cvec[keep]) or np.any(np.abs(cvec[~keep]) > 1e-12):
            continue
        try:
            e = estimate_pairwise_effects(gower_center(D2[np.ix_(rows, rows)]), Xi[:, keep], cvec[keep], Z[rows], z_end, bias_correct)
        except Exception:
            continue
        eff[i] = [e["shift"], e["var"], e["total"]]
    m = (~np.isnan(eff)).sum(axis=0)
    with np.errstate(all="ignore"):
        se = np.sqrt((m - 1) / m * np.nansum((eff - np.nanmean(eff, axis=0)) ** 2, axis=0))
    se[m < 2] = np.nan
    return eff, se


# ---- the dispersion design ----------------------------------------------------------------------------------------------

def _design_data(meta: pd.DataFrame, design: Design) -> pd.DataFrame:
    """The sample table with the factors coded as in build_design(): the tested factor with its reference first, the others alphabetical."""
    data = meta.copy()
    for col in data.columns:
        x = data[col]
        if col == design.tested and design.target is not None:
            levels = sorted(x.dropna().astype(str).unique())
            data[col] = pd.Categorical(x.astype(str), categories=[design.reference] + [l for l in levels if l != design.reference])
        elif x.dtype == bool or x.dtype == object or pd.api.types.is_string_dtype(x) or isinstance(x.dtype, pd.CategoricalDtype):
            cats = list(x.cat.categories) if isinstance(x.dtype, pd.CategoricalDtype) else sorted(x.dropna().astype(str).unique())
            data[col] = pd.Categorical(x.astype(str), categories=[str(c) for c in cats])
    return data


def _formula_vars(rhs: str) -> list:
    return list(dict.fromkeys(t for t in re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", rhs) if t not in ("1", "0")))


def dispersion_design(design: Design, meta_sub: pd.DataFrame, formula: str | None = None):
    """The dispersion design of `formula` (default `~ tested`) on the cell type's samples, its rows at the contrast's endpoints
    (num = target, den = reference; a numeric test: mean + 1 vs mean) and the columns that belong to the samples rather than to the
    tested variable (0-based, into the kept columns). Factors not in the endpoint setting sit at their first level, numeric
    covariates at their anchor (the design's, else their mean over the samples), as R's .oneRowFromFormula() does.

    Parameters
    ----------
    design : Design
        From ``build_design()``: the tested variable, its levels or numeric endpoints, and the numeric anchors.
    meta_sub : pandas.DataFrame (rows = samples)
        The sample table restricted to the cell type's samples; no missing values in the formula's variables.
    formula : str, optional
        The dispersion formula (e.g. ``"~ condition"``); None uses ``"~ <tested>"``.

    Returns
    -------
    tuple (pandas.DataFrame, numpy.ndarray, numpy.ndarray, list of int)
        Z (samples x kept columns; all-zero columns dropped), its target (num) and reference (den) endpoint rows, and the
        0-based positions of the columns that stay with the samples under relabeling.
    """
    tested = design.tested
    rhs = (formula or f"~ {tested}").split("~", 1)[1].strip()
    data = _design_data(meta_sub, design)
    vars_in = [v for v in _formula_vars(rhs) if v in data.columns]
    mm = model_matrix(rhs, data[vars_in] if vars_in else data.iloc[:, :0].assign(_one=1.0))
    if len(mm) != len(data):
        raise ValueError("missing values in the variables of the dispersion formula")
    ms = mm.model_spec; cols = list(mm.columns); Zf = np.asarray(mm, dtype=float)
    zkeep = np.abs(Zf).sum(axis=0) > 1e-12

    def row(at: dict) -> np.ndarray:
        nd = {}
        for v in vars_in:
            x = data[v]
            if isinstance(x.dtype, pd.CategoricalDtype):
                nd[v] = pd.Categorical([str(at.get(v, x.cat.categories[0]))], categories=x.cat.categories)
            else:
                nd[v] = [float(at.get(v, design.numeric_ref.get(v, float(x.mean()))))]
        if not nd:
            return np.asarray(mm, dtype=float)[0]
        return np.asarray(ms.get_model_matrix(pd.DataFrame(nd)), dtype=float)[0]

    if design.target is not None:
        at_num = {tested: design.target}; at_den = {tested: design.reference}
    else:
        m0, m1 = design.numeric_endpoints; at_num = {tested: m1}; at_den = {tested: m0}
    znum = row(at_num)[zkeep]; zden = row(at_den)[zkeep]
    fixed = []
    for t in ms.structure:
        term = str(t.term)
        if term in ("1", "Intercept") or tested in re.split(r"[:*]", term):
            continue
        fixed += [cols.index(c) for c in t.columns]
    kept = np.flatnonzero(zkeep).tolist()
    z_fixed = [kept.index(j) for j in fixed if j in kept]
    Z = pd.DataFrame(Zf[:, zkeep], index=meta_sub.index, columns=[_r_name(c) for c, k in zip(cols, zkeep) if k])
    return Z, znum, zden, z_fixed


# ---- one cell type from the design (R: pairwiseEffectsFromDesign) ---------------------------------------------------------

def pairwise_effects_from_design(D: pd.DataFrame, design: Design, meta: pd.DataFrame, dispersion_formula: str | None = None, dist: str = "cor",
                                 bias_correct: bool = True, influence: bool = False, min_samp_per_level: int = 3, cell_number_adjust: bool = True,
                                 n_cells: pd.Series | None = None) -> dict:
    """The effects of one cell type: the design restricted to the samples of `D`, the contrast checked for estimability, the
    dispersion design with its endpoint rows and, with `n_cells` (cells per sample of this type), the per-sample 1 / n.cells term.

    Parameters
    ----------
    D : pandas.DataFrame (n_samples x n_samples)
        Distances between the cell type's samples (``cacoa.pseudobulk.sample_distances()``); the design's samples in it are used.
    design : Design
        From ``build_design()``.
    meta : pandas.DataFrame (rows = samples)
        The sample table.
    dispersion_formula : str, optional
        Formula of the dispersion design; None uses ``"~ <tested>"`` (a dispersion per level, or a slope).
    dist : str, default "cor"
        The distance of ``D`` (``"cor"``, ``"l2"``, ``"l1"``); ``"l2"`` is squared before centering.
    bias_correct : bool, default True
        Subtract the expected contribution of the residual dispersion from the shift.
    influence : bool, default False
        Also refit without each sample (jackknife errors and leave-one-out effects, in ``"influence"``).
    min_samp_per_level : int, default 3
        Two-level contrasts: skip the cell type with fewer samples than this at either compared level.
    cell_number_adjust : bool, default True
        Add the per-sample 1 / n.cells term to the dispersion design (needs ``n_cells``), so ``var`` is at equal cell numbers.
    n_cells : pandas.Series indexed by sample, optional
        Cells of this type per sample; None: no 1 / n.cells term and no ``cell_assoc``.

    Returns
    -------
    dict
        ``ok=False`` and a ``reason`` when the cell type cannot be tested; else the effects of ``estimate_pairwise_effects()``
        with the fit's inputs (``G``, ``X``, ``Z``, ``contrast``, ``z_end``, ``z_fixed``, ``samples``), ``n_ref``, ``n_alt``,
        ``F_shift``, ``cell_assoc`` and, with ``influence``, ``influence``.
    """
    def skip(reason):
        return dict(ok=False, reason=reason)
    samples = [s for s in design.F.index if s in D.index]
    if len(samples) < 3:
        return skip("fewer than 3 samples with this cell type")
    D2 = as_squared_distance(D.loc[samples, samples].to_numpy(dtype=float), dist); G = gower_center(D2)
    F = design.F.loc[samples]; cF = design.contrast.reindex(F.columns).fillna(0.0).to_numpy(dtype=float)
    keep = np.abs(F.to_numpy(dtype=float)).sum(axis=0) > 1e-12
    if np.any(np.abs(cF[~keep]) > 1e-12):
        return skip("contrast involves a level absent in this cell type")
    X = F.loc[:, keep]; Xm = X.to_numpy(dtype=float); cvec = cF[keep]
    if not is_estimable(Xm, cvec):
        return skip("contrast not estimable for this cell type's design")
    if Xm.shape[1] >= Xm.shape[0]:
        return skip("no residual degrees of freedom")
    meta_sub = meta.loc[samples]
    n_ref = n_alt = np.nan
    factor_contrast = design.target is not None
    if factor_contrast:
        g = meta_sub[design.tested].astype(str).to_numpy()
        n_ref = int((g == design.reference).sum()); n_alt = int((g == design.target).sum())
        if min(n_ref, n_alt) < min_samp_per_level:
            return skip(f"fewer than {min_samp_per_level} samples in a contrasted level ({design.reference}: {n_ref}, {design.target}: {n_alt})")
    Z, znum, zden, z_fixed = dispersion_design(design, meta_sub, dispersion_formula)
    d = znum - zden
    if np.any(np.abs(d) > 1e-12) and not is_estimable(Z.to_numpy(dtype=float), d):
        return skip("dispersion endpoint difference not estimable")
    z_end = (znum, zden)
    # sampling noise of the profiles: a per-sample 1 / n.cells term, the dispersion change taken at equal cell numbers
    inv_n = None; nc = None
    if n_cells is not None and all(s in n_cells.index for s in samples):
        nc = n_cells.loc[samples].to_numpy(dtype=float)
        if not np.all(np.isfinite(nc) & (nc > 0)):
            nc = None
    if cell_number_adjust and nc is not None:
        v = 1 / nc
        if np.std(v, ddof=1) > 1e-12 * v.mean() and Z.shape[0] - Z.shape[1] - 1 >= 2:
            inv_n = v
    Zm = Z.to_numpy(dtype=float); eff = None
    if inv_n is not None:
        Za = np.column_stack([Zm, inv_n]); m = float(inv_n.mean()); za = (np.append(znum, m), np.append(zden, m))
        try:
            e1 = estimate_pairwise_effects(G, Xm, cvec, Za, za, bias_correct)
        except Exception:
            e1 = None
        if e1 is not None and e1["disp_identifiable"]:
            eff = e1; Zm = Za; z_end = za; z_fixed = list(z_fixed) + [Za.shape[1] - 1]; Z = Z.assign(**{".inv.n.cells": inv_n})
    if eff is None:
        eff = estimate_pairwise_effects(G, Xm, cvec, Zm, z_end, bias_correct); inv_n = None
    cell_assoc = np.nan
    if nc is not None:
        hi = hat_info(Xm); a = hi.A.T @ cvec; ln = np.log(nc)
        if np.std(a, ddof=1) > 0 and np.std(ln, ddof=1) > 0:
            cell_assoc = float(abs(np.corrcoef(a, ln)[0, 1]))
    eff.update(ok=True, reason=None, G=G, X=Xm, X_columns=list(X.columns), Z=Zm, Z_columns=list(Z.columns), contrast=cvec, z_end=z_end,
               z_fixed=list(z_fixed), samples=samples, n_ref=n_ref, n_alt=n_alt, cell_number_adjust=inv_n is not None, cell_assoc=cell_assoc,
               F_shift=contrast_F(G, hat_info(Xm), cvec), dispersion_formula=dispersion_formula or f"~ {design.tested}")
    if influence:
        effects, se = loo_pairwise_effects(G, Xm, cvec, Zm, z_end, bias_correct)
        hi = hat_info(Xm); a = hi.A.T @ cvec; R = np.eye(Xm.shape[0]) - hi.H; RG = R @ G
        v1 = squared_distance_linear_var(RG @ R, RG @ a, a, hi.h, Xm.shape[0] - hi.rank)
        se_jk = se.copy(); se = se.copy(); se[0] = corrected_jackknife_se(se[0], v1)
        eff["influence"] = dict(effects=pd.DataFrame(effects, index=samples, columns=list(EFFECTS)), se=dict(zip(EFFECTS, se)),
                                se_jackknife=dict(zip(EFFECTS, se_jk)))
    return eff


# ---- relabelings (R: pairwise_inference.R) --------------------------------------------------------------------------------

def _rank_first(x) -> np.ndarray:
    """0-based ranks, ties by position (R: rank(ties.method = "first"))."""
    x = np.asarray(x)
    r = np.empty(len(x), dtype=int); r[np.argsort(x, kind="stable")] = np.arange(len(x))
    return r


def induce_permutation(p: np.ndarray, sub: np.ndarray, plan: Plan) -> np.ndarray:
    """The relabeling `p` of the full sample set induced on the subset `sub` (positions in the full set) under the full plan:
    within each exchange cell of the subset the members are reassigned by the rank of their images; levels exchanged as wholes are
    reassigned by the rank of the levels they map to, among the levels with the same make-up of present samples.

    Parameters
    ----------
    p : numpy.ndarray, one entry per sample of the full plan
        One relabeling of the full set (a column of ``plan.draw()``), 0-based.
    sub : numpy.ndarray of int
        0-based positions of the subset's samples in the full set.
    plan : Plan
        The plan of the full sample set.

    Returns
    -------
    numpy.ndarray, one entry per element of ``sub``
        The induced relabeling, as 0-based positions into ``sub``.
    """
    m = len(sub); q = np.arange(m)
    ins = plan.in_set[sub].astype(bool); strata = plan.stratum[sub]
    for s in np.unique(strata[ins]):
        idx = np.flatnonzero(ins & (strata == s))
        if len(idx) < 2:
            continue
        if plan.unit[sub[idx[0]]] == 0:
            q[idx] = idx[_rank_first(p[sub[idx]])]
            continue
        units = plan.unit[sub[idx]]
        mem = {u: idx[units == u] for u in sorted(set(units.tolist()))}
        mem = {u: ix[np.lexsort((sub[ix], plan.slot[sub[ix]]))] for u, ix in mem.items()}
        sig = {u: ",".join(str(plan.slot[sub[i]]) for i in ix) for u, ix in mem.items()}
        for sg in dict.fromkeys(sig.values()):
            k = [u for u in mem if sig[u] == sg]
            if len(k) < 2:
                continue
            img = np.array([plan.unit[p[sub[mem[u][0]]]] for u in k])
            src = np.concatenate([mem[u] for u in k]); rk = _rank_first(img)
            q[src] = np.concatenate([mem[k[r]] for r in rk])
    return q


def inference_precompute(G, X, cvec) -> dict:
    """The quantities of the location fit that do not change under relabeling.

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    X : numpy.ndarray (n_samples x columns)
        The location design.
    cvec : numpy.ndarray, one weight per column of ``X``
        The contrast.

    Returns
    -------
    dict
        ``n``, ``q`` (rank), ``XtXi``, ``A``, ``H``, ``a`` (the contrast's weights over the samples), ``cXc``, ``trG`` and ``dG``
        (the diagonal of G).
    """
    hi = hat_info(X); n = X.shape[0]; a = hi.A.T @ cvec
    return dict(n=n, q=hi.rank, XtXi=hi.XtXi, A=hi.A, H=hi.H, a=a, cXc=float(cvec @ hi.XtXi @ cvec), trG=float(np.trace(G)), dG=np.diag(G))


def fl_gower_parts(G, Xr, kappa: float = 1.0):
    """Freedman-Lane parts of the reduced design: G* = K1 + K2[:, p] + K3[p, :] + K4[p, p] under the exchange of residuals.

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    Xr : numpy.ndarray (n_samples x columns)
        The reduced design (the location design with the contrast removed, ``X @ contrast_null_basis(c)``).
    kappa : float, default 1.0
        Variance factor of the exchanged residuals (``fl_kappa()``).

    Returns
    -------
    tuple of four numpy.ndarray (n_samples x n_samples)
        K1 = Hr G Hr, K2 = sqrt(kappa) Hr G Rr, K3 = sqrt(kappa) Rr G Hr, K4 = kappa Rr G Rr.
    """
    n = G.shape[0]; Hr = hat_info(Xr).H if Xr.shape[1] else np.zeros((n, n)); Rr = np.eye(n) - Hr
    sk = math.sqrt(kappa)
    return Hr @ G @ Hr, sk * (Hr @ G @ Rr), sk * (Rr @ G @ Hr), kappa * (Rr @ G @ Rr)


def fl_kappa(a, Xr, P) -> float:
    """``|a|^2`` / mean_b(``|a|^2`` - ``|Q' a_b|^2``): the variance of the observed over the mean variance of the relabeled contrast estimate.

    Parameters
    ----------
    a : numpy.ndarray, one value per sample
        The contrast's weights over the samples, X (X'X)^- c.
    Xr : numpy.ndarray (n_samples x columns)
        The reduced design.
    P : numpy.ndarray (n_samples x B), 0-based permutation indices
        The relabelings.

    Returns
    -------
    float
        1 without reduced-design columns or relabelings.
    """
    if Xr.shape[1] == 0 or P.size == 0:
        return 1.0
    H = hat_info(Xr).H
    if not np.any(np.abs(H) > 0):
        return 1.0
    aa = float((a ** 2).sum()); n = len(a); g = 0.0
    for b in range(P.shape[1]):
        ab = np.zeros(n); ab[P[:, b]] = a; g += float(ab @ H @ ab)
    g /= P.shape[1]
    return aa / (aa - g) if aa > 0 and aa - g > 1e-8 * aa else 1.0


def fl_shift_F(G, X, cvec, Xr, P, scale: str = "independent") -> np.ndarray:
    """The shift F of every relabeled data set under the exchange of residuals, on the scale of the observed F (R: flShiftF()).

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances (``gower_center()``).
    X : numpy.ndarray (n_samples x columns)
        The location design.
    cvec : numpy.ndarray, one weight per column of ``X``
        The contrast.
    Xr : numpy.ndarray (n_samples x columns)
        The reduced design.
    P : numpy.ndarray (n_samples x B), 0-based permutation indices
        The relabelings.
    scale : str, default "independent"
        ``"independent"``: the relabeled residuals made independent of the relabeled contrast estimate; any other value
        (``"relabeling"``): the residual sum of squares and degrees of freedom of each relabeled fit as they are.

    Returns
    -------
    numpy.ndarray (B)
        The relabeled F values (0 or NaN for degenerate relabelings).
    """
    n = X.shape[0]; hi = hat_info(X); H = hi.H; a = hi.A.T @ cvec; aa = float((a ** 2).sum()); cXc = float(cvec @ hi.XtXi @ cvec)
    Hr = hat_info(Xr).H if Xr.shape[1] else np.zeros((n, n)); R0 = np.eye(n) - Hr; K4 = R0 @ G @ R0; trK = np.trace(K4); tr0 = np.trace(R0)
    out = np.empty(P.shape[1])
    for b in range(P.shape[1]):
        p = P[:, b]; ab = np.zeros(n); ab[p] = a; at = R0 @ ab; att = float((at ** 2).sum())
        if not att > 1e-12 * aa:
            out[b] = 0.0; continue
        K4a = K4 @ ab; ss = float(ab @ K4a); rss = trK - (H * K4[np.ix_(p, p)]).sum(); df = tr0 - (H * R0[np.ix_(p, p)]).sum()
        if scale == "independent":
            hb = np.zeros(n); hb[p] = H @ at[p]; k = at - hb; kk = float((k ** 2).sum())
            rss = rss - 2 * float((k * K4a).sum()) / att + ss * kk / att ** 2; df = df - kk / att
        if not rss > 0 or not df > 1e-8:
            out[b] = np.nan; continue
        out[b] = (ss / cXc / (att / aa)) / (rss / df)
    return out


def residual_scale_of(crosses_levels: bool = False, residual_scale: str | None = None) -> str:
    """The scale of the relabeled shift F under the exchange of residuals (R: residualScale()).

    Parameters
    ----------
    crosses_levels : bool, default False
        Whether the residuals are exchanged across the levels of a fitted factor (``Plan.crosses_levels``).
    residual_scale : str, optional
        ``"independent"``, ``"relabeling"``, ``"observed"`` or ``"average"``; None: ``"average"`` when ``crosses_levels``,
        else ``"independent"``.

    Returns
    -------
    str
        The validated choice.
    """
    v = residual_scale or ("average" if crosses_levels else "independent")
    if v not in ("average", "relabeling", "observed", "independent"):
        raise ValueError("residual_scale must be 'independent', 'relabeling', 'observed' or 'average'")
    return v


def dispersion_randomizable(X, cvec, plan: Plan) -> bool:
    """Can the plan test a change of dispersion: an exchange cell in which the tested variable varies and whose samples' residual
    distances are not forced equal (a pair forming a level of a fitted factor has mirror-image residuals), or whole levels.

    Parameters
    ----------
    X : numpy.ndarray (n_samples x columns)
        The location design of the plan's samples.
    cvec : numpy.ndarray, one weight per column of ``X``
        The contrast.
    plan : Plan
        The plan of the same samples.

    Returns
    -------
    bool
    """
    hi = hat_info(X); n = X.shape[0]; a = hi.A.T @ cvec; R = np.eye(n) - hi.H; tol = 1e-8 * max(1.0, float(np.abs(a).max()))
    ins = plan.in_set.astype(bool)
    for s in np.unique(plan.stratum[ins]):
        idx = np.flatnonzero(ins & (plan.stratum == s))
        if len(idx) < 2:
            continue
        if np.any(plan.unit[idx] > 0):
            return True
        if a[idx].max() - a[idx].min() <= tol:
            continue
        if len(idx) >= 3 or np.abs(R[idx[0]] + R[idx[1]]).max() > 1e-8:
            return True
    return False


def permutation_stats_for_cell_type(eff: dict, plan: Plan, P: np.ndarray, bias_correct: bool = True, residual_scale: str | None = None):
    """Observed and relabeled (F, shift, var, total, var.t) of one cell type.

    Parameters
    ----------
    eff : dict
        A successful fit of ``pairwise_effects_from_design()``.
    plan : Plan
        The plan of the cell type's samples; its scheme selects block or Freedman-Lane statistics.
    P : numpy.ndarray (n_samples x B), 0-based permutation indices
        Relabelings of the cell type's samples.
    bias_correct : bool, default True
        Bias-correct the shift.
    residual_scale : str, optional
        Freedman-Lane only: scale of the relabeled F (see ``residual_scale_of()``); None picks by ``plan.crosses_levels``.

    Returns
    -------
    tuple (numpy.ndarray (5), numpy.ndarray (B x 5))
        The observed statistics and those of every relabeling.
    """
    G, X, Z, cvec, z_end = eff["G"], eff["X"], eff["Z"], eff["contrast"], eff["z_end"]
    need_var = bool(np.all(np.isfinite(z_end[0])) and np.all(np.isfinite(z_end[1])))
    pre = inference_precompute(G, X, cvec)
    obs = observed_stats(G, X, Z, cvec, z_end, bias_correct)
    B = P.shape[1] if P.ndim == 2 else 0
    perm = np.full((B, 5), np.nan)
    if B == 0:
        return obs, perm
    P1 = np.asfortranarray((P + 1).astype(np.int32))
    znum = _v(z_end[0]) if need_var else np.zeros(Z.shape[1]); zden = _v(z_end[1]) if need_var else np.zeros(Z.shape[1])
    zfix = np.ascontiguousarray(np.asarray(eff.get("z_fixed", []), dtype=np.int32))
    if plan.scheme == "block":
        r = _core.permuted_contrast_stats(_f(G), _f(X), _f(Z), _f(pre["A"]), _f(pre["H"]), _v(pre["a"]), _v(cvec), pre["cXc"], int(pre["q"]), znum, zden, P1, zfix,
                                          bool(bias_correct), need_var)
        perm[:] = np.asarray(r).reshape(B, 5)
    else:
        Xr = X @ contrast_null_basis(cvec)
        K1, K2, K3, K4 = fl_gower_parts(G, Xr, fl_kappa(pre["a"], Xr, P))
        r = _core.permuted_contrast_stats_fl(_f(K1), _f(K2), _f(K3), _f(K4), _f(X), _f(Z), _f(pre["A"]), _f(pre["H"]), _v(pre["a"]), _v(cvec), pre["cXc"], int(pre["q"]),
                                             znum, zden, P1, bool(bias_correct), need_var)
        perm[:] = np.asarray(r).reshape(B, 5)
        sc = residual_scale_of(plan.crosses_levels, residual_scale)
        if sc != "average":
            perm[:, 0] = fl_shift_F(G, X, cvec, Xr, P, "independent" if sc == "independent" else "relabeling")
    return obs, perm


def relabeling_bands(perm: np.ndarray, S: float, var_ok: bool = True, probs=(0.025, 0.975)):
    """2.5-97.5 % of the normalized shift and of log2(s_alt / s_ref) over relabelings, on the observed scale S = s_ref + s_alt.

    Parameters
    ----------
    perm : numpy.ndarray (B x 5)
        Relabeled (F, shift, var, total, var.t).
    S : float
        s_ref + s_alt of the observed fit; NaN bands when not positive.
    var_ok : bool, default True
        Compute the band of the dispersion change; False returns NaN for it.
    probs : tuple of two floats, default (0.025, 0.975)
        The quantiles.

    Returns
    -------
    tuple of two (float, float)
        The band of the normalized shift and that of log2(s_alt / s_ref).
    """
    def q(x):
        x = x[np.isfinite(x)]
        return (np.nan, np.nan) if len(x) < 2 else tuple(np.quantile(x, probs))
    if not np.isfinite(S) or S <= 0:
        return (np.nan, np.nan), (np.nan, np.nan)
    v = perm[:, 2]; ok = np.isfinite(v) & (np.abs(v) / 2 < S)
    return q(perm[:, 1] / S), (q(np.log2((S + v[ok] / 2) / (S - v[ok] / 2))) if var_ok else (np.nan, np.nan))


def permutation_p_value(obs: float, perm: np.ndarray, alternative: str = "greater", exhaustive: bool = False) -> float:
    """The relabeling p-value of an observed statistic (non-finite relabeled values ignored).

    Parameters
    ----------
    obs : float
        The observed statistic; NaN gives NaN.
    perm : numpy.ndarray (1-D)
        The relabeled statistics.
    alternative : str, default "greater"
        ``"greater"``: count relabeled values >= obs; ``"two.sided"``: compare absolute values.
    exhaustive : bool, default False
        The relabelings are enumerated and include the identity: k / B instead of the add-one (k + 1) / (B + 1).

    Returns
    -------
    float
    """
    from ._checks import check_choice
    check_choice("alternative", alternative, ("greater", "two.sided"))
    perm = perm[np.isfinite(perm)]
    if not np.isfinite(obs) or len(perm) == 0:
        return np.nan
    k = int((perm >= obs - 1e-12).sum()) if alternative == "greater" else int((np.abs(perm) >= abs(obs) - 1e-12).sum())
    return k / len(perm) if exhaustive else (k + 1) / (len(perm) + 1)


def bh_adjust(p) -> np.ndarray:
    """Benjamini-Hochberg over the finite p-values (R: p.adjust(method = "BH")).

    Parameters
    ----------
    p : array-like (1-D)
        P-values; NaN entries stay NaN and do not count.

    Returns
    -------
    numpy.ndarray
        The adjusted p-values, in the input order.
    """
    p = np.asarray(p, dtype=float); out = np.full(len(p), np.nan); ok = np.isfinite(p)
    if ok.any():
        x = p[ok]; n = len(x); o = np.argsort(-x, kind="stable"); q = np.empty(n)
        q[o] = np.minimum.accumulate(n / np.arange(n, 0, -1) * x[o]); out[ok] = np.minimum(q, 1.0)
    return out


# ---- all cell types (R: testPairwiseEffects) ------------------------------------------------------------------------------

@dataclass
class PairwiseEffects:
    """The distance-model effects of all cell types, from ``test_pairwise_effects()`` (R: testPairwiseEffects()).

    Attributes
    ----------
    results : pandas.DataFrame
        One row per tested cell type, by shift: the effects (``shift``, ``var``, ``total``, their ``.norm`` forms), ``F``,
        the p-values (``p.*``, ``padj.*``, ``p.fwer.*``), jackknife errors (``se.*``), null bands, plan details and ``flags``.
    global_p : pandas.DataFrame
        Columns ``effect`` and ``p``: the max-statistic p-value across cell types per effect.
    fits : dict of str to dict
        Cell type -> the fit of ``pairwise_effects_from_design()`` (including skipped ones, with ``ok=False``).
    skipped : pandas.DataFrame
        Columns ``celltype`` and ``reason``.
    plan : Plan
        The plan of the full sample set, from which every cell type's relabelings are induced.
    notes : list of str
        Messages of the plans.
    perm_stats : dict of str to numpy.ndarray (B x 5), optional
        Cell type -> relabeled (F, shift, var, total, var.t); None unless ``return_perm_stats``.
    call_info : dict
        The settings of the call, including the seed used.
    """
    results: pd.DataFrame         # one row per cell type (the engine's wide table)
    global_p: pd.DataFrame        # max-statistic p per effect
    fits: dict
    skipped: pd.DataFrame
    plan: Plan
    notes: list
    perm_stats: dict | None
    call_info: dict


def _corr_abs(x, y) -> float:
    with np.errstate(all="ignore"):
        r = np.corrcoef(x, y)[0, 1]
    return abs(r) if np.isfinite(r) else 1.0


def test_pairwise_effects(D_list: dict, design: Design, meta: pd.DataFrame, dispersion_formula: str | None = None, dist: str = "cor",
                          permutation: str = "auto", n_permutations: int = 999, block_vars=None, bias_correct: bool = True, influence: bool = False,
                          min_samp_per_level: int = 3, seed: int | None = None, alpha: float = 0.05, return_perm_stats: bool = False,
                          cell_number_adjust: bool = True, n_cells: pd.DataFrame | None = None, residual_scale: str | None = None) -> PairwiseEffects:
    """Shift / var / total per cell type with their relabeling p-values, standard errors and noise bands, coupled across cell
    types (family-wise p-values by the maximum statistic).

    Parameters
    ----------
    D_list : dict of str to pandas.DataFrame (n_samples x n_samples)
        Cell type -> distances between its samples (``cacoa.pseudobulk.sample_distances()``).
    design : Design
        From ``build_design()``: the design matrices, the contrast and the grouping terms.
    meta : pandas.DataFrame (rows = samples)
        The sample table; the design's samples in it are used.
    dispersion_formula : str, optional
        Formula of the dispersion design; None uses ``"~ <tested>"``.
    dist : str, default "cor"
        The distance of the matrices: ``"cor"``, ``"l2"`` or ``"l1"``.
    permutation : str, default "auto"
        Relabeling scheme: ``"auto"``, ``"block"`` or ``"freedman-lane"`` (see ``build_plan()``).
    n_permutations : int, default 999
        Number of relabelings (all of them when fewer distinct ones exist).
    block_vars : list of str, optional
        Columns of ``meta`` defining exchange cells; None uses the design's grouping terms.
    bias_correct : bool, default True
        Subtract the expected contribution of the residual dispersion from the shift.
    influence : bool, default False
        Jackknife standard errors (``se.*``) and leave-one-out effects.
    min_samp_per_level : int, default 3
        Two-level contrasts: skip a cell type with fewer samples than this at either compared level.
    seed : int, optional
        Seed of the relabelings (the core's generator); None draws one at random (recorded in ``call_info``).
    alpha : float in (0, 1), default 0.05
        Significance level of the ``flags``.
    return_perm_stats : bool, default False
        Keep the relabeled statistics per cell type (``perm_stats``).
    cell_number_adjust : bool, default True
        Add the per-sample 1 / n.cells term to the dispersion design (needs ``n_cells``).
    n_cells : pandas.DataFrame (rows = cell types, columns = samples), optional
        Cells per cell type and sample (``Pseudobulk.n_cells``); None: no 1 / n.cells term.
    residual_scale : str, optional
        Freedman-Lane only: scale of the relabeled F (see ``residual_scale_of()``).

    Returns
    -------
    PairwiseEffects
        ``results`` (one row per cell type), ``global_p``, ``fits``, ``skipped``, the global ``plan``, ``notes``,
        ``perm_stats`` and ``call_info``.
    """
    block_vars = list(design.block_vars) if block_vars is None else list(block_vars)
    all_samples = [s for s in design.F.index if s in meta.index]
    if seed is None:
        seed = int(np.random.default_rng().integers(1, 2 ** 31 - 1))
    gplan = build_plan(design, meta, scheme=permutation, block_vars=block_vars, n_permutations=n_permutations, samples=all_samples)
    P_global = gplan.draw(seed)
    fits = {}
    for ct, D in D_list.items():
        nc = n_cells.loc[ct] if n_cells is not None and ct in n_cells.index else None
        fits[ct] = pairwise_effects_from_design(D, design, meta, dispersion_formula, dist, bias_correct, influence, min_samp_per_level, cell_number_adjust, nc)
    skipped = pd.DataFrame([(ct, f["reason"]) for ct, f in fits.items() if not f["ok"]], columns=["celltype", "reason"])
    runs = {}
    for ct, eff in fits.items():
        if not eff["ok"]:
            continue
        plan = build_plan(design, meta, scheme=gplan.scheme, block_vars=block_vars, n_permutations=n_permutations, samples=eff["samples"])
        sub = np.array([all_samples.index(s) for s in eff["samples"]])
        P_ind = np.column_stack([induce_permutation(P_global[:, b], sub, gplan) for b in range(P_global.shape[1])]) if P_global.shape[1] else np.zeros((len(sub), 0), dtype=int)
        obs, perm_c = permutation_stats_for_cell_type(eff, plan, P_ind, bias_correct, residual_scale)
        if plan.exhaustive:
            Pp = plan.draw(); _, perm_p = permutation_stats_for_cell_type(eff, plan, Pp, bias_correct, residual_scale)
        else:
            Pp = P_ind; perm_p = perm_c
        a = hat_info(eff["X"]).A.T @ eff["contrast"]
        band = np.ones(Pp.shape[1], dtype=bool)
        if np.std(a, ddof=1) > 0 and Pp.shape[1] >= 20:
            assoc = np.round(np.array([_corr_abs(a[Pp[:, b]], a) for b in range(Pp.shape[1])]), 10)   # ties kept exact, as in R
            band = assoc <= np.median(assoc)
        disp_rand = dispersion_randomizable(eff["X"], eff["contrast"], plan)
        if not disp_rand:
            plan.notes.append("the change of dispersion is not tested: every exchange cell in which the tested variable varies is a pair of samples forming "
                              "a level of a fitted factor, whose residual distances are equal (fit the pairing variable as a grouping term to test it)")
        runs[ct] = dict(plan=plan, obs=obs, perm_coupled=perm_c, perm=perm_p, band=band, disp_rand=disp_rand)
    cts = list(runs)
    rows = []
    for ct in cts:
        r = runs[ct]; e = fits[ct]; ex = r["plan"].exhaustive
        di = bool(e["disp_identifiable"]) and bool(r["disp_rand"])
        nb_shift, nb_var = relabeling_bands(r["perm"][r["band"]], e["s_ref"] + e["s_alt"], di)
        infl = e.get("influence")
        rows.append(dict(celltype=ct, shift=e["shift"], var=e["var"] if di else np.nan, total=e["total"] if di else np.nan, ratio=e["ratio"],
                         **{"shift.norm": e["shift_norm"], "var.norm": e["var_norm"] if di else np.nan, "total.norm": e["total_norm"] if di else np.nan,
                            "s.ref": e["s_ref"], "s.alt": e["s_alt"], "F": r["obs"][0], "disp.identifiable": di,
                            "p.shift": permutation_p_value(r["obs"][0], r["perm"][:, 0], "greater", ex),
                            "p.var": permutation_p_value(r["obs"][4], r["perm"][:, 4], "two.sided", ex) if di else np.nan,
                            "p.total": permutation_p_value(r["obs"][3], r["perm"][:, 3], "two.sided", ex) if di else np.nan,
                            "n": e["n"], "n.ref": e["n_ref"], "n.alt": e["n_alt"],
                            "se.shift": infl["se"]["shift"] if infl else np.nan, "se.var": infl["se"]["var"] if infl else np.nan, "se.total": infl["se"]["total"] if infl else np.nan,
                            "scheme": r["plan"].scheme, "n.perm": r["perm"].shape[0], "n.perm.distinct": r["plan"].n_distinct, "exhaustive": ex,
                            "p.floor": r["plan"].p_floor, "p.floor.total": 1 / r["plan"].n_distinct if ex else r["plan"].p_floor,
                            "null.shift.lo": nb_shift[0], "null.shift.hi": nb_shift[1], "null.var.lo": nb_var[0], "null.var.hi": nb_var[1],
                            "cell.assoc": e["cell_assoc"]}))
    results = pd.DataFrame(rows)
    global_p = pd.DataFrame(dict(effect=list(EFFECTS), p=np.nan))
    if len(results):
        for eff_name in EFFECTS:
            results["padj." + eff_name] = bh_adjust(results["p." + eff_name].to_numpy())
        add1 = 0 if gplan.exhaustive else 1
        for eff_name in EFFECTS:
            col = {"shift": 0, "var": 4, "total": 3}[eff_name]
            obs = np.array([runs[ct]["obs"][col] for ct in cts]); perm = np.column_stack([runs[ct]["perm_coupled"][:, col] for ct in cts])
            with np.errstate(all="ignore"):
                mu = np.nanmean(perm, axis=0); sdv = np.nanstd(perm, axis=0, ddof=1)
            sdv[~np.isfinite(sdv) | (sdv == 0)] = np.nan
            z_obs = (obs - mu) / sdv; z_perm = (perm - mu) / sdv
            if eff_name != "shift":
                z_obs = np.abs(z_obs); z_perm = np.abs(z_perm)
            usable = np.isfinite(z_obs)
            if usable.any():
                zp = z_perm[:, usable]; allnan = np.all(~np.isfinite(zp), axis=1)
                mx = np.full(zp.shape[0], -np.inf)
                with np.errstate(all="ignore"):
                    mx[~allnan] = np.nanmax(zp[~allnan], axis=1)
                global_p.loc[global_p.effect == eff_name, "p"] = ((mx >= z_obs[usable].max() - 1e-12).sum() + add1) / (len(mx) + add1)
                results["p.fwer." + eff_name] = [((mx >= z - 1e-12).sum() + add1) / (len(mx) + add1) if np.isfinite(z) else np.nan for z in z_obs]
            else:
                results["p.fwer." + eff_name] = np.nan
        flags = []
        for _, r in results.iterrows():
            f = []
            if np.isfinite(r["p.var"]) and r["p.var"] < alpha and np.isfinite(r["n.ref"]) and np.isfinite(r["n.alt"]) and max(r["n.ref"], r["n.alt"]) > 2 * min(r["n.ref"], r["n.alt"]):
                f.append("unbalanced+dispersion")
            if r["p.floor"] > alpha / 10:
                f.append("few-permutations")
            if r["scheme"] == "freedman-lane":
                f.append("approximate-scheme")
            if not r["disp.identifiable"]:
                f.append("dispersion-not-identifiable")
            if np.isfinite(r["cell.assoc"]) and r["cell.assoc"] > 0.5:
                f.append("cells-tied-to-contrast")
            flags.append(";".join(f))
        results["flags"] = flags
        results = results.sort_values("shift", ascending=False, kind="stable").reset_index(drop=True)
    notes = list(gplan.notes)
    for ct in cts:
        for nt in runs[ct]["plan"].notes:
            if nt not in gplan.notes:
                notes.append(f"{ct}: {nt}")
    notes = list(dict.fromkeys(notes))
    return PairwiseEffects(results=results, global_p=global_p, fits=fits, skipped=skipped, plan=gplan, notes=notes,
                           perm_stats={ct: runs[ct]["perm"] for ct in cts} if return_perm_stats else None,
                           call_info=dict(dist=dist, permutation=permutation, n_permutations=n_permutations, seed=seed, dispersion_formula=dispersion_formula,
                                          block_vars=block_vars, bias_correct=bias_correct))


test_pairwise_effects.__test__ = False   # not a test for pytest


# ---- the analysis (R: expressionShiftsForModel) ---------------------------------------------------------------------------

def test_label(design: Design) -> str:
    """The label of the test in the result tables: ``"var: target vs reference"`` or ``"var: per 1 unit"``.

    Parameters
    ----------
    design : Design
        From ``build_design()``.

    Returns
    -------
    str
    """
    return f"{design.tested}: {design.target} vs {design.reference}" if design.target is not None else f"{design.tested}: per 1 unit"


def effect_rows(res: PairwiseEffects, label: str, test_id: int = 1) -> pd.DataFrame:
    """The long table: one row per cell type and effect (estimate, normalized estimate, jackknife error and interval,
    statistic, p-values).

    Parameters
    ----------
    res : PairwiseEffects
        From ``test_pairwise_effects()``.
    label : str
        The test's label (``test_label()``), in the ``test`` column.
    test_id : int, default 1
        The value of the ``test.id`` column.

    Returns
    -------
    pandas.DataFrame
        Columns ``test``, ``test.id``, ``celltype``, ``effect``, ``estimate``, ``estimate.norm``, ``se.jk``, ``ci.low``,
        ``ci.high``, ``statistic``, ``p``, ``padj``, ``p.fwer``, sample numbers, plan details and ``flags``; empty without
        results.
    """
    w = res.results
    if not len(w):
        return pd.DataFrame()
    z = 1.959963984540054
    parts = []
    for eff in EFFECTS:
        se = w["se." + eff]
        parts.append(pd.DataFrame({"test": label, "test.id": test_id, "celltype": w["celltype"], "effect": eff, "estimate": w[eff], "estimate.norm": w[eff + ".norm"],
                                   "se.jk": se, "ci.low": w[eff] - z * se, "ci.high": w[eff] + z * se, "statistic": w["F"] if eff == "shift" else w[eff],
                                   "p": w["p." + eff], "padj": w["padj." + eff], "p.fwer": w["p.fwer." + eff], "n": w["n"], "n.ref": w["n.ref"], "n.alt": w["n.alt"],
                                   "scheme": w["scheme"], "n.perm": w["n.perm"], "n.perm.distinct": w["n.perm.distinct"],
                                   "p.floor": w["p.floor.total"] if eff == "total" else w["p.floor"], "flags": w["flags"]}))
    return pd.concat(parts, ignore_index=True)


def adjusted_distance_matrix(G, Zn, dist: str) -> np.ndarray:
    """Sample distances with the nuisance part of the design removed (R_Z G R_Z), on the scale of the input distance.

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances.
    Zn : numpy.ndarray (n_samples x columns), optional
        The nuisance columns (``nuisance_columns()``); None or no columns leaves G as it is.
    dist : str
        The input distance; ``"l2"`` is returned as distances (square root), others as the squared-distance scale.

    Returns
    -------
    numpy.ndarray (n_samples x n_samples)
    """
    n = G.shape[0]
    Ga = G if Zn is None or Zn.shape[1] == 0 else (lambda R: R @ G @ R)(np.eye(n) - hat_info(Zn).H)
    D2 = uncenter_gower(Ga)
    return np.sqrt(D2) if dist == "l2" else D2


def nuisance_columns(eff: dict) -> np.ndarray | None:
    """The nuisance part of a cell type's design: X times the basis of the contrast's null space, all-zero columns dropped.

    Parameters
    ----------
    eff : dict
        A successful fit of ``pairwise_effects_from_design()`` (uses ``X`` and ``contrast``).

    Returns
    -------
    numpy.ndarray (n_samples x columns) or None
        None when the design has only the contrast's column.
    """
    N = contrast_null_basis(eff["contrast"])
    if N.shape[1] == 0:
        return None
    Zn = eff["X"] @ N
    return Zn[:, np.abs(Zn).sum(axis=0) > 1e-12]


@dataclass
class ExpressionShifts:
    """The expression-shift test of a design, from ``expression_shifts()`` (R: expressionShiftsForModel()).

    Attributes
    ----------
    results : pandas.DataFrame
        Long table, one row per cell type and effect (``shift``, ``var``, ``total``): see ``effect_rows()``.
    wide : pandas.DataFrame
        One row per cell type (``PairwiseEffects.results``).
    global_p : pandas.DataFrame
        Max-statistic p-value across cell types per effect, with ``test`` and ``test.id``.
    fits : dict of str to dict
        Cell type -> the fit of ``pairwise_effects_from_design()``.
    skipped : pandas.DataFrame
        Columns ``test``, ``celltype`` and ``reason``.
    adjusted_distances : dict of str to pandas.DataFrame (n_samples x n_samples)
        Cell type -> sample distances with the nuisance part of the design removed.
    influence : dict of str to pandas.DataFrame (rows = samples, columns = cell types), optional
        Effect -> the change of the effect when the sample is left out; None without ``influence``.
    distances : dict of str to pandas.DataFrame
        The input distance matrices.
    design : Design
        The design tested.
    notes : list of str
        Messages of the relabeling plans.
    settings : dict
        The settings of the call, including the resolved scheme and the seed.
    """
    results: pd.DataFrame           # long table: one row per cell type x effect
    wide: pd.DataFrame              # the engine's table, one row per cell type
    global_p: pd.DataFrame
    fits: dict
    skipped: pd.DataFrame
    adjusted_distances: dict        # cell type -> DataFrame
    influence: dict | None          # effect -> samples x cell types DataFrame of the change when the sample is left out
    distances: dict
    design: Design
    notes: list
    settings: dict

    def __repr__(self):
        return f"ExpressionShifts({len(self.wide)} cell types, {len(self.skipped)} skipped; {self.settings.get('scheme')} relabelings)\n" + repr(self.results)


def expression_shifts(D_list: dict, design: Design, meta: pd.DataFrame, dist: str = "cor", permutation: str = "auto", n_permutations: int = 999,
                      block_vars=None, bias_correct: bool = True, influence: bool = True, min_samp_per_level: int = 3, seed: int | None = None,
                      alpha: float = 0.05, n_cells: pd.DataFrame | None = None, dispersion_formula: str | None = None, cell_number_adjust: bool = True,
                      residual_scale: str | None = None) -> ExpressionShifts:
    """The expression-shift test of `design` on per-cell-type sample distance matrices (see `cacoa.pseudobulk.sample_distances`).

    Parameters
    ----------
    D_list : dict of str to pandas.DataFrame (n_samples x n_samples)
        Cell type -> distances between its samples (``cacoa.pseudobulk.sample_distances()``).
    design : Design
        From ``build_design()``: the design matrices, the contrast and the grouping terms.
    meta : pandas.DataFrame (rows = samples)
        The sample table; the design's samples in it are used.
    dist : str, default "cor"
        The distance of the matrices: ``"cor"``, ``"l2"`` or ``"l1"``.
    permutation : str, default "auto"
        Relabeling scheme: ``"auto"``, ``"block"`` or ``"freedman-lane"`` (see ``build_plan()``).
    n_permutations : int, default 999
        Number of relabelings (all of them when fewer distinct ones exist).
    block_vars : list of str, optional
        Columns of ``meta`` defining exchange cells; None uses the design's grouping terms.
    bias_correct : bool, default True
        Subtract the expected contribution of the residual dispersion from the shift.
    influence : bool, default True
        Jackknife standard errors and leave-one-out effects (``influence``).
    min_samp_per_level : int, default 3
        Two-level contrasts: skip a cell type with fewer samples than this at either compared level.
    seed : int, optional
        Seed of the relabelings (the core's generator); None draws one at random (recorded in ``settings``).
    alpha : float in (0, 1), default 0.05
        Significance level of the ``flags``.
    n_cells : pandas.DataFrame (rows = cell types, columns = samples), optional
        Cells per cell type and sample (``Pseudobulk.n_cells``); None: no 1 / n.cells dispersion term.
    dispersion_formula : str, optional
        Formula of the dispersion design; None uses ``"~ <tested>"``.
    cell_number_adjust : bool, default True
        Add the per-sample 1 / n.cells term to the dispersion design (needs ``n_cells``).
    residual_scale : str, optional
        Freedman-Lane only: scale of the relabeled F (see ``residual_scale_of()``).

    Returns
    -------
    ExpressionShifts
        The long ``results`` table, the per-cell-type ``wide`` table, ``global_p``, adjusted distances and influence.
    """
    r = test_pairwise_effects(D_list, design, meta, dispersion_formula=dispersion_formula, dist=dist, permutation=permutation, n_permutations=n_permutations,
                              block_vars=block_vars, bias_correct=bias_correct, influence=influence, min_samp_per_level=min_samp_per_level, seed=seed, alpha=alpha,
                              cell_number_adjust=cell_number_adjust, n_cells=n_cells, residual_scale=residual_scale)
    label = test_label(design)
    rows = effect_rows(r, label)
    g = r.global_p.assign(test=label, **{"test.id": 1})
    adjusted = {}
    for ct, e in r.fits.items():
        if e["ok"]:
            M = adjusted_distance_matrix(e["G"], nuisance_columns(e), dist)
            adjusted[ct] = pd.DataFrame(M, index=e["samples"], columns=e["samples"])
    infl = None
    if influence:
        ok = {ct: e for ct, e in r.fits.items() if e["ok"] and e.get("influence") is not None}
        if ok:
            samples = list(meta.index); infl = {}
            for eff in EFFECTS:
                m = pd.DataFrame(np.nan, index=samples, columns=list(ok))
                for ct, e in ok.items():
                    m.loc[e["influence"]["effects"].index, ct] = e["influence"]["effects"][eff].to_numpy() - e[eff]
                infl[eff] = m
    skipped = r.skipped.assign(test=label)[["test", "celltype", "reason"]] if len(r.skipped) else pd.DataFrame(columns=["test", "celltype", "reason"])
    return ExpressionShifts(results=rows, wide=r.results, global_p=g, fits=r.fits, skipped=skipped, adjusted_distances=adjusted, influence=infl, distances=D_list,
                            design=design, notes=r.notes,
                            settings=dict(dist=dist, permutation=permutation, scheme=r.plan.scheme, n_permutations=n_permutations, seed=r.call_info["seed"],
                                          block_vars=r.call_info["block_vars"], bias_correct=bias_correct, influence=influence, min_samp_per_level=min_samp_per_level,
                                          alpha=alpha, cell_number_adjust=cell_number_adjust, dispersion_formula=dispersion_formula))
