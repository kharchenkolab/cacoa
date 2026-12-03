"""The covariate screen and the variance partition on sample distances (R: covariate_screen.R): which variables of the sample
table go with the between-sample variation of each cell type's expression, alone (`marginal`) and next to the other screened
covariates (`partial`); chance-corrected R2 on the Gower matrix, Freedman-Lane permutation p-values from relabelings shared
across the cell types (the core's term kernel, as in R), BH over the grid, a per-covariate global p (max-statistic across cell
types) and an association with the per-sample dispersion. The relabelings are drawn by the core, R draws them with its own
generator, so p-values agree with R's within Monte Carlo error; R2 values are equal."""
from __future__ import annotations

from dataclasses import dataclass, field

import warnings

import numpy as np
import pandas as pd

from . import _core
from .shifts import as_squared_distance, gower_center, hat_info, uncenter_gower, fl_gower_parts


def covariate_columns(meta: pd.DataFrame, cov: str) -> pd.DataFrame:
    """The design columns of one covariate without the intercept (R: covariateColumns()): treatment-coded factors, numeric
    columns per standard deviation; formula transforms such as "np.log(pmi)" are allowed. Missing values stay missing.

    Parameters
    ----------
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table.
    cov : str
        A column of `meta`, or a formula term over its columns (e.g. ``"np.log(pmi)"``).

    Returns
    -------
    pandas.DataFrame (rows = samples)
        One column per non-reference level of a factor (named ``<cov><level>``, 0/1), or the numeric column; columns with
        more than two distinct values divided by their standard deviation.
    """
    from formulaic import model_matrix
    if cov in meta.columns:
        x = meta[cov]
        if pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(x):
            X = pd.DataFrame({cov: x.astype(float)}, index=meta.index)
        else:
            lv = list(x.cat.categories) if hasattr(x, "cat") else sorted(x.dropna().astype(str).unique())
            xs = x.astype(str).where(x.notna(), None)
            X = pd.DataFrame({f"{cov}{l}": np.where(xs.isna(), np.nan, (xs == l).astype(float)) for l in lv[1:]}, index=meta.index)
    else:
        X = model_matrix(cov, meta, na_action="ignore"); X = pd.DataFrame(np.asarray(X, dtype=float), index=meta.index, columns=list(X.columns))
        X = X.drop(columns=[c for c in X.columns if c == "Intercept"])
    for c in X.columns:
        v = X[c].dropna()
        if v.nunique() > 2:
            s = v.std()
            if np.isfinite(s) and s > 0:
                X[c] = X[c] / s
    return X


def _var_of(cov: str, meta: pd.DataFrame) -> str:
    """The sample-table column behind a covariate term (the column itself, or the first column named in a transform)."""
    if cov in meta.columns:
        return cov
    import re
    for name in re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", cov):
        if name in meta.columns:
            return name
    raise ValueError(f"no column of the sample table in {cov!r}")


def _effective_dimension(W, nu):
    if nu < 3:
        return np.nan
    a = np.sum(W * W); b = np.trace(W) ** 2; T2 = (a - b / nu) / ((nu - 1) * (nu + 2)); T1sq = (b - 2 * nu * T2) / nu ** 2
    r = T1sq / T2
    return r if np.isfinite(r) and r >= 1 else 1.0


def term_test_gower(G, Xf, Xr) -> dict:
    """PERMANOVA-type location test of the columns of Xf not in Xr on the Gower matrix (R: termTestGower()).

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances.
    Xf : numpy.ndarray (n_samples x columns)
        The full design (with the intercept), the reduced design plus the tested term's columns.
    Xr : numpy.ndarray (n_samples x columns)
        The reduced design (without the tested term).

    Returns
    -------
    dict
        ``R2`` (share of the total variation), ``R2_adj`` (chance-corrected), ``R2_partial`` (share of the variation left by
        `Xr`), ``F``, ``df``, ``nu`` (residual df), ``r_eff`` (effective dimension) and ``p_analytic`` (scaled F p-value); NaN
        when the term adds no rank or no residual df is left.
    """
    from scipy.stats import f as fdist
    n = G.shape[0]; hf = hat_info(Xf); hr = hat_info(Xr); df = hf.rank - hr.rank; nu = n - hf.rank
    if df <= 0 or nu <= 0:
        return dict(R2=np.nan, R2_adj=np.nan, R2_partial=np.nan, F=np.nan, df=df, nu=nu, r_eff=np.nan, p_analytic=np.nan)
    Rf = np.eye(n) - hf.H; W = Rf @ G @ Rf; ss = float(np.sum((hf.H - hr.H) * G)); rss = float(np.trace(W)); tss = float(np.trace(G))
    F = (ss / df) / (rss / nu); r = _effective_dimension(W, nu)
    return dict(R2=ss / tss, R2_adj=(ss - df * rss / nu) / (tss + rss / nu), R2_partial=ss / (ss + rss), F=F, df=df, nu=nu, r_eff=r,
                p_analytic=float(fdist.sf(F, df * r, nu * r)) if np.isfinite(r) else np.nan)


def _dispersion_y(G, Xloc):
    n = G.shape[0]; hi = hat_info(Xloc); R = np.eye(n) - hi.H
    r = np.sum((R @ G) * R, axis=1); ok = hi.h < 0.99
    return np.sqrt(np.maximum(r[ok], 0) / (1 - hi.h[ok])), ok


def _rss(Z, y):
    H = hat_info(Z).H; return float(np.sum((y - H @ y) ** 2))


def dispersion_term_test(G, Xloc, Zf, Zr) -> dict:
    """The term's association with the per-sample leverage-corrected dispersion, sqrt(v) regressed on Zf against Zr (R:
    dispersionTermTest()).

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances.
    Xloc : numpy.ndarray (n_samples x columns)
        The location design whose residuals give the per-sample dispersion.
    Zf : numpy.ndarray (n_samples x columns)
        The full design of the dispersion regression.
    Zr : numpy.ndarray (n_samples x columns)
        The reduced design of the dispersion regression (without the tested term).

    Returns
    -------
    dict
        ``F_disp``, ``p_disp`` (F-test p-value), ``df_disp`` and ``nu_disp``; NaN when the term adds no rank or no residual df
        is left.
    """
    from scipy.stats import f as fdist
    y, ok = _dispersion_y(G, Xloc); Zf = np.asarray(Zf)[ok]; Zr = np.asarray(Zr)[ok]; m = int(ok.sum())
    qf, qr = np.linalg.matrix_rank(Zf), np.linalg.matrix_rank(Zr); df = qf - qr; nu = m - qf
    if df <= 0 or nu <= 0:
        return dict(F_disp=np.nan, p_disp=np.nan, df_disp=df, nu_disp=nu)
    rf, rr = _rss(Zf, y), _rss(Zr, y); Fd = ((rr - rf) / df) / (rf / nu)
    return dict(F_disp=Fd, p_disp=float(fdist.sf(Fd, df, nu)), df_disp=df, nu_disp=nu)


def dispersion_r2(G, Xloc, Zf, Zr) -> float:
    """Chance-corrected R2 of the dispersion regression (R: dispersionR2()).

    Parameters
    ----------
    G : numpy.ndarray (n_samples x n_samples)
        Gower-centered matrix of the squared distances.
    Xloc : numpy.ndarray (n_samples x columns)
        The location design whose residuals give the per-sample dispersion.
    Zf : numpy.ndarray (n_samples x columns)
        The full design of the dispersion regression.
    Zr : numpy.ndarray (n_samples x columns)
        The reduced design of the dispersion regression.

    Returns
    -------
    float
        The adjusted R2 of the term in the regression of sqrt(dispersion); NaN when it cannot be computed.
    """
    y, ok = _dispersion_y(G, Xloc); Zf = np.asarray(Zf)[ok]; Zr = np.asarray(Zr)[ok]; m = int(ok.sum())
    qf, qr = np.linalg.matrix_rank(Zf), np.linalg.matrix_rank(Zr); df = qf - qr; nu = m - qf
    if df <= 0 or nu <= 0:
        return np.nan
    rf, rr = _rss(Zf, y), _rss(Zr, y)
    return (rr - rf - df * rf / nu) / (rr + rf / nu)


def _induce(P, idx):
    """A global relabeling matrix (1-based, samples x B) restricted to positions `idx`, as a permutation of them (R:
    inducePermutationSimple(), rank with ties first)."""
    sub = P[idx]
    return (np.argsort(np.argsort(sub, axis=0, kind="stable"), axis=0, kind="stable") + 1).astype(np.int32)


def _screen_one(G, meta, covariates, mode, adjust_cols, n_perm, P, dispersion=True):
    samples = list(G.index); Gm = G.to_numpy(); m = meta.loc[samples]
    cols = {v: covariate_columns(m, v) for v in covariates}
    base = pd.DataFrame({"(Intercept)": np.ones(len(samples))}, index=samples)
    if adjust_cols is not None:
        base = pd.concat([base, adjust_cols.loc[samples]], axis=1)
    rows, perm = [], {}
    for v in covariates:
        Xv = cols[v]; others = pd.concat([cols[o] for o in covariates if o != v], axis=1) if mode == "partial" and len(covariates) > 1 else None
        Xr = pd.concat([base, others], axis=1) if others is not None else base
        ok = np.asarray(pd.concat([Xr, Xv], axis=1).notna().all(axis=1)); n_used = int(ok.sum())
        if n_used < 4:
            rows.append(dict(covariate=v, mode=mode, n_used=n_used)); continue
        Gk = Gm[np.ix_(ok, ok)]; Xrk = Xr[ok].to_numpy(dtype=float); Xvk = Xv[ok].to_numpy(dtype=float)
        keep = (np.abs(Xrk).sum(axis=0) > 0) & np.r_[True, Xrk[:, 1:].std(axis=0, ddof=1) > 0] if Xrk.shape[1] > 1 else np.ones(Xrk.shape[1], bool)
        Xrk = Xrk[:, keep]; Xvk = Xvk[:, Xvk.std(axis=0, ddof=1) > 0]
        if Xvk.shape[1] == 0:
            rows.append(dict(covariate=v, mode=mode, n_used=n_used)); continue
        Xfk = np.c_[Xrk, Xvk]
        if not ok.all():
            Gk = gower_center(uncenter_gower(Gk))
        tt = term_test_gower(Gk, Xfk, Xrk)
        dd = dispersion_term_test(Gk, Xfk, Xfk, Xrk) if dispersion else dict(F_disp=np.nan, p_disp=np.nan, df_disp=np.nan, nu_disp=np.nan)
        r2d = dispersion_r2(Gk, Xfk, Xfk, Xrk) if dispersion else np.nan
        p_perm = p_disp_perm = np.nan; Fp = Fdp = None
        if n_perm > 0 and np.isfinite(tt["F"]):
            K1, K2, K3, K4 = fl_gower_parts(Gk, Xrk); Pk = _induce(P, np.flatnonzero(ok)) if P is not None else None
            hf, hr = hat_info(Xfk), hat_info(Xrk); need = bool(dispersion and np.isfinite(dd["F_disp"]))
            f_ = lambda a: np.asfortranarray(a, dtype=float)
            st = np.asarray(_core.permuted_term_stats_fl(f_(K1), f_(K2), f_(K3), f_(K4), f_(hf.H), f_(hr.H), f_(Xfk), f_(Xrk), float(hf.rank - hr.rank), float(n_used - hf.rank),
                                                         int(np.linalg.matrix_rank(Xfk)), int(np.linalg.matrix_rank(Xrk)), np.asfortranarray(Pk), need))
            Fp, Fdp = st[:, 0], st[:, 1]; B = Pk.shape[1]
            p_perm = (np.sum(Fp >= tt["F"] - 1e-12) + 1) / (B + 1)
            if need:
                fin = np.isfinite(Fdp); p_disp_perm = (np.sum(Fdp[fin] >= dd["F_disp"] - 1e-12) + 1) / (fin.sum() + 1)
                F0 = np.median(Fdp[fin]) if fin.any() else np.nan; dfd, nud = dd["df_disp"], dd["nu_disp"]   # (no relabeling with a finite statistic: no correction)
                if np.isfinite(F0) and dfd > 0 and nud > 0:
                    r2d = (dd["F_disp"] - F0) * dfd / (dd["F_disp"] * dfd + nud)
        rows.append(dict(covariate=v, mode=mode, n_used=n_used, R2=tt["R2"], R2_adj=tt["R2_adj"], R2_partial=tt["R2_partial"], F=tt["F"], df=tt["df"], r_eff=tt["r_eff"],
                         p_analytic=tt["p_analytic"], p_perm=p_perm, F_disp=dd["F_disp"], R2_disp_adj=r2d, p_disp_analytic=dd["p_disp"], p_disp_perm=p_disp_perm))
        perm[v] = dict(F=Fp, F_disp=Fdp)
    return pd.DataFrame(rows), perm


@dataclass
class CovariateScreen:
    """The result of the covariate screen (`screen_covariates()`; R: cao$screenCovariates()).

    Attributes
    ----------
    table : pandas.DataFrame
        Long table, one row per cell type (or summary row), covariate and mode: ``celltype``, ``covariate``, ``mode``,
        ``n_used`` (samples), ``R2``, ``R2_adj`` (chance-corrected), ``R2_partial``, ``F``, ``p`` and ``padj`` (BH per mode),
        the dispersion association ``F_disp``, ``R2_disp_adj``, ``p_disp``, ``padj_disp``, ``fallback`` (partial run as
        marginal for lack of df) and ``summary`` (a summary row).
    global_ : pandas.DataFrame
        Per covariate and mode: ``p_global`` (max-statistic p across cell types), ``n_sig`` and ``n_sig_disp`` (cell types
        with padj below alpha), ``n_types``, ``median_R2_adj``, and ``assoc_test`` (association with the tested variable,
        0-1) when a test variable is given.
    suggestion : str or None
        A model formula: the tested variable, the adjusting variables and the covariates significant in several cell types
        (not strongly associated with the tested variable).
    covariates : list of str
        The covariates screened.
    modes : list of str
        ``"marginal"`` and/or ``"partial"``.
    celltypes : list of str
        The cell types screened (summary rows excluded).
    summaries : list of str
        The summary rows (e.g. ``"all cell types"``, ``"composition"``).
    notes : list of str
        Excluded covariates and covariates constant within a cell type.
    settings : dict
        ``dist``, ``n_permutations``, ``alpha``, ``seed``, ``threshold_types`` (cell types needed for the suggestion),
        ``test_variable``, ``over_adjustment`` (covariates associated with the tested variable).
    """
    table: pd.DataFrame          # long: celltype, covariate, mode, n_used, R2, R2_adj, R2_partial, F, p, padj, F_disp, R2_disp_adj, p_disp, padj_disp, fallback, summary
    global_: pd.DataFrame        # per covariate and mode: the max-statistic p across cell types, the number of significant cell types, the median R2_adj
    suggestion: str | None       # a model formula: the tested variable and the covariates associated in several cell types
    covariates: list
    modes: list
    celltypes: list
    summaries: list
    notes: list = field(default_factory=list)
    settings: dict = field(default_factory=dict)


def screen_covariates(D: dict, meta: pd.DataFrame, covariates=None, mode: str = "both", adjust_for=None, dist: str = "cor", test_variable: str | None = None,
                      n_permutations: int = 199, min_samples_per_type: int = 6, max_partial_df: int = 5, alpha: float = 0.05, seed: int = 1,
                      summary=(), dist_of=None) -> CovariateScreen:
    """The covariate screen on per-cell-type sample distances `D` (name -> samples x samples DataFrame), as R's
    screenCovariates(): per covariate and cell type the chance-corrected R2 of the between-sample variation, alone and next to
    the other covariates, with Freedman-Lane permutation p-values from relabelings shared across the cell types.

    Parameters
    ----------
    D : dict of str to pandas.DataFrame (n_samples x n_samples)
        Per cell type (or summary row) the sample distance matrix; entries with fewer than `min_samples_per_type` samples are
        left out.
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table; its rows must cover the samples of `D`.
    covariates : sequence of str, optional
        Columns (or formula terms) to screen; None takes the columns `describe_metadata()` marks usable. Constant, mostly
        missing and id-like columns are excluded.
    mode : {"both", "marginal", "partial"}, default "both"
        ``"marginal"``: each covariate alone; ``"partial"``: next to the other screened covariates; ``"both"``: both.
    adjust_for : str, optional
        Variables in every model, as ``"~ a + b"`` or ``"a + b"`` (columns of `meta`); they are not screened.
    dist : str, default "cor"
        Distance type of the matrices (``"cor"``, ``"l2"``, ``"l1"``), which sets how they are squared for the Gower matrix.
    test_variable : str, optional
        The tested variable of the model: covariates strongly associated with it are kept out of the suggestion.
    n_permutations : int, default 199
        Number of relabelings for the p-values; 0 uses the analytic p-values.
    min_samples_per_type : int, default 6
        Fewest samples a distance matrix needs to be screened.
    max_partial_df : int, default 5
        A partial screen with fewer residual df than this falls back to the marginal one (``fallback`` in the table).
    alpha : float, default 0.05
        Adjusted p-value threshold for counting significant cell types.
    seed : int, default 1
        Seed of the relabelings.
    summary : sequence of str, default ()
        Names in `D` screened as summary rows (all cell types, composition): adjusted among themselves and kept out of the
        global p-values.
    dist_of : dict of str to str, optional
        Per name in `D` a distance type overriding `dist` (e.g. ``"l2"`` for the composition).

    Returns
    -------
    CovariateScreen
        The long ``table`` (R2, p, padj per cell type and covariate), the per-covariate ``global_`` p-values and the
        ``suggestion`` formula.
    """
    from .design import describe_metadata
    desc = describe_metadata(meta); notes = []
    covs = list(covariates) if covariates is not None else list(desc.loc[desc["role"] == "usable", "column"])
    bad = [c for c in covs if c in set(desc.loc[desc["role"].isin(["constant", "mostly-missing", "id-like"]), "column"])]
    if bad:
        notes.append("excluded: " + ", ".join(bad)); covs = [c for c in covs if c not in bad]
    adj_vars = []
    if adjust_for:
        adj_vars = [v.strip() for v in adjust_for.replace("~", "").split("+") if v.strip() in meta.columns]
    covs = [c for c in dict.fromkeys(covs) if c not in adj_vars]
    if not covs:
        raise ValueError("no covariates to screen")
    modes = ["marginal", "partial"] if mode == "both" else [mode]
    D = {k: v for k, v in D.items() if v is not None and len(v) >= min_samples_per_type}
    if not D:
        raise ValueError(f"no cell type has at least {min_samples_per_type} samples")
    dist_of = dist_of or {}
    # each matrix in the order of the sample table: the shared relabelings are taken by position, so that the same samples are
    # relabeled whatever order the matrices come in (and as in R)
    pos = {s: i for i, s in enumerate(meta.index)}
    D = {k: v.loc[o, o] for k, v in D.items() for o in [sorted(v.index, key=lambda s: pos.get(s, len(pos)))]}
    Gs = {k: pd.DataFrame(gower_center(as_squared_distance(v.to_numpy(), dist_of.get(k, dist))), index=v.index, columns=v.index) for k, v in D.items()}
    summ = [k for k in summary if k in Gs]
    if len(summ) == len(Gs):
        summ = []
    adjust_cols = pd.concat([covariate_columns(meta, v) for v in adj_vars], axis=1) if adj_vars else None
    all_samples = list(meta.index)
    P = None
    if n_permutations > 0:
        from .composition import draw_permutations
        P = np.asarray(draw_permutations(len(all_samples), n_permutations, seed=seed)) + 1   # free relabelings of all samples, shared by the cell types (1-based)
    runs, tabs, dropped = {}, [], []
    for ct, G in Gs.items():
        samples = list(G.index); Pk = _induce(P, [all_samples.index(s) for s in samples]) if P is not None else None
        const = [v for v in covs if meta.loc[samples, _var_of(v, meta)].dropna().astype(str).nunique() < 2]
        if const:
            dropped.append(f"{'/'.join(const)} in {ct}")
        cc = [v for v in covs if v not in const]; runs[ct] = {}
        if not cc:
            continue
        for md in modes:
            fallback = False
            if md == "partial":
                q_all = 1 + (adjust_cols.shape[1] if adjust_cols is not None else 0) + sum(covariate_columns(meta.loc[samples], v).shape[1] for v in cc)
                fallback = len(samples) - q_all < max_partial_df
            tb, perm = _screen_one(G, meta, cc, "marginal" if (md == "partial" and fallback) else md, adjust_cols, n_permutations, Pk)
            tb["mode"] = md; tb["fallback"] = fallback; tb["celltype"] = ct; tabs.append(tb); runs[ct][md] = perm
    if dropped:
        notes.append("constant within a cell type (not tested there): " + "; ".join(dropped))
    tab = pd.concat(tabs, ignore_index=True)
    from .composition import bh_adjust
    tab["p"] = tab["p_perm"] if n_permutations > 0 else tab["p_analytic"]; tab["p_disp"] = tab["p_disp_perm"] if n_permutations > 0 else tab["p_disp_analytic"]
    tab["summary"] = tab["celltype"].isin(summ); tab["padj"] = np.nan; tab["padj_disp"] = np.nan

    def bh(p):
        p = np.asarray(p, dtype=float); out = np.full(len(p), np.nan); fin = np.isfinite(p)
        if fin.any():
            out[fin] = bh_adjust(p[fin])
        return out
    for md in modes:
        for sr in (False, True):
            i = (tab["mode"] == md) & (tab["summary"] == sr)
            tab.loc[i, "padj"] = bh(tab.loc[i, "p"]); tab.loc[i, "padj_disp"] = bh(tab.loc[i, "p_disp"])
    glob = []
    for md in modes:
        for v in covs:
            rows = tab[(tab["mode"] == md) & (tab["covariate"] == v) & ~tab["summary"]]; gp = np.nan
            if n_permutations > 0 and len(rows):
                obs = rows["F"].to_numpy(dtype=float); perm = [runs[ct].get(md, {}).get(v, {}).get("F") for ct in rows["celltype"]]
                okc = np.isfinite(obs) & np.array([x is not None and len(x) == n_permutations for x in perm])
                if okc.any():
                    Pm = np.column_stack([perm[i] for i in np.flatnonzero(okc)]); mu = Pm.mean(axis=0); sd = Pm.std(axis=0, ddof=1); sd[~np.isfinite(sd) | (sd == 0)] = np.nan
                    z_obs = (obs[okc] - mu) / sd; z_perm = (Pm - mu) / sd; u = np.isfinite(z_obs)
                    if u.any():
                        mx = np.nanmax(z_perm[:, u], axis=1); gp = (np.sum(mx >= np.max(z_obs[u])) + 1) / (len(mx) + 1)
            elif len(rows) and np.isfinite(rows["p"]).any():
                gp = min(1.0, float(np.nanmin(rows["p"])) * int(np.isfinite(rows["p"]).sum()))
            glob.append(dict(covariate=v, mode=md, p_global=gp, n_sig=int((rows["padj"] < alpha).sum()), n_sig_disp=int((rows["padj_disp"] < alpha).sum()),
                             n_types=len(rows), median_R2_adj=float(np.nanmedian(rows["R2_adj"])) if len(rows) and np.isfinite(rows["R2_adj"]).any() else np.nan))
    glob = pd.DataFrame(glob)
    over = []
    if test_variable is not None and test_variable in meta.columns:
        from .design import covariate_association
        glob["assoc_test"] = [np.nan if v == test_variable or v not in meta.columns else covariate_association(meta[test_variable], meta[v]) for v in glob["covariate"]]
        over = list(glob.loc[np.isfinite(glob["assoc_test"]) & (glob["assoc_test"] > 0.5), "covariate"].unique())
    sm = "partial" if "partial" in modes else modes[0]; g = glob[glob["mode"] == sm]
    cts = [c for c in Gs if c not in summ]; thr = max(1, min(3, len(cts) // 4))
    sel = [v for v in g.loc[g["n_sig"] >= thr, "covariate"] if v != test_variable and v not in over]
    terms = list(dict.fromkeys(([test_variable] if test_variable else []) + adj_vars + sel))
    return CovariateScreen(table=tab, global_=glob, suggestion=("~ " + " + ".join(terms)) if terms else None, covariates=covs, modes=modes, celltypes=cts,
                           summaries=summ, notes=notes, settings=dict(dist=dist, n_permutations=n_permutations, alpha=alpha, seed=seed, threshold_types=thr,
                                                                     test_variable=test_variable, over_adjustment=over))


def variance_partition(D: pd.DataFrame, meta: pd.DataFrame, covariates, dist: str = "cor") -> pd.Series | None:
    """Unique, shared and residual fractions of the between-sample variation of one distance matrix explained by 2-4
    covariates, chance-corrected (R: variancePartition()).

    Parameters
    ----------
    D : pandas.DataFrame (n_samples x n_samples)
        The sample distance matrix.
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table; its rows must cover the samples of `D`.
    covariates : sequence of str
        Two to four columns (or formula terms) of `meta`.
    dist : str, default "cor"
        Distance type of `D` (``"cor"``, ``"l2"``, ``"l1"``).

    Returns
    -------
    pandas.Series or None
        One value per covariate (its unique fraction), ``shared`` and ``residual``; None when fewer than 6 complete samples,
        a covariate constant, or no residual df.
    """
    G = gower_center(as_squared_distance(D.to_numpy(), dist)); samples = list(D.index); m = meta.loc[samples]
    if len(m) < 6 or any(m[v].dropna().astype(str).nunique() < 2 for v in covariates if v in m.columns):
        return None
    cols = {v: covariate_columns(m, v) for v in covariates}
    ok = np.asarray(pd.concat(list(cols.values()), axis=1).notna().all(axis=1))
    if ok.sum() < 6 or any((cols[v][ok].nunique() < 2).all() for v in covariates):
        return None
    G = gower_center(uncenter_gower(G[np.ix_(ok, ok)])); n = int(ok.sum()); tss = float(np.trace(G))

    def r2(vs):
        if not vs:
            return 0.0, 0
        X = np.c_[np.ones(n), np.column_stack([cols[v][ok].to_numpy(dtype=float) for v in vs])]
        hi = hat_info(X); return (float(np.sum(hi.H * G)) - float(G.sum()) / n) / tss, hi.rank - 1
    fr, fq = r2(list(covariates))
    if n - 1 - fq < 1:
        return None
    rss = tss * (1 - fr); nu = n - 1 - fq
    adj = lambda frac, q: (frac * tss - q * rss / nu) / (tss + rss / nu)
    uniq = {}
    for v in covariates:
        rr, rq = r2([c for c in covariates if c != v]); uniq[v] = adj(fr - rr, fq - rq)
    full_adj = adj(fr, fq)
    return pd.Series({**uniq, "shared": full_adj - sum(uniq.values()), "residual": 1 - full_adj})


def joint_distance(D: dict, n_cells: dict, weighting: str = "cells") -> pd.DataFrame:
    """The sample distance over all cell types (R: prepareJointExpressionDistance()): the mean of the per-type matrices,
    a pair weighted in a type by sqrt(min(cells)) of its two samples (`"cells"`) or equally (`"equal"`). Cell types with fewer
    than three samples are left out; pairs that share no cell type are completed by `additive_completion()`.

    Parameters
    ----------
    D : dict of str to pandas.DataFrame (n_samples x n_samples)
        Per cell type the sample distance matrix.
    n_cells : dict of str to pandas.Series
        Per cell type the number of cells per sample (index = samples).
    weighting : {"cells", "equal"}, default "cells"
        Weight of a pair in a cell type: sqrt of the smaller cell count of its two samples, or 1 for samples with cells.

    Returns
    -------
    pandas.DataFrame (n_samples x n_samples)
        The joint distance over the union of the samples (sorted), zero diagonal.
    """
    used = [d for d in D.values() if len(d) >= 3]   # (the cell types used below; a sample seen only in the others is left out, as R)
    samples = sorted(set().union(*[set(d.index) for d in used])) if used else []; idx = {s: i for i, s in enumerate(samples)}; n = len(samples)
    num = np.zeros((n, n)); den = np.zeros((n, n))
    for ct, d in D.items():
        if len(d) < 3:   # as R's sample distances: cell types seen in fewer than three samples are left out
            continue
        ii = [idx[s] for s in d.index]; nc = np.array([float(n_cells[ct].get(s, 0)) for s in d.index])
        w = np.sqrt(np.minimum.outer(nc, nc)) if weighting == "cells" else np.outer(nc > 0, nc > 0).astype(float)
        num[np.ix_(ii, ii)] += d.to_numpy() * w; den[np.ix_(ii, ii)] += w
    with np.errstate(invalid="ignore", divide="ignore"):
        J = num / den
    np.fill_diagonal(J, 0)
    if np.isnan(J).any():   # pairs that share no cell type: completed by the four-point condition, as R does (ape::additive())
        J = additive_completion(J)
    return drop_incomplete_samples(pd.DataFrame(J, index=samples, columns=samples))


def drop_incomplete_samples(D: pd.DataFrame, min_samples: int = 3) -> pd.DataFrame:
    """Samples whose distances cannot be completed (they share no cell type with enough cells with the others) left out of a
    joint distance, the one with the most missing pairs first, with a warning naming them (R: dropIncompleteSamples())."""
    dropped = []
    while D.isna().to_numpy().any() and len(D) > min_samples:
        k = D.isna().sum(axis=1).idxmax(); dropped.append(k); D = D.drop(index=k, columns=k)
    if D.isna().to_numpy().any() or len(D) < min_samples:
        raise ValueError(f"too few samples share cell types to compare them over all cell types (fewer than {min_samples}); "
                         "a lower min_cells_per_sample may help")
    if dropped:
        warnings.warn(f"{len(dropped)} sample(s) share no cell type with enough cells with the others and are left out of the joint "
                      f"expression distance: {', '.join(sorted(map(str, dropped)))}", stacklevel=2)
    return D


def additive_completion(D) -> np.ndarray:
    """Missing entries (NaN or negative) of a distance matrix estimated from the four-point condition of an additive tree, as
    ape::additive() does (Makarenkov and Lapointe; ape's C_additive): each missing d(i, j) becomes the smallest
    max(d(i,k) + d(j,l), d(i,l) + d(j,k)) - d(k,l) over the quadruples with known distances, in passes until nothing changes;
    entries are filled in place in the order of the upper triangle, so later estimates use earlier ones.

    Parameters
    ----------
    D : array-like (n x n)
        Symmetric distance matrix; NaN or negative entries are missing.

    Returns
    -------
    numpy.ndarray (n x n)
        The completed matrix (estimates capped at the largest known distance); entries with no usable quadruple are NaN.
    """
    d = np.array(D, dtype=float); n = d.shape[0]
    d[~np.isfinite(d) | (d < 0)] = -1; np.fill_diagonal(d, 0)
    iu = np.triu_indices(n, 1); mx0 = float(d[iu].max()) if len(iu[0]) else 0.0
    changed = True
    while changed:
        changed = False
        for i in range(n - 1):
            for j in range(i + 1, n):
                if d[i, j] != -1:
                    continue
                ks = np.flatnonzero((d[i] != -1) & (d[j] != -1))
                if not len(ks):
                    continue
                sub = d[np.ix_(ks, ks)]; ok = (sub != -1) & ~np.eye(len(ks), dtype=bool)   # pairs (k, l), k != l, all four distances known
                if not ok.any():
                    continue
                a = d[i, ks][:, None] + d[j, ks][None, :]; b = d[i, ks][None, :] + d[j, ks][:, None]
                est = (np.maximum(a, b) - sub)[ok]
                d[i, j] = d[j, i] = min(mx0, float(est.min()))
                changed = True
    d[d == -1] = np.nan   # pairs without a usable quadruple stay missing (see drop_incomplete_samples())
    return d


def shift_sample_residuals(res) -> pd.DataFrame:
    """Samples x cell types: how far each sample's profile lies from its fitted position, relative to a typical sample of the
    cell type (log2 of the ratio of distances; R: shiftSampleResiduals()).

    Parameters
    ----------
    res : cacoa.shifts.ExpressionShifts
        Expression shifts of the distance model (``statistic="distance"``): its ``design``, ``distances`` and
        ``settings["dist"]`` are used.

    Returns
    -------
    pandas.DataFrame (rows = samples, columns = cell types)
        0.5 * log2 of each sample's leverage-corrected residual dispersion over the cell type's median; NaN where the cell
        type has fewer than 4 samples or too few residual df; all-NaN cell types dropped.
    """
    F = res.design.F; out = pd.DataFrame(np.nan, index=F.index, columns=list(res.distances))
    for ct, D in res.distances.items():
        sm = [s for s in F.index if s in D.index]
        if len(sm) < 4:
            continue
        X = F.loc[sm].to_numpy(); X = X[:, np.abs(X).sum(axis=0) > 1e-12]; hi = hat_info(X)
        if len(sm) - hi.rank < 2:
            continue
        G = gower_center(as_squared_distance(D.loc[sm, sm].to_numpy(), res.settings.get("dist", "cor"))); R = np.eye(len(sm)) - hi.H
        r = np.sum((R @ G) * R, axis=1); ok = hi.h < 1 - 1e-8; v = np.full(len(sm), np.nan); v[ok] = np.maximum(r[ok], 0) / (1 - hi.h[ok])
        md = np.nanmedian(v)
        if np.isfinite(md) and md > 0:
            out.loc[sm, ct] = 0.5 * np.log2(np.maximum(v, md * 1e-3) / md)
    return out.loc[:, out.notna().any()]
