"""Sensitivity of the results to the covariate set and to single samples (R: sensitivity.R): the expression shifts or the
composition refitted under alternative models (unadjusted; the current model; minus each adjusting covariate; minus each
grouping term; plus each of the top screened covariates; all screened), with the leave-one-sample-out range of each
estimate, summarized per cell type as R's two verdicts: does the size depend on the model (stable, changes by x %, sign
depends on the model, driven by one sample, near zero) and does the significance (significant in k of m models)."""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd


def _terms(formula: str):
    """The fixed terms and the grouping variables of a formula."""
    from .model import split_grouping
    fixed, groups = split_grouping(formula)
    rhs = fixed.split("~", 1)[1]
    return [t.strip() for t in re.split(r"\s*\+\s*", rhs) if t.strip() not in ("", "1", "0")], groups


def _formula(terms, groups) -> str:
    return "~ " + " + ".join(list(terms) + [f"(1 | {g})" for g in groups])


def _key(formula: str) -> str:
    t, g = _terms(formula)
    return "+".join(sorted(t) + sorted("|" + x for x in g))


def sensitivity_formulas(formula: str, test: str, meta: pd.DataFrame, screen=None, top_k: int = 3, min_resid_df: int = 5) -> dict:
    """The alternative models of R's sensitivityFormulas(), as formula strings named by their change: ``"unadjusted"``,
    ``"current"``, ``"minus <v>"`` per adjusting covariate, ``"minus (1 | g)"`` per grouping term, ``"plus <v>"`` per top
    screened covariate and ``"all screened"``; models equal to an earlier one are dropped.

    Parameters
    ----------
    formula : str
        The current model formula, e.g. ``"~ diagnosis + age + (1 | batch)"``.
    test : str
        The tested variable, ``"var"`` or ``"var: target vs reference"``.
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table (for the association of screened covariates with the tested variable and the df check).
    screen : CovariateScreen, optional
        A covariate screen (`screen_covariates()`); None adds no ``"plus"`` or ``"all screened"`` models.
    top_k : int, default 3
        Most screened covariates added, ranked by the number of significant cell types, then the global p; covariates
        nearly confounded with the tested variable (association >= 0.95) are skipped.
    min_resid_df : int, default 5
        Fewest residual df (samples minus design rank) the ``"all screened"`` model needs to be included.

    Returns
    -------
    dict of str to str
        Model name to formula, ``"current"`` included.
    """
    from .design import covariate_association
    tv = test.split(":")[0].strip(); terms, groups = _terms(formula); adj = [t for t in terms if t != tv]
    out = {"unadjusted": _formula([tv], groups), "current": formula}
    for v in adj:
        out[f"minus {v}"] = _formula([tv] + [a for a in adj if a != v], groups)
    for g in groups:
        out[f"minus (1 | {g})"] = _formula([tv] + adj, [x for x in groups if x != g])
    if screen is not None:
        sm = "partial" if "partial" in screen.modes else screen.modes[0]; g = screen.global_[screen.global_["mode"] == sm]
        g = g[~g["covariate"].isin([tv] + adj + groups) & np.isfinite(g["p_global"])].sort_values(["n_sig", "p_global"], ascending=[False, True], kind="stable")
        cand = [v for v in g.loc[g["n_sig"] > 0, "covariate"]]
        cand = [v for v in cand if (lambda a: 0 if not np.isfinite(a) else a)(covariate_association(meta[tv], meta[v]) if v in meta.columns else np.nan) < 0.95][:top_k]
        for v in cand:
            out[f"plus {v}"] = _formula([tv] + adj + [v], groups)
        if len(cand) > 1:
            from .model import build_design
            try:
                q = np.linalg.matrix_rank(build_design(meta, _formula([tv] + adj + cand, []), test).F.to_numpy())
            except Exception:
                q = np.inf
            if len(meta) - q >= min_resid_df:
                out["all screened"] = _formula([tv] + adj + cand, groups)
    keys = {k: _key(v) for k, v in out.items()}
    out = {k: v for k, v in out.items() if k == "current" or keys[k] != keys["current"]}
    seen, res = set(), {}
    for k, v in out.items():
        if keys[k] not in seen:
            seen.add(keys[k]); res[k] = v
    return res


@dataclass
class Sensitivity:
    """The result of a sensitivity check (`check_sensitivity()`, `check_composition_sensitivity()`; R: cao$checkSensitivity()).

    Attributes
    ----------
    table : pandas.DataFrame
        One row per model and cell type: ``model``, ``formula``, ``celltype``, ``estimate``, ``estimate_norm``, ``se_jk``
        (jackknife standard error), ``loo_min`` / ``loo_max`` (leave-one-sample-out range), ``p``, ``padj``; with gsd
        significance also ``p_distance`` / ``padj_distance``.
    summary : pandas.DataFrame
        One row per cell type: ``estimate_current``, ``same_sign``, ``n_significant``, ``n_models``, ``max_rel_change``,
        ``most_changing_model``, ``influential_sample``, ``influence_rel``, ``band_lo`` / ``band_hi`` (the relabeling noise
        band), and the verdicts ``verdict_magnitude``, ``verdict_significance`` and ``verdict``.
    formulas : dict of str to str
        The models fitted, name to formula.
    dropped : list of str
        Models that could not be fitted.
    analysis : str
        ``"expression.shifts"`` or ``"composition"``.
    settings : dict
        ``alpha``, ``n_permutations``, ``significance``, ``jackknife``.
    """
    table: pd.DataFrame          # model x cell type: estimate, estimate_norm, se_jk, loo_min, loo_max, p, padj
    summary: pd.DataFrame        # per cell type: the verdicts
    formulas: dict
    dropped: list = field(default_factory=list)
    analysis: str = "expression.shifts"
    settings: dict = field(default_factory=dict)


def _summary(tab: pd.DataFrame, influence: pd.DataFrame | None, band: pd.DataFrame | None, alpha=0.05, rel_change=0.5, influence_rel=0.2,
             untestable=()) -> pd.DataFrame:
    """R's sensitivitySummary(): per cell type the magnitude and significance verdicts."""
    rows = []
    for ct, d in tab.groupby("celltype", sort=False):
        cur = d[d["model"] == "current"]; est0 = float(cur["estimate"].iloc[0]) if len(cur) else float(d["estimate"].iloc[0])
        fin = d["estimate"][np.isfinite(d["estimate"])]; same_sign = len(set(np.sign(fin))) == 1
        n_sig = int((d["padj"] < alpha).sum()); m = int(np.isfinite(d["p"]).sum())
        v = d["estimate_norm"] if np.isfinite(d["estimate_norm"]).any() else d["estimate"]; v0 = float(v[d["model"] == "current"].iloc[0]) if len(cur) else float(v.iloc[0])
        max_rel = float(np.nanmax(np.abs(v - v0) / abs(v0))) if np.isfinite(v0) and v0 != 0 else np.nan
        worst = None
        if len(d) > 1:
            dd = d[d["model"] != "current"]; vv = v[d["model"] != "current"]
            worst = str(dd["model"].iloc[int(np.nanargmax(np.abs(vv - v0)))]) if len(dd) and np.isfinite(vv - v0).any() else None
        cur_sig = bool(len(cur) and np.isfinite(cur["padj"].iloc[0]) and cur["padj"].iloc[0] < alpha)
        flip = d[np.isfinite(d["padj"]) & ((d["padj"] < alpha) != cur_sig)]["model"].astype(str).tolist() if len(cur) else []
        infl_sample, infl_rel = None, np.nan
        if influence is not None and ct in influence.columns:
            ch = influence[ct].dropna()
            if len(ch) > 2:
                i = int(np.argmax(np.abs(ch.to_numpy()))); infl_rel = abs(ch.iloc[i]) / abs(est0) if est0 != 0 else np.nan
                others = np.abs(np.delete(ch.to_numpy(), i)); mad = 1.4826 * np.median(np.abs(others - np.median(others)))
                if abs(ch.iloc[i]) > np.median(others) + 3 * mad and np.isfinite(infl_rel) and infl_rel > influence_rel:
                    infl_sample = str(ch.index[i])
        lo = hi = np.nan
        if band is not None and ct in band.index:
            lo, hi = band.loc[ct, "lo"], band.loc[ct, "hi"]
        near0 = len(cur) == 1 and np.isfinite(lo) and np.isfinite(hi) and np.isfinite(cur["estimate_norm"].iloc[0]) and lo <= cur["estimate_norm"].iloc[0] <= hi
        m_est = int(np.isfinite(d["estimate"]).sum())
        v_mag = ("one model" if m_est <= 1 else "near zero (within the relabeling band)" if near0 else f"driven by sample {infl_sample}" if infl_sample
                 else "sign depends on the model" if not same_sign else f"estimate changes by {100 * max_rel:.0f}% ({worst})" if np.isfinite(max_rel) and max_rel > rel_change else "stable")
        if m <= 1:
            v_sig = f"one model ({'significant' if n_sig else 'not significant'})"
        elif n_sig == 0:
            v_sig = f"not significant in any of {m} models"
        elif n_sig == m:
            v_sig = f"significant in all {m} models"
        elif flip:
            v_sig = f"significant in {n_sig} of {m} models ({'not' if cur_sig else 'only'} with: {', '.join(flip)})"
        else:
            v_sig = f"significant in {n_sig} of {m} models"
        sig_change = bool(flip) if len(cur) else False
        verdict = (f"only one model could be fitted ({'significant' if n_sig else 'not significant'})" if m <= 1 else "no significant effect in any model" if n_sig == 0
                   else "no significant effect in the current model" if (not cur_sig and infl_sample) else f"driven by sample {infl_sample}" if infl_sample
                   else "sign sensitive to the adjustment set" if not same_sign else f"significance sensitive to the adjustment set ({', '.join(flip)})" if sig_change
                   else f"estimate changes by {100 * max_rel:.0f}% ({worst})" if np.isfinite(max_rel) and max_rel > rel_change else "robust")
        if ct in untestable:   # a single labeling under the current model: band and influence are degenerate (R: the same)
            v_mag = "not testable (no relabeling)"; v_sig = "not testable"; verdict = "not testable: the samples allow no relabeling under the current model"
        rows.append(dict(celltype=ct, estimate_current=est0, same_sign=same_sign, n_significant=n_sig, n_models=m, max_rel_change=max_rel, most_changing_model=worst,
                         influential_sample=infl_sample, influence_rel=infl_rel, band_lo=lo, band_hi=hi, verdict_magnitude=v_mag, verdict_significance=v_sig, verdict=verdict))
    return pd.DataFrame(rows)


def _loo_range(rows: pd.DataFrame, infl: pd.DataFrame | None) -> pd.DataFrame:
    rows = rows.copy(); rows["loo_min"] = np.nan; rows["loo_max"] = np.nan
    if infl is None:
        return rows
    for i, r in rows.iterrows():
        if r["celltype"] in infl.columns:
            ch = infl[r["celltype"]].dropna()
            if len(ch) > 1:
                rows.loc[i, "loo_min"] = r["estimate"] + ch.min(); rows.loc[i, "loo_max"] = r["estimate"] + ch.max()
    return rows


def check_sensitivity(adata, formula, test: str | None = None, sample_meta: pd.DataFrame | None = None, screen=None, formulas: dict | None = None, top_k: int = 3,
                      n_permutations: int = 999, seed: int = 1, jackknife: bool = True, alpha: float = 0.05, significance: str = "gsd",
                      min_samp_per_level: int = 2, current=None, current_gsd=None, **options) -> Sensitivity:
    """The expression shifts under alternative models (R: cao$checkSensitivity()): the distance model's normalized shift per
    model and cell type with its jackknife interval and leave-one-out range, its significance by gsd (`significance="gsd"`,
    as the main result) or by the distance model (`"distance"`). `min_samp_per_level` (default 2, as R's gsd runs) is the
    fewest samples per compared level a cell type needs. `current` / `current_gsd`: the stored distance-model and gsd
    results of the current model, used instead of refitting it; the gsd refits then use the permutation count of
    `current_gsd` (as R), so that their p-values have the resolution of the current model's.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: raw counts in ``X`` (or a layer given in `options`), the sample and cell type of each cell in ``obs``.
    formula : str or Model
        The current model formula, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then `test`
        and `sample_meta` come from it).
    test : str, optional
        The tested variable, ``"var"`` or ``"var: target vs reference"``; required when `formula` is a string.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, or the per-sample columns of ``obs``.
    screen : CovariateScreen, optional
        A covariate screen whose top covariates give ``"plus"`` models (see `sensitivity_formulas()`).
    formulas : dict of str to str, optional
        The models to fit, name to formula, instead of `sensitivity_formulas()`; name the current model ``"current"`` for
        the noise band and the influential-sample verdict.
    top_k : int, default 3
        Most screened covariates added as ``"plus"`` models.
    n_permutations : int, default 999
        Number of relabelings per refit (for gsd overridden by the count of `current_gsd`, when given).
    seed : int, default 1
        Seed of the relabelings.
    jackknife : bool, default True
        Leave-one-sample-out refits under every alternative model (R: ``jackknife``), which give each estimate its jackknife
        error and leave-one-out range; the current model always has them. False is faster.
    alpha : float, default 0.05
        Adjusted p-value threshold for significance in the verdicts.
    significance : {"gsd", "distance"}, default "gsd"
        Source of ``p`` / ``padj``: the gsd statistic (refitted per model) or the distance model; any other value acts as
        ``"distance"``.
    min_samp_per_level : int, default 2
        Fewest samples per compared level a cell type needs in the distance-model refits.
    current : cacoa.shifts.ExpressionShifts, optional
        Stored distance-model shifts of the current model (``statistic="distance"``), used instead of refitting it.
    current_gsd : cacoa.gsd.GsdShifts, optional
        Stored gsd shifts of the current model, used instead of refitting it.
    **options
        Forwarded to every `expression_shifts()` refit (both statistics), e.g. ``sample_key``, ``group_key``, ``layer``.

    Returns
    -------
    Sensitivity
        The per-model ``table`` (estimate, jackknife SE, leave-one-out range, p, padj) and the per-cell-type ``summary`` with
        the verdicts.
    """
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from . import tl
    n_gsd = int(current_gsd.settings.get("n_permutations", n_permutations)) if current_gsd is not None and getattr(current_gsd, "settings", None) else n_permutations
    formulas = formulas or sensitivity_formulas(formula, test, sample_meta, screen, top_k=top_k)
    tabs, dropped, cur_sh = [], [], None
    for nm, f in formulas.items():
        try:
            sh = current if (nm == "current" and current is not None) else tl.expression_shifts(adata, f, test, sample_meta=sample_meta, statistic="distance", n_permutations=n_permutations,
                                                                                               seed=seed, min_samp_per_level=min_samp_per_level,
                                                                                               **{"influence": jackknife or nm == "current", **options})
            r = sh.results[sh.results["effect"] == "shift"][["celltype", "estimate", "estimate.norm", "se.jk", "p", "padj"]].rename(columns={"estimate.norm": "estimate_norm", "se.jk": "se_jk"})
            if not len(r):
                dropped.append(nm); continue
            r = _loo_range(r, sh.influence.get("shift") if sh.influence else None)
            if significance == "gsd":
                g = current_gsd if (nm == "current" and current_gsd is not None) else tl.expression_shifts(adata, f, test, sample_meta=sample_meta, statistic="gsd", n_permutations=n_gsd,
                                                                                                          seed=seed, influence=False, n_null=0, **options)
                gg = g.results.set_index("celltype"); r["p_distance"] = r["p"]; r["padj_distance"] = r["padj"]
                r["p"] = r["celltype"].map(gg["p"]); r["padj"] = r["celltype"].map(gg["padj"])
            r["model"] = nm; r["formula"] = f; tabs.append(r)
            if nm == "current":
                cur_sh = sh
        except Exception:
            dropped.append(nm)
    if not tabs:
        raise ValueError("no alternative model could be fitted")
    tab = pd.concat(tabs, ignore_index=True)
    band = None; infl = None
    if cur_sh is not None:
        w = cur_sh.wide.set_index("celltype")
        if {"null.shift.lo", "null.shift.hi"} <= set(w.columns):
            band = w[["null.shift.lo", "null.shift.hi"]].rename(columns={"null.shift.lo": "lo", "null.shift.hi": "hi"})
        infl = cur_sh.influence.get("shift") if cur_sh.influence else None
    untestable = set()   # the labelings of the test that gives the significance (gsd induces the global relabelings per cell type)
    src = current_gsd if (significance == "gsd" and current_gsd is not None) else cur_sh
    if src is not None and "n.perm.distinct" in src.results.columns:
        r0 = src.results[src.results["effect"] == "shift"] if "effect" in src.results.columns else src.results
        untestable = set(r0.loc[r0["n.perm.distinct"] < 1.5, "celltype"])
    sk = getattr(src, "skipped", None)   # cell types the test skipped for having a single arrangement of their samples
    if sk is not None and len(sk) and {"celltype", "reason"} <= set(sk.columns):
        untestable |= set(sk.loc[sk["reason"].astype(str).str.contains("single arrangement"), "celltype"])
    summ = _summary(tab, infl, band, alpha=alpha, untestable=untestable)
    return Sensitivity(table=tab, summary=summ, formulas=formulas, dropped=dropped, analysis="expression.shifts",
                       settings=dict(alpha=alpha, n_permutations=n_permutations, significance=significance, jackknife=jackknife))


def check_composition_sensitivity(adata, formula, test: str | None = None, sample_meta: pd.DataFrame | None = None, screen=None, formulas: dict | None = None, top_k: int = 3,
                                  n_permutations: int = 999, seed: int = 1, alpha: float = 0.05, current=None, **options) -> Sensitivity:
    """The composition loadings under alternative models (R: cao$checkSensitivity("composition")): per model and cell type
    the loading (log2, relative to the geometric mean) with its jackknife standard error and leave-one-out range, and its
    permutation p-value; `current` (the stored composition result) supplies the current model's p-values and noise band.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells: the sample and cell type of each cell in ``obs``.
    formula : str or Model
        The current model formula, e.g. ``"~ diagnosis + age + (1 | batch)"``, or a model from ``set_model()`` (then `test`
        and `sample_meta` come from it).
    test : str, optional
        The tested variable, ``"var"`` or ``"var: target vs reference"``; required when `formula` is a string.
    sample_meta : pandas.DataFrame (rows = samples, columns = covariates), optional
        The sample table; None takes the model's, or the per-sample columns of ``obs``.
    screen : CovariateScreen, optional
        A covariate screen whose top covariates give ``"plus"`` models (see `sensitivity_formulas()`).
    formulas : dict of str to str, optional
        The models to fit, name to formula, instead of `sensitivity_formulas()`; name the current model ``"current"``.
    top_k : int, default 3
        Most screened covariates added as ``"plus"`` models.
    n_permutations : int, default 999
        Number of relabelings per refit (``n_randomizations`` of `composition()`).
    seed : int, default 1
        Seed of the relabelings.
    alpha : float, default 0.05
        Adjusted p-value threshold for significance in the verdicts.
    current : cacoa.composition.Composition, optional
        Stored composition result of the current model: its p-values replace the refit's and its null loadings give the
        noise band; None gives no band.
    **options
        Forwarded to every `composition()` refit, e.g. ``sample_key``, ``group_key``, ``exclude_types``.

    Returns
    -------
    Sensitivity
        The per-model ``table`` (log2 loading, jackknife SE, leave-one-out range, p, padj) and the per-cell-type ``summary``
        with the verdicts.
    """
    from .model import resolve_model
    formula, test, sample_meta = resolve_model(formula, test, sample_meta)
    from . import tl
    formulas = formulas or sensitivity_formulas(formula, test, sample_meta, screen, top_k=top_k)
    ln2 = np.log(2); tabs, dropped, cur_infl = [], [], None
    for nm, f in formulas.items():
        try:
            c = tl.composition(adata, f, test, sample_meta=sample_meta, n_randomizations=n_permutations, seed=seed, **options)
        except Exception:
            dropped.append(nm); continue
        l = c.loadings / ln2; r = pd.DataFrame({"celltype": l.index, "estimate": l.to_numpy(), "estimate_norm": l.to_numpy(), "p": c.p_value.to_numpy(), "padj": c.p_adjusted.to_numpy()})
        if nm == "current" and current is not None:
            r["p"] = r["celltype"].map(current.p_value); r["padj"] = r["celltype"].map(current.p_adjusted)
        r["se_jk"] = np.nan; r["loo_min"] = np.nan; r["loo_max"] = np.nan
        if c.loo is not None:
            loo = c.loo[l.index] / ln2; nj = len(loo)
            r["se_jk"] = np.sqrt((nj - 1) / nj * ((loo - loo.mean()) ** 2).sum()).to_numpy(); r["loo_min"] = loo.min().to_numpy(); r["loo_max"] = loo.max().to_numpy()
            if nm == "current":
                cur_infl = loo - l
        r["model"] = nm; r["formula"] = f; tabs.append(r)
    if not tabs:
        raise ValueError("no alternative model could be fitted")
    tab = pd.concat(tabs, ignore_index=True); band = None
    src = current if current is not None else None
    if src is not None and src.null_loadings is not None:
        q = src.null_loadings.quantile([0.025, 0.975], axis=1).T / ln2; band = pd.DataFrame({"lo": q[0.025], "hi": q[0.975]})
    summ = _summary(tab, cur_infl, band, alpha=alpha)
    return Sensitivity(table=tab, summary=summ, formulas=formulas, dropped=dropped, analysis="composition",
                       settings=dict(alpha=alpha, n_permutations=n_permutations, significance="permutation test (vs the geometric mean)", jackknife=True))
