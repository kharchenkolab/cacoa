"""The model layer: a formula and a test on the sample table become the design matrices the core receives.

The conventions are those of the R package (`buildDesignMatrices()` in R/model_matrices.R), for the documented subset:
categorical and numeric covariates, interactions, a contrast between two levels of a factor, the slope of a numeric variable,
and one grouping term `(1 | g)`, which is removed from the fixed design and reported as the block variable.

- F: the tested factor first, in cell-means coding (one column per level, no intercept; its reference level first), the other
  factors treatment-coded with their first level as reference, numeric covariates as they are, interactions as R names them
  (`a:b`). A numeric tested variable keeps the intercept.
- contrast: +1 on the target level, -1 on the reference level, interactions of the tested factor with a numeric covariate at the
  covariate's mean over the samples; a numeric test puts 1 on its column.
- X = F c / ``|c|^2`` (the direction of the contrast), Z = F N with N an orthonormal basis of the null space of c (the nuisance
  directions; only their span matters).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from formulaic import model_matrix

CONTROL_LIKE = {"control", "ctrl", "ctl", "healthy", "normal", "wt", "wildtype", "wild-type", "baseline", "ref", "reference",
                "untreated", "vehicle", "mock", "none", "hc", "nc"}


@dataclass
class Design:
    """The design matrices of a formula and a test on the sample table (from `build_design()`).

    Attributes
    ----------
    F : pandas.DataFrame (rows = samples, columns = design columns)
        The full design: the tested factor in cell-means coding (reference level first), the other terms as R names them.
    contrast : pandas.Series (index = columns of ``F``)
        The contrast: +1 on the target level, -1 on the reference level; a numeric test puts 1 on its column.
    X : pandas.DataFrame (n_samples x 1)
        The direction of the contrast, ``F c / |c|^2`` (column ``"contrast"``).
    Z : pandas.DataFrame (samples x nuisance directions) or None
        ``F N`` with ``N`` an orthonormal basis of the null space of the contrast; None when there is none.
    tested : str
        The tested variable (a column of the sample table).
    reference : str or None
        The reference level of a tested factor; None for a numeric test.
    target : str or None
        The target level of a tested factor; None for a numeric test.
    block_vars : list of str
        The grouping variables of the formula's ``(1 | g)`` terms, removed from the fixed design.
    formula : str
        The fixed formula (grouping terms removed).
    notes : list of str
        Notes on the choices made: the reference level, dropped samples or constant columns, interaction anchors.
    numeric_ref : dict of str to float
        The numeric covariates interacting with the tested factor and their means (where the contrast is taken).
    numeric_endpoints : tuple of float or None
        A numeric test: the values compared, ``(mean, mean + 1)``; None for a factor.
    """
    F: pd.DataFrame
    contrast: pd.Series
    X: pd.DataFrame
    Z: pd.DataFrame | None
    tested: str
    reference: str | None
    target: str | None
    block_vars: list[str] = field(default_factory=list)
    formula: str = ""
    notes: list[str] = field(default_factory=list)
    numeric_ref: dict = field(default_factory=dict)        # anchors of the numeric covariates interacting with the tested factor (their means)
    numeric_endpoints: tuple | None = None                 # a numeric test: the values compared (mean, mean + step)


def split_grouping(formula: str) -> tuple[str, list[str]]:
    """Remove `(1 | g)` terms from the formula; return the fixed formula and the grouping variables.

    Parameters
    ----------
    formula : str
        Model formula, e.g. ``"~ diagnosis + age + (1 | batch)"``.

    Returns
    -------
    tuple of (str, list of str)
        The formula without its grouping terms (``"~ 1"`` when nothing is left) and the grouping variables, e.g.
        ``("~ diagnosis + age", ["batch"])``.
    """
    groups = re.findall(r"\(\s*1\s*\|\s*([A-Za-z_.][A-Za-z0-9_.]*)\s*\)", formula)
    fixed = re.sub(r"\+?\s*\(\s*1\s*\|\s*[A-Za-z_.][A-Za-z0-9_.]*\s*\)", "", formula)
    fixed = re.sub(r"~\s*\+", "~", fixed).strip()
    if fixed.rstrip().endswith("~"):
        fixed = fixed + " 1"
    return fixed, groups


def choose_reference(x: pd.Series) -> tuple[str, list[str], str]:
    """R's chooseReferenceLevel(): an explicit (non-alphabetical) category order, a control-like name, else the most frequent.

    Parameters
    ----------
    x : pandas.Series
        The values of the tested variable over the samples; a categorical whose category order is not alphabetical gives its
        first level. Needs at least two observed levels.

    Returns
    -------
    tuple of (str, list of str, str)
        The reference level, the observed levels, and the reason: ``"explicit-order"``, ``"control-like"`` (exactly one level
        named like a control, e.g. ``"control"``, ``"healthy"``, ``"wt"``) or ``"most-frequent"``.
    """
    xx = x.dropna()
    if isinstance(x.dtype, pd.CategoricalDtype):
        levels = [str(l) for l in x.cat.categories if l in set(xx)]
        if levels != sorted(levels):
            return levels[0], levels, "explicit-order"
    else:
        levels = sorted(str(v) for v in xx.unique())
    if len(levels) < 2:
        raise ValueError("the test variable needs at least two observed levels")
    hit = [l for l in levels if l.lower() in CONTROL_LIKE]
    if len(hit) == 1:
        return hit[0], levels, "control-like"
    counts = xx.astype(str).value_counts()
    return max(levels, key=lambda l: (counts.get(l, 0), -levels.index(l))), levels, "most-frequent"


def _r_name(col: str) -> str:
    """formulaic's column names in R's convention: `var[T.level]` and `var[level]` -> `varlevel`, `Intercept` -> `(Intercept)`."""
    parts = []
    for p in col.split(":"):
        m = re.fullmatch(r"(.+?)\[(?:T\.)?(.+)\]", p)
        parts.append(m.group(1) + m.group(2) if m else ("(Intercept)" if p == "Intercept" else p))
    return ":".join(parts)


def build_design(meta: pd.DataFrame, formula: str, test: str, reference: str | None = None) -> Design:
    """Design matrices of `formula` on the sample table `meta` for `test` (R: buildDesignMatrices()).

    Parameters
    ----------
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table; samples with a missing value in a formula variable are dropped from the design.
    formula : str
        Model formula over the columns of `meta`, e.g. ``"~ diagnosis + age + (1 | batch)"``; ``(1 | g)`` terms become
        block variables.
    test : str
        The tested variable: a column name (a factor with two levels, or a numeric column whose slope is tested), or
        ``"var: target vs reference"`` for a factor with more levels or to fix the reference.
    reference : str, optional
        Reference level of the tested factor; overrides the one in `test` and the automatic choice (`choose_reference()`).

    Returns
    -------
    Design
        The design matrices ``F``, ``X``, ``Z``, the ``contrast``, the tested variable with its ``target`` and ``reference``
        levels, the ``block_vars`` and the ``notes``.
    """
    fixed, block_vars = split_grouping(formula)
    m = re.fullmatch(r"\s*([A-Za-z_.][A-Za-z0-9_.]*)\s*(?::\s*(.+?)\s+vs\s+(.+?))?\s*", test)
    if not m:
        raise ValueError(f"cannot read the test {test!r}")
    tested, target, ref = m.group(1), m.group(2), m.group(3)
    if tested not in meta.columns:
        raise ValueError(f"the tested variable {tested!r} is not a column of the sample table")
    data = meta.copy()
    numeric_test = pd.api.types.is_numeric_dtype(data[tested]) and not isinstance(data[tested].dtype, pd.CategoricalDtype) and data[tested].dtype != bool
    notes = []
    if numeric_test:
        if target is not None:
            raise ValueError("a numeric tested variable has no levels")
        ref_level = None
    else:
        chosen, levels, reason = choose_reference(data[tested])
        ref_level = reference or ref or chosen
        if target is None:
            target = [l for l in levels if l != ref_level][0] if len(levels) == 2 else None
            if target is None:
                raise ValueError(f"{tested} has {len(levels)} levels: give the test as '{tested}: target vs reference'")
        if ref_level not in levels or target not in levels:
            raise ValueError(f"levels of {tested}: {levels}")
        notes.append(f"{tested}: reference level {ref_level!r} ({reason}); contrast {target} vs {ref_level}")
        data[tested] = pd.Categorical(data[tested].astype(str), categories=[ref_level] + [l for l in levels if l != ref_level])
    # the other factors: alphabetical levels unless a category order is given; strings and booleans as categoricals
    for col in data.columns:
        if col == tested:
            continue
        if data[col].dtype == bool or data[col].dtype == object or pd.api.types.is_string_dtype(data[col]):
            data[col] = pd.Categorical(data[col].astype(str), categories=sorted(data[col].dropna().astype(str).unique()))
    rhs = fixed.split("~", 1)[1].strip()
    # the tested factor first and without an intercept (R: designCoding()); a numeric test keeps the formula as it is
    if not numeric_test:
        terms = [t.strip() for t in re.split(r"\s*\+\s*", rhs) if t.strip() not in ("1", "")]
        if tested in terms:
            terms.remove(tested)
        rhs = " + ".join(["0", tested] + terms)
    F = model_matrix(rhs, data, ensure_full_rank=True)   # rows with a missing value are dropped, as R does
    F = pd.DataFrame(np.asarray(F, dtype=float), index=F.index, columns=[_r_name(c) for c in F.columns])
    if len(F) < len(data):
        notes.append(f"{len(data) - len(F)} sample(s) with missing values dropped from the design")
    # drop columns of a constant term (R: pruneFormulaByData) and columns that are all zero
    const = [c for c in F.columns if c != "(Intercept)" and F[c].nunique() == 1 and not (not numeric_test and c.startswith(tested))]
    if const:
        notes.append("constant columns dropped: " + ", ".join(const))
        F = F.drop(columns=const)
    # the contrast
    c = pd.Series(0.0, index=F.columns)
    if numeric_test:
        if tested not in F.columns:
            raise ValueError(f"{tested} is not a column of the design")
        c[tested] = 1.0
    else:
        c[tested + target] = 1.0
        c[tested + ref_level] = -1.0
        for col in F.columns:   # interactions of the tested factor with numeric covariates, at the covariate's mean
            parts = col.split(":")
            if len(parts) > 1 and any(p == tested + target or p == tested + ref_level for p in parts):
                others = [p for p in parts if p not in (tested + target, tested + ref_level)]
                if all(p in data.columns and pd.api.types.is_numeric_dtype(data[p]) for p in others):
                    anchor = float(np.prod([data[p].mean() for p in others]))
                    c[col] = anchor if (tested + target) in parts else -anchor
                    notes.append(f"{col}: compared at the mean of {', '.join(others)} ({anchor:.6g})")
                else:
                    raise ValueError(f"interaction {col} of the tested factor with a factor is outside the supported subset")
    if np.all(np.abs(c.values) < 1e-12):
        raise ValueError("the contrast is zero on this design")
    numeric_ref = {}
    numeric_endpoints = None
    if numeric_test:
        mean = float(data[tested].dropna().mean()); numeric_endpoints = (mean, mean + 1.0)   # R: resolveTests(), numeric.step = 1
    else:
        for col in F.columns:
            parts = col.split(":")
            if len(parts) > 1 and any(p == tested + target or p == tested + ref_level for p in parts):
                for p in parts:
                    if p in data.columns and pd.api.types.is_numeric_dtype(data[p]):
                        numeric_ref[p] = float(data[p].mean())
    cv = c.values
    X = pd.DataFrame(F.values @ (cv / np.sum(cv ** 2)), index=F.index, columns=["contrast"])
    Q = np.linalg.qr(cv[:, None], mode="complete")[0]
    N = Q[:, 1:]
    Z = pd.DataFrame(F.values @ N, index=F.index, columns=[f"nuisance{i + 1}" for i in range(N.shape[1])]) if N.shape[1] else None
    return Design(F=F, contrast=c, X=X, Z=Z, tested=tested, reference=ref_level, target=target if not numeric_test else None,
                  block_vars=block_vars, formula=fixed, notes=notes, numeric_ref=numeric_ref, numeric_endpoints=numeric_endpoints)


_REASONS = {"control-like": "matched a control-like name", "explicit-order": "first level of the category order",
            "most-frequent": "the most frequent level", "user": "given"}


@dataclass
class Model:
    """The model every analysis uses (R: `cao$setModel()`): the formula, the test, the sample table, the design and the
    relabeling plan of the samples. Pass it to the analyses in place of `formula` and `test`; printing it shows the summary.

    Attributes
    ----------
    formula : str
        The model formula, e.g. ``"~ diagnosis + age + (1 | batch)"``.
    test : str
        The tested variable as given, e.g. ``"diagnosis"`` or ``"diagnosis: MS vs Control"``.
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table of the model's samples.
    design : Design
        The design matrices and the contrast (see `build_design()`).
    plan : cacoa.plan.Plan
        How the samples are relabeled for the p-values: the scheme, the strata, the number of distinct relabelings and the
        smallest attainable p-value (``p_floor``).
    reference_reason : str or None
        How the reference level was chosen: ``"user"``, ``"explicit-order"``, ``"control-like"`` or ``"most-frequent"``; None
        for a numeric test.
    issues : list of tuple of (str, str)
        The design issues as (severity, message), severity ``"error"``, ``"warning"`` or ``"note"``.
    """
    formula: str
    test: str
    meta: pd.DataFrame
    design: Design
    plan: object
    reference_reason: str | None = None
    issues: list = field(default_factory=list)      # (severity, message)

    @property
    def samples(self) -> list:
        """The samples of the design (list of str)."""
        return list(self.design.F.index)

    def summary(self) -> str:
        """The printed description of the model.

        Returns
        -------
        str
            The formula and grouping terms, the test with its reference level, the adjusting covariates, the relabeling scheme
            with its number of distinct relabelings and smallest p-value, the number of samples used and the issues.
        """
        d, p = self.design, self.plan
        lines = [f"Model: {self.formula}"]
        if d.block_vars:
            g = ", ".join(f"(1 | {v})" for v in d.block_vars)
            lines.append(f"       grouping term{'s' if len(d.block_vars) > 1 else ''} {g}: not fitted; the tested variable is exchanged within "
                         f"{'their' if len(d.block_vars) > 1 else 'its'} levels" + ("; levels that hold one value of it are exchanged as wholes" if p.unit.any() else ""))
        if d.target is not None:
            alt = f'; to change: test = "{d.tested}: {d.reference} vs {d.target}"' if self.reference_reason not in (None, "user") else ""
            lines.append(f"Test: {d.tested}: {d.target} vs {d.reference}  (reference '{d.reference}': {_REASONS.get(self.reference_reason, self.reference_reason)}{alt})")
        else:
            lines.append(f"Test: slope of {d.tested}")
        fixed_vars = [v for v in re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", d.formula.split("~", 1)[1]) if v != d.tested and v in self.meta.columns]
        adj = f"adjusted for {', '.join(dict.fromkeys(fixed_vars))}; " if fixed_vars else "unadjusted; "
        in_set = p.in_set.astype(bool); n_strata = len(np.unique(p.stratum[in_set]))
        nd = f"{p.n_distinct:,.0f} distinct" if np.isfinite(p.n_distinct) and p.n_distinct < 1e7 else "> 10 million distinct"
        n_ch = self.n_exchangeable()
        lines.append(f"       {adj}permutations: {p.scheme}{f' within {n_strata} strata' if n_strata > 1 else ''} ({nd}); "
                     f"{n_ch} of {len(self.samples)} samples can change their value; smallest p-value {p.p_floor:.2g}")
        if d.target is not None:
            lines.append(f"       shift > 0: {d.target} samples differ from {d.reference} samples in a common direction, beyond within-group variability")
        sev = [s for s, _ in self.issues]
        iss = ", ".join(f"{sev.count(s)} {s}{'' if sev.count(s) == 1 else 's'}" for s in ("error", "warning", "note") if sev.count(s)) or "none"
        lines.append(f"Samples: {len(self.samples)} used.   Issues: {iss}")
        lines += [f"  {s}: {m}" for s, m in self.issues]
        return "\n".join(lines)

    def n_exchangeable(self) -> int:
        """The number of samples that take another value of the tested variable in some relabeling.

        Returns
        -------
        int
            The count of such samples (out of `samples`).
        """
        p = self.plan; in_set = p.in_set.astype(bool)
        if p.scheme != "block":
            return int(in_set.sum())
        ok = np.zeros(len(in_set), dtype=bool)
        for s in np.unique(p.stratum[in_set]):
            idx = in_set & (p.stratum == s)
            if len(np.unique(p.label[idx])) > 1:
                ok |= idx
        units = p.unit > 0
        if units.any() and len(np.unique(p.unit_key)) > 1:
            ok |= units & in_set
        return int(ok.sum())

    def __repr__(self) -> str:
        return self.summary()


def set_model(meta: pd.DataFrame, formula: str, test: str, samples=None, n_permutations: int = 999, block_vars=None) -> Model:
    """The model of `formula` and `test` on the sample table `meta`, with its relabeling plan and the design checks, as R's
    `cao$setModel()` prints them. The analyses take it in place of `formula` and `test`.

    Parameters
    ----------
    meta : pandas.DataFrame (rows = samples, columns = covariates)
        The sample table.
    formula : str
        Model formula over the columns of `meta`, e.g. ``"~ diagnosis + age + (1 | batch)"``.
    test : str
        The tested variable: a column name, or ``"var: target vs reference"`` (see `build_design()`).
    samples : collection of str, optional
        The samples to use (rows of `meta`); None uses all rows.
    n_permutations : int, default 999
        Number of relabelings drawn for the p-values when they are not enumerated; sets the smallest attainable p-value.
    block_vars : sequence of str, optional
        Variables within whose levels the tested variable is exchanged; None takes the formula's ``(1 | g)`` terms.

    Returns
    -------
    Model
        The formula, test, sample table, ``design``, relabeling ``plan`` and ``issues``.
    """
    from .plan import build_plan
    m = meta if samples is None else meta.loc[[s for s in meta.index if s in set(samples)]]
    design = build_design(m, formula, test)
    plan = build_plan(design, m, block_vars=block_vars, n_permutations=n_permutations)
    reason = None
    if design.target is not None:
        mm = re.fullmatch(r"\s*[A-Za-z_.][A-Za-z0-9_.]*\s*:\s*(.+?)\s+vs\s+(.+?)\s*", test)
        reason = "user" if mm else choose_reference(m[design.tested])[2]
    model = Model(formula=formula, test=test, meta=m, design=design, plan=plan, reference_reason=reason)
    n_ch = model.n_exchangeable()
    if plan.p_floor > 0.001 + 1e-12 and plan.exhaustive:
        model.issues.append(("warning", f"only {plan.n_distinct:,.0f} distinct permutations; the smallest attainable p-value is {plan.p_floor:.3g} "
                                        "-> fewer strata (grouping terms), or more samples"))
    if design.target is not None:
        for v in design.block_vars:
            if v in m.columns:
                per = m.loc[design.F.index].groupby(v, observed=True)[design.tested].nunique()
                k = int((per == 1).sum())
                if k:
                    model.issues.append(("note", f"'{v}': {k} of {len(per)} levels hold one value of '{design.tested}'; their samples keep it in every "
                                                 f"relabeling ({n_ch} of {len(design.F)} samples can change their value)"))
    model.issues += [("note", n) for n in plan.notes]
    used = [v for v in dict.fromkeys(re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", formula.split("~", 1)[-1])) if v in m.columns and v != design.tested]
    numeric = [v for v in used if v not in design.block_vars and pd.api.types.is_numeric_dtype(m[v]) and not pd.api.types.is_bool_dtype(m[v])]
    for v in [u for u in dict.fromkeys(re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", formula.split("~", 1)[-1])) if u in m.columns]:
        x = m[v]; k = x.nunique()   # a number with few values is fitted as a trend (as R's designIssues; two values: the same fit as a factor)
        if pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(x) and 3 <= k <= 5:
            model.issues.append(("note", f"'{v}' is numeric with {k} values: it is fitted as a linear trend -> if its values are labels "
                                         f"(e.g. batches), make it categorical (meta['{v}'].astype('category'))"))
    if numeric and design.block_vars:   # as R's permutation plan
        model.issues.append(("note", f"continuous covariate(s) {', '.join(numeric)} with grouping variable(s) {', '.join(design.block_vars)}: the rows of the "
                                     "design are exchanged within the groups (the covariate moves with the tested variable; approximate)"))
    if design.target is not None:   # continuous covariates outside the range of a level of the tested factor (R: rangeOverlapIssue())
        for v in numeric:
            r = range_overlap_issue(m[v], m[design.tested], v, design.tested)
            if r is not None:
                model.issues.append((r[0], f"test '{design.tested}': {r[1]} -> {r[2]}"))
    return model


def range_overlap_issue(x, g, v: str, tv: str, note_share: float = 0.1, warn_share: float = 0.25):
    """A continuous covariate outside the range of the other levels of the tested factor (R: rangeOverlapIssue()).

    Returns
    -------
    tuple of (str, str, str) or None
        (severity, message, suggestion) for the level with the largest share of samples outside the others' range, when at
        least two samples and `note_share` of the level are outside ("warning" from `warn_share`); None otherwise.
    """
    ok = x.notna() & g.notna(); x = x[ok].astype(float); g = g[ok].astype(str); lv = list(dict.fromkeys(g))
    if len(lv) < 2 or x.nunique() < 3:
        return None
    worst = None
    for k in lv:
        xi, xo = x[g == k], x[g != k]
        if len(xi) < 2 or len(xo) < 2:
            continue
        lo, hi = int((xi < xo.min()).sum()), int((xi > xo.max()).sum()); out = lo + hi
        if out >= 2 and out / len(xi) >= note_share and (worst is None or out / len(xi) > worst["share"]):
            worst = dict(share=out / len(xi), level=k, out=out, n=len(xi), lo=lo, hi=hi, rng=(xo.min(), xo.max()))
    if worst is None:
        return None
    side = "outside" if worst["lo"] and worst["hi"] else ("below" if worst["lo"] else "above")
    others = f"'{[l for l in lv if l != worst['level']][0]}'" if len(lv) == 2 else "the other levels"
    msg = (f"{worst['out']} of {worst['n']} '{worst['level']}' samples have '{v}' {side} the range of {others} ({worst['rng'][0]:.3g}-{worst['rng'][1]:.3g}): "
           f"adjusted for '{v}', the {tv} effect there rests on a fitted trend of '{v}' beyond the values observed in {others}")
    return ("warning" if worst["share"] >= warn_share else "note", msg, f"compare with the samples in the common range of '{v}'")


def resolve_model(formula, test, meta):
    """Resolve the arguments of an analysis: `formula` may be a Model, giving its formula and test, and its sample table unless
    `meta` is given.

    Parameters
    ----------
    formula : str or Model
        Model formula, or a model from `set_model()`.
    test : str or None
        The tested variable; required when `formula` is a string, else overrides the model's test.
    meta : pandas.DataFrame (rows = samples, columns = covariates) or None
        The sample table; None takes the model's (or stays None for a string formula).

    Returns
    -------
    tuple of (str, str, pandas.DataFrame or None)
        The formula, the test and the sample table.
    """
    if isinstance(formula, Model):
        return formula.formula, (test or formula.test), (meta if meta is not None else formula.meta)
    if test is None:
        raise ValueError("give the test variable, or a model from set_model() in place of the formula")
    return formula, test, meta
