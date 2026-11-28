"""The model layer: a formula and a test on the sample table become the design matrices the core receives.

The conventions are those of the R package (`buildDesignMatrices()` in R/model_matrices.R), for the documented subset:
categorical and numeric covariates, interactions, a contrast between two levels of a factor, the slope of a numeric variable,
and one grouping term `(1 | g)`, which is removed from the fixed design and reported as the block variable.

- F: the tested factor first, in cell-means coding (one column per level, no intercept; its reference level first), the other
  factors treatment-coded with their first level as reference, numeric covariates as they are, interactions as R names them
  (`a:b`). A numeric tested variable keeps the intercept.
- contrast: +1 on the target level, -1 on the reference level, interactions of the tested factor with a numeric covariate at the
  covariate's mean over the samples; a numeric test puts 1 on its column.
- X = F c / |c|^2 (the direction of the contrast), Z = F N with N an orthonormal basis of the null space of c (the nuisance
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
    """Remove `(1 | g)` terms from the formula; return the fixed formula and the grouping variables."""
    groups = re.findall(r"\(\s*1\s*\|\s*([A-Za-z_.][A-Za-z0-9_.]*)\s*\)", formula)
    fixed = re.sub(r"\+?\s*\(\s*1\s*\|\s*[A-Za-z_.][A-Za-z0-9_.]*\s*\)", "", formula)
    fixed = re.sub(r"~\s*\+", "~", fixed).strip()
    if fixed.rstrip().endswith("~"):
        fixed = fixed + " 1"
    return fixed, groups


def choose_reference(x: pd.Series) -> tuple[str, list[str], str]:
    """R's chooseReferenceLevel(): an explicit (non-alphabetical) category order, a control-like name, else the most frequent."""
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
    """Design matrices of `formula` on the sample table `meta` for `test`: a column name (two levels: target vs reference), or
    `"var: target vs reference"`; a numeric column gives its slope."""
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
