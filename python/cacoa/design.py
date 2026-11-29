"""The design check without expression data (R: design_check.R, describeMetadata()): the role of each column of the sample
table as a covariate, and the associations among covariates on a common 0-1 scale (bias-corrected Cramer's V for two
factors, the correlation ratio for a factor and a number, |Spearman| for two numbers)."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

_ID_NAME = re.compile(r"(^|[._ ])(sample|donor|library|lib|patient|subject|individual|id|ids|barcode|run)([._ ]|$)|_id$|^id$|ids?$")


def _discrete(x: pd.Series) -> bool:
    return not pd.api.types.is_numeric_dtype(x) or pd.api.types.is_bool_dtype(x)


def describe_metadata(meta: pd.DataFrame, max_missing_frac: float = 0.3, max_levels_frac: float = 1 / 3) -> pd.DataFrame:
    """One row per column of the sample table: its type, number of levels, smallest level, missing values and its role as a
    covariate (`usable`, `id-like`, `constant`, `high-cardinality`, `mostly-missing`), as R's describeMetadata()."""
    n = len(meta); rows = []
    for v in meta.columns:
        x = meta[v]; disc = _discrete(x); xx = x.dropna(); miss = int(x.isna().sum())
        typ = "logical" if pd.api.types.is_bool_dtype(x) else "numeric" if pd.api.types.is_numeric_dtype(x) else "factor"
        nlev = int(xx.astype(str).nunique()) if disc else int(xx.nunique())
        minlev = int(xx.astype(str).value_counts().min()) if disc and nlev else np.nan
        role = "usable"
        if nlev <= 1:
            role = "constant"
        elif miss > max_missing_frac * n:
            role = "mostly-missing"
        elif disc and nlev == len(xx) and len(xx) > 2:
            role = "id-like"
        elif disc and _ID_NAME.search(v.lower()) and nlev > 2 * len(xx) / 3:
            role = "id-like"
        elif disc and nlev > max(2, n * max_levels_frac):
            role = "high-cardinality"
        elif typ == "numeric" and _ID_NAME.search(v.lower()) and nlev == len(xx):
            role = "id-like"
        rows.append(dict(column=v, type=typ, n_levels=nlev, min_level_size=minlev, n_missing=miss, role=role))
    return pd.DataFrame(rows)


def usable_covariates(meta: pd.DataFrame) -> list:
    """The columns of the sample table usable as covariates (R: describeMetadata()$role == "usable")."""
    d = describe_metadata(meta)
    return list(d.loc[d["role"] == "usable", "column"])


def cramers_v(x, y) -> float:
    """Bias-corrected Cramer's V (Bergsma 2013) of two discrete vectors."""
    from scipy.stats import chi2_contingency
    d = pd.DataFrame({"x": x, "y": y}).dropna(); n = len(d)
    tb = pd.crosstab(d["x"].astype(str), d["y"].astype(str))
    if n < 2 or tb.shape[0] < 2 or tb.shape[1] < 2:
        return np.nan
    chi = chi2_contingency(tb.to_numpy(), correction=False)[0]
    phi2 = chi / n; r, k = tb.shape
    phi2c = max(0.0, phi2 - (k - 1) * (r - 1) / (n - 1)); kc = k - (k - 1) ** 2 / (n - 1); rc = r - (r - 1) ** 2 / (n - 1)
    dd = min(kc - 1, rc - 1)
    return float(np.sqrt(phi2c / dd)) if dd > 0 else np.nan


def correlation_ratio(f, y) -> float:
    """The correlation ratio eta of a factor and a number: sqrt(between-group SS / total SS)."""
    d = pd.DataFrame({"f": f, "y": y}).dropna(); yv = d["y"].astype(float)
    if len(d) < 3 or d["f"].astype(str).nunique() < 2 or yv.var() == 0:
        return np.nan
    m = yv.groupby(d["f"].astype(str)).agg(["mean", "size"])
    return float(np.sqrt(np.sum(m["size"] * (m["mean"] - yv.mean()) ** 2) / np.sum((yv - yv.mean()) ** 2)))


def covariate_association(x: pd.Series, y: pd.Series) -> float:
    """The association of two covariates on a 0-1 scale (R: covariateAssociation())."""
    dx, dy = _discrete(x), _discrete(y)
    if dx and dy:
        return cramers_v(x, y)
    if dx:
        return correlation_ratio(x, y)
    if dy:
        return correlation_ratio(y, x)
    d = pd.DataFrame({"x": x, "y": y}).astype(float); d = d[np.isfinite(d).all(axis=1)]
    return float(abs(d["x"].corr(d["y"], method="spearman"))) if len(d) >= 3 else np.nan


def association_matrix(meta: pd.DataFrame, covariates) -> pd.DataFrame:
    """The covariates' pairwise associations (diagonal 1)."""
    cov = list(covariates); A = pd.DataFrame(np.eye(len(cov)), index=cov, columns=cov)
    for i in range(len(cov)):
        for j in range(i + 1, len(cov)):
            A.iloc[i, j] = A.iloc[j, i] = covariate_association(meta[cov[i]], meta[cov[j]])
    return A
