"""The composition test (R: lmCoda()): cell-type counts per sample on the centered log-ratio scale, fitted on the sample design
with the contrast and tested by relabeling in the core. The observed loadings, standard errors and statistics are those of the
R package; the relabelings are drawn here (free permutations of the samples, or within the levels of `strata`), so p-values
agree with R's within Monte Carlo error.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import _core
from .model import Design


@dataclass
class Composition:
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

    def table(self) -> pd.DataFrame:
        """One row per cell type: the clr loading, its standard error, the studentized statistic, the relabeling p-value and the
        Benjamini-Hochberg adjusted one."""
        return pd.DataFrame({"loading": self.loadings, "se": self.se, "stat": self.stat, "p": self.p_value, "padj": self.p_adjusted})


def clr_coordinates(counts: pd.DataFrame, zero_pseudocount: float = 0.5, scale_pseudocount: bool = True) -> pd.DataFrame:
    """Centered log ratios of the cell-type counts per sample, with the pseudocount scaled by the sample's cell number
    (R: computeILRMatrix() mapped back through the basis)."""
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
    portable generator (the same seed gives the same draws in R once R takes its draws from the core)."""
    stratum = np.zeros(n, dtype=np.int32) if strata is None else pd.factorize(np.asarray(strata))[0].astype(np.int32)
    label = np.arange(n, dtype=np.int32) if labels is None else pd.factorize(np.asarray(labels))[0].astype(np.int32)
    return np.asfortranarray(_core.draw_permutations(np.ones(n, dtype=np.int32), stratum, label, None, None, None, int(n_randomizations), 1 if seed is None else int(seed)))


def bh_adjust(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float); n = len(p); o = np.argsort(-p); q = np.empty(n)
    q[o] = np.minimum.accumulate(n / np.arange(n, 0, -1) * p[o])
    return np.minimum(q, 1.0)


def composition(counts: pd.DataFrame, design: Design, n_randomizations: int = 999, seed: int | None = None, strata=None,
                scheme: str = "auto", meta: pd.DataFrame | None = None, zero_pseudocount: float = 0.5, scale_pseudocount: bool = True,
                n_cores: int = 1) -> Composition:
    """Composition test of `design` on the cell-type counts per sample (rows = samples of the design, columns = cell types).
    With `meta` (the sample table) the relabelings follow the model's plan (R: permutationPlan(); the scheme "auto" as there);
    otherwise free permutations, or within `strata`."""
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
    return Composition(loadings=pd.Series(r["effect"], index=types), se=pd.Series(r["se"], index=types), stat=stat, p_value=p,
                       p_adjusted=pd.Series(bh_adjust(p.to_numpy()), index=types), df=int(r["df"][0]), global_stat=gstat, global_p=gp,
                       clr=Yc, n_randomizations=n_randomizations)
