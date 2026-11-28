"""The relabeling plan (R: permutationPlan(), permutationStrata(), wholeUnitCells(), contrastSampleInfo()): which samples may
exchange labels, within which cells, by which scheme; the draws themselves come from the core (plan codes in, permutations out).

Supported: a contrast between two levels of a factor, or a numeric tested variable; discrete and numeric covariates; one
grouping term `(1 | g)` as the block variable (levels holding one value of the tested variable are exchanged as wholes among
the levels with the same make-up).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import _core
from .model import Design


@dataclass
class Plan:
    scheme: str
    in_set: np.ndarray            # per sample of the design
    stratum: np.ndarray           # cell codes
    label: np.ndarray             # label codes (distinct arrangements are counted per label)
    unit: np.ndarray              # 0, or the 1-based index of the level exchanged as a whole
    slot: np.ndarray
    unit_key: np.ndarray          # per unit (1-based index) its label code
    cells: list                   # the cells with at least two samples, as lists of 0-based sample positions
    n_distinct: float
    exhaustive: bool
    label_swap: bool
    p_floor: float
    n_permutations: int
    crosses_levels: bool = False
    notes: list = field(default_factory=list)
    samples: list = field(default_factory=list)

    def draw(self, seed: int = 1) -> np.ndarray:
        """n x B matrix of 0-based relabelings (enumerated when exhaustive)."""
        args = (self.in_set, self.stratum, self.label, self.unit if self.unit.any() else None, self.slot if self.unit.any() else None,
                self.unit_key if self.unit.any() else None)
        P = _core.enumerate_permutations(*args) if self.exhaustive else _core.draw_permutations(*args, B=self.n_permutations, seed=seed)
        return np.asfortranarray(P)


def _codes(values) -> np.ndarray:
    return pd.factorize(pd.Series(values).astype(str), sort=True)[0].astype(np.int32)


def _strata(meta: pd.DataFrame, svars: list) -> np.ndarray:
    """Cells of the combinations of the discrete variables (lexicographic level order, as R's interaction(lex.order = TRUE))."""
    if not svars:
        return np.zeros(len(meta), dtype=np.int32)
    key = meta[svars].astype(str).agg("\r".join, axis=1)
    return _codes(key)


def build_plan(design: Design, meta: pd.DataFrame, scheme: str = "auto", block_vars=None, n_permutations: int = 999, max_enumerate: int = 20000,
               residuals_within: bool = True, whole_levels: bool = True, samples=None) -> Plan:
    """The plan of `design` over `samples` (default: the rows of the design; a subset for the samples present in a cell type)."""
    samples = list(design.F.index) if samples is None else list(samples)
    m = meta.loc[samples]
    n = len(samples)
    fixed_vars = [v for v in _formula_vars(design.formula) if v in m.columns]
    numeric = [v for v in fixed_vars if pd.api.types.is_numeric_dtype(m[v]) and m[v].dtype != bool]
    discrete = [v for v in fixed_vars if v not in numeric]
    block_vars = list(block_vars) if block_vars is not None else list(design.block_vars)
    tested = design.tested
    numeric_test = design.target is None
    # the samples taking part and their labels
    if numeric_test:
        in_set = m[tested].notna().to_numpy(); labels = np.array([str(i) for i in range(n)]); tested_vars = [tested]
    else:
        lab = m[tested].astype(str).to_numpy(); in_set = np.isin(lab, [design.target, design.reference]); labels = lab; tested_vars = [tested]
    nuisance_numeric = [v for v in numeric if v not in tested_vars]
    notes = []
    if scheme == "auto":
        scheme = "freedman-lane" if nuisance_numeric and not block_vars else "block"
    unit = np.zeros(n, dtype=np.int32); slot = np.zeros(n, dtype=np.int32); unit_key = np.zeros(0, dtype=np.int32); crosses = False
    if scheme == "block":
        svars = [v for v in discrete if v not in tested_vars] + [v for v in block_vars if v not in discrete or v in tested_vars]
        svars = list(dict.fromkeys(v for v in svars if v in m.columns))
        stratum = _strata(m, svars)
        wu = _whole_unit_cells(m, in_set, labels, tested_vars, block_vars, stratum, [v for v in discrete if v not in tested_vars]) if whole_levels else None
        if wu is not None:
            stratum, unit, slot, unit_key = wu
            notes.append(f"levels of '{block_vars[0]}' holding one value of the tested variable are exchanged as wholes")
    else:
        svars = ([v for v in discrete if v not in tested_vars] if residuals_within else []) + block_vars
        svars = list(dict.fromkeys(v for v in svars if v in m.columns))
        stratum = _strata(m, svars)
        in_set = np.ones(n, dtype=bool); labels = np.array([str(i) for i in range(n)])
        crosses = (not residuals_within) and any(v not in tested_vars for v in discrete)
    label = _codes(labels)
    in_set_i = in_set.astype(np.int32)
    args = (in_set_i, stratum, label, unit if unit.any() else None, slot if unit.any() else None, unit_key if unit.any() else None)
    log_nd = _core.log_distinct_permutations(*args)
    n_distinct = math.exp(log_nd) if log_nd < 700 else math.inf
    exhaustive = math.isfinite(n_distinct) and n_distinct <= n_permutations and n_distinct <= max_enumerate
    label_swap = scheme == "block" and not nuisance_numeric and _label_swap(labels, in_set, stratum, unit, unit_key)
    p_floor = (1 + label_swap) / n_distinct if exhaustive else 1 / (n_permutations + 1)
    cells = [list(np.flatnonzero(in_set & (stratum == s))) for s in np.unique(stratum[in_set])]
    cells = [c for c in cells if len(c) >= 2]
    return Plan(scheme=scheme, in_set=in_set_i, stratum=stratum, label=label, unit=unit, slot=slot, unit_key=unit_key, cells=cells,
                n_distinct=n_distinct, exhaustive=exhaustive, label_swap=label_swap, p_floor=p_floor,
                n_permutations=int(round(n_distinct)) if exhaustive else n_permutations, crosses_levels=crosses, notes=notes, samples=samples)


def _formula_vars(formula: str) -> list:
    import re
    rhs = formula.split("~", 1)[1]
    return list(dict.fromkeys(t for t in re.findall(r"[A-Za-z_.][A-Za-z0-9_.]*", rhs) if t not in ("1", "0")))


def _whole_unit_cells(m, in_set, labels, tested_vars, block_vars, stratum, other_discrete):
    if len(block_vars) != 1 or block_vars[0] not in m.columns:
        return None
    g = m[block_vars[0]].astype(str).to_numpy(); gna = m[block_vars[0]].isna().to_numpy()
    key = m[tested_vars].astype(str).agg("\r".join, axis=1).to_numpy() if tested_vars else labels
    slot = _strata(m, other_discrete)
    ins = in_set & ~gna
    if not ins.any():
        return None
    levels = {}
    for i in np.flatnonzero(ins):
        levels.setdefault(g[i], []).append(i)
    single = {lv: ix for lv, ix in levels.items() if len(set(key[ix])) == 1}
    if not single:
        return None
    ordered = {lv: sorted(ix, key=lambda i: (slot[i], i)) for lv, ix in single.items()}
    sig = {lv: ",".join(str(slot[i]) for i in ix) for lv, ix in ordered.items()}
    lkey = {lv: key[ix[0]] for lv, ix in ordered.items()}
    codes = sorted(set(g[~gna]))
    unit = np.zeros(len(m), dtype=np.int32); st = stratum.astype(object).copy(); k = 0
    for sg in dict.fromkeys(sig.values()):
        d = [lv for lv in ordered if sig[lv] == sg]
        if len(d) < 2 or len(set(lkey[lv] for lv in d)) < 2:
            continue
        k += 1
        for lv in d:
            unit[ordered[lv]] = codes.index(lv) + 1
            st[ordered[lv]] = f"whole levels {k}"
    if k == 0:
        return None
    unit_key = np.zeros(len(codes), dtype=np.int32)
    key_codes = _codes(key)
    for lv in single:
        unit_key[codes.index(lv)] = key_codes[ordered[lv][0]]
    return _codes(st), unit, slot, unit_key


def _label_swap(labels, in_set, stratum, unit, unit_key) -> bool:
    lab = list(dict.fromkeys(labels[in_set]))
    if len(lab) != 2:
        return False
    for s in np.unique(stratum[in_set]):
        idx = np.flatnonzero(in_set & (stratum == s))
        if unit[idx[0]] > 0:
            units = list(dict.fromkeys(unit[idx])); v = [unit_key[u - 1] for u in units]; a, b = [_codes(labels)[np.flatnonzero(labels == l)[0]] for l in lab]
            if sum(x == a for x in v) != sum(x == b for x in v):
                return False
        else:
            v = labels[idx]
            if np.sum(v == lab[0]) != np.sum(v == lab[1]):
                return False
    return True
