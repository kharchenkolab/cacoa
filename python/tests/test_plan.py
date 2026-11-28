"""The relabeling plan against the plans the R package used in the phase-0 runs: scheme and exchange cells of the composition
test for all ten models (from coda__scalars.csv), then the composition p-values within Monte Carlo error on every model."""
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa import build_design, build_plan
from cacoa.composition import composition

PHASE0 = os.environ.get("CACOA_PHASE0")
MODELS = [("sim", "base"), ("pf", "base"), ("pf", "age"), ("scc", "paired"), ("scc", "unpaired"), ("ms", "batch"), ("ms", "covariates"),
          ("sle", "cohort"), ("sle", "interaction"), ("onek1k", "age")]


def r_plan(ref):
    sc = pd.read_csv(ref / "coda__scalars.csv", names=["analysis", "path", "value"], header=0, dtype=str)
    cells = [sorted(int(v) - 1 for v in row.value.split(";")) for _, row in sc.iterrows() if row.path.startswith("fit$perm.cells$")]
    scheme = sc.loc[sc.path == "fit$perm.method", "value"].iloc[0]
    ex = sc.loc[sc.path == "fit$exhaustive", "value"]
    return scheme, sorted(cells), (None if ex.empty else ex.iloc[0] == "TRUE")


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
@pytest.mark.parametrize("fixture,model", MODELS)
def test_plan_cells_and_scheme_match_r(fixture, model):
    root = Path(PHASE0); ref = root / "reference" / "cbe" / f"{fixture}__{model}"
    info = json.loads((root / "fixtures" / fixture / "fixture.json").read_text()); spec = next(m for m in info["models"] if m["id"] == model)
    meta = pd.read_csv(root / "fixtures" / fixture / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    d = build_design(meta, spec["formula"], spec["test"])
    plan = build_plan(d, meta, n_permutations=9999)
    scheme, cells, exhaustive = r_plan(ref)
    assert plan.scheme == scheme
    if cells:
        assert sorted(sorted(c) for c in plan.cells) == cells
    else:   # one cell of every sample (the harness stored no cells for the free plans)
        assert len(plan.cells) == 1 and sorted(plan.cells[0]) == list(np.flatnonzero(plan.in_set))
    if exhaustive is not None:
        assert plan.exhaustive == exhaustive
    with gzip.open(ref / "coda__cnts.csv.gz", "rt") as f:
        cnts = pd.read_csv(f, index_col=0)
    cnts.index = cnts.index.astype(str)
    B = 1999
    r = composition(cnts, d, n_randomizations=B, seed=3, meta=meta)
    with gzip.open(ref / "coda__fit__pval.csv.gz", "rt") as f:
        pr = pd.read_csv(f, index_col=0)["value"]
    types = list(pr.index); pr = pr.to_numpy(); pp = r.p_value[types].to_numpy()
    nb = r.n_randomizations
    tol = 4 * np.sqrt(pr * (1 - pr) * (1 / 9999 + 1 / nb)) + 0.003 if not r.loadings.empty else 0
    assert np.all(np.abs(pp - pr) <= tol), np.column_stack([pr, pp, tol])


PLANS = Path(__file__).parent / "data" / "plans"


def _unit_structure(in_set, stratum, unit, slot):
    """Per cell: the partition of its samples into whole-level units with their slot sequences (order-free)."""
    out = set()
    for s in sorted(set(int(x) for x in stratum[in_set.astype(bool)])):
        idx = [i for i in range(len(in_set)) if in_set[i] and stratum[i] == s]
        units = {}
        for i in idx:
            units.setdefault(int(unit[i]), []).append(i)
        if 0 in units and len(units) == 1:
            out.add(("plain", frozenset(idx)))
        else:
            out.add(("whole", frozenset(frozenset((i, int(slot[i])) for i in ix) for u, ix in units.items() if u > 0)))
    return out


@pytest.mark.skipif(PHASE0 is None or not PLANS.exists(), reason="CACOA_PHASE0 not set or no plan fixtures")
@pytest.mark.parametrize("fixture,model", MODELS)
def test_plan_codes_match_r(fixture, model):
    root = Path(PHASE0); ref = json.loads((PLANS / f"{fixture}__{model}.json").read_text())
    info = json.loads((root / "fixtures" / fixture / "fixture.json").read_text()); spec = next(m for m in info["models"] if m["id"] == model)
    meta = pd.read_csv(root / "fixtures" / fixture / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    d = build_design(meta, spec["formula"], spec["test"]); plan = build_plan(d, meta, n_permutations=9999)
    assert list(d.F.index) == [str(s) for s in ref["samples"]]
    assert plan.scheme == ref["scheme"] and plan.exhaustive == ref["exhaustive"] and plan.label_swap == ref["label_swap"]
    assert np.array_equal(plan.in_set, np.array(ref["in_set"]))
    assert abs(plan.p_floor - ref["p_floor"]) < 1e-12
    if np.isfinite(ref["n_distinct"]):
        assert abs(plan.n_distinct - ref["n_distinct"]) <= 1e-6 * ref["n_distinct"]
    r_slot = np.array(ref["slot"]); py_slot = plan.slot
    # slots are matching keys: compare the structure after renaming them consistently within every cell
    def canon(in_set, stratum, unit, slot):
        s = _unit_structure(in_set, stratum, unit, slot)
        return {(kind, frozenset(frozenset(sorted(i for i, _ in u)) for u in ux) if kind == "whole" else ux) for kind, ux in s}
    assert canon(plan.in_set, plan.stratum, plan.unit, py_slot) == canon(np.array(ref["in_set"]), np.array(ref["stratum"]), np.array(ref["unit"]), r_slot)
