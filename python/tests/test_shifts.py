"""The distance model of the cell-type expression shifts: a planted shift is found on synthetic data (block and Freedman-Lane
relabelings, numeric test); and, with the phase-0 fixtures, the results equal R's testPairwiseEffects() on the sim fixture with
the core's draws from the same seed (tests/data/sim_shifts, written by env/dump_shifts.R): estimates, errors and bands to 1e-8,
p-values exactly."""
import gzip
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa import build_design
from cacoa.shifts import expression_shifts
from cacoa.shifts import test_pairwise_effects as pairwise_effects

PHASE0 = os.environ.get("CACOA_PHASE0")
DATA = Path(__file__).parent / "data"


def synthetic(seed=1, n=16, shift=0.8):
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n)]
    meta = pd.DataFrame({"treatment": ["control"] * (n // 2) + ["treated"] * (n // 2), "age": rng.normal(50, 8, n).round()}, index=samples)
    D = {}
    for ct in ["A", "B", "C"]:
        X = rng.normal(size=(n, 50)); X[n // 2:] += shift if ct == "A" else 0.0
        Xc = X - X.mean(axis=0); U = Xc / np.sqrt((Xc ** 2).sum(axis=1))[:, None]; Dm = 1 - U @ U.T; np.fill_diagonal(Dm, 0)
        D[ct] = pd.DataFrame(Dm, index=samples, columns=samples)
    nc = pd.DataFrame(rng.integers(20, 200, (3, n)), index=["A", "B", "C"], columns=samples)
    return meta, D, nc


@pytest.mark.parametrize("formula,scheme", [("~ treatment", "block"), ("~ treatment + age", "freedman-lane")])
def test_planted_shift_is_found(formula, scheme):
    meta, D, nc = synthetic()
    d = build_design(meta, formula, "treatment")
    r = expression_shifts(D, d, meta, n_permutations=199, seed=3, n_cells=nc)
    assert r.settings["scheme"] == scheme
    w = r.wide.set_index("celltype")
    assert w.loc["A", "p.shift"] < 0.05 and w.loc["A", "shift"] > 0.2
    assert (w.loc[["B", "C"], "shift"].abs() < 0.1).all()
    assert r.global_p.set_index("effect").loc["shift", "p"] < 0.05
    assert set(r.results["effect"]) == {"shift", "var", "total"} and len(r.results) == 9
    assert r.influence["shift"].shape == (16, 3)
    assert all(np.allclose(np.diag(M.to_numpy()), 0) for M in r.adjusted_distances.values())


def test_numeric_test_runs():
    meta, D, nc = synthetic()
    d = build_design(meta, "~ treatment + age", "age")
    r = pairwise_effects(D, d, meta, n_permutations=49, seed=3, n_cells=nc)
    assert r.plan.scheme == "block" and len(r.results) == 3
    assert np.isnan(r.results["n.ref"]).all()


def test_small_cell_type_is_skipped():
    meta, D, nc = synthetic()
    D["C"] = D["C"].iloc[:4, :4]
    d = build_design(meta, "~ treatment", "treatment")
    r = pairwise_effects(D, d, meta, n_permutations=19, seed=1)
    assert list(r.skipped["celltype"]) == ["C"] and len(r.results) == 2


# ---- against R ----

NUMERIC = ["shift", "var", "total", "ratio", "shift.norm", "var.norm", "total.norm", "s.ref", "s.alt", "F", "se.shift", "se.var", "se.total",
           "null.shift.lo", "null.shift.hi", "null.var.lo", "null.var.hi", "cell.assoc", "n.perm.distinct", "p.floor", "p.floor.total"]
EXACT = ["p.shift", "p.var", "p.total", "padj.shift", "padj.var", "padj.total", "p.fwer.shift", "p.fwer.var", "p.fwer.total", "n", "n.ref", "n.alt", "n.perm"]
SAME = ["scheme", "exhaustive", "flags", "disp.identifiable"]


def _sim_inputs():
    root = Path(PHASE0); ref = root / "reference" / "cbe" / "sim__base"
    meta = pd.read_csv(root / "fixtures" / "sim" / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    with gzip.open(DATA / "sim_pseudobulk" / "n_cells.csv.gz", "rt") as f:
        nc = pd.read_csv(f, index_col=0)
    D = {}
    for ct in nc.index:
        with gzip.open(ref / f"shifts__distances__{re.sub('[^A-Za-z0-9._-]', '_', ct)}.csv.gz", "rt") as f:
            D[ct] = pd.read_csv(f, index_col=0)
    return meta, D, nc


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
@pytest.mark.parametrize("model", ["fl", "block", "numeric"])
def test_equals_r(model):
    js = json.loads((DATA / "sim_shifts" / f"{model}.json").read_text())
    meta, D, nc = _sim_inputs()
    d = build_design(meta, js["formula"], js["test"])
    assert list(d.F.index) == js["samples"]
    r = pairwise_effects(D, d, meta, n_permutations=js["n_permutations"], seed=js["core_seed"], influence=True, n_cells=nc, return_perm_stats=True)
    assert r.plan.scheme == js["scheme"] and r.plan.exhaustive == js["exhaustive"]
    ref = pd.DataFrame(js["results"]).set_index("celltype"); got = r.results.set_index("celltype")
    assert list(got.index) == list(ref.index)
    for col in NUMERIC:
        a = got[col].to_numpy(dtype=float); b = ref[col].to_numpy(dtype=float)
        assert np.array_equal(np.isnan(a), np.isnan(b)), col
        assert np.allclose(a, b, rtol=1e-8, atol=1e-10, equal_nan=True), (col, np.column_stack([a, b]))
    for col in EXACT:
        a = got[col].to_numpy(dtype=float); b = ref[col].to_numpy(dtype=float)
        assert np.allclose(a, b, rtol=0, atol=1e-12, equal_nan=True), (col, np.column_stack([a, b]))
    for col in SAME:
        assert [str(x) for x in got[col]] == [str(x) for x in ref[col]], col
    g = pd.DataFrame(js["global"]).set_index("effect")["p"]
    assert np.allclose(r.global_p.set_index("effect")["p"].reindex(g.index).to_numpy(dtype=float), g.to_numpy(dtype=float), atol=1e-12, equal_nan=True)
    for ct, first in js["perm_first"].items():   # the first relabeled statistics, as a check of the induced relabelings themselves
        assert np.allclose(r.perm_stats[ct][:3], np.asarray(first, dtype=float), rtol=1e-8, atol=1e-10, equal_nan=True), ct


def test_sample_distances_core_equals_the_plain_formulas():
    """The core's sample distances (shared with R) against the numpy formulas; a constant profile gives NaN under 'cor'."""
    from cacoa import _core
    rng = np.random.default_rng(4); M = rng.normal(size=(8, 30)); M[7] = 0.0
    X = np.asfortranarray(M)
    D = np.asarray(_core.sample_distances(X, 0, True, 1))
    Xc = M - M.mean(axis=0); U = Xc / np.sqrt((Xc ** 2).sum(axis=1))[:, None]; ref = 1 - U @ U.T; np.fill_diagonal(ref, 0)
    assert np.allclose(D, ref, atol=1e-12)
    D0 = np.asarray(_core.sample_distances(X, 0, False, 1))   # the zero profile has no norm without centering
    assert np.isnan(D0[7, :7]).all() and D0[7, 7] == 0
    diff = M[:, None, :] - M[None, :, :]
    assert np.allclose(np.asarray(_core.sample_distances(X, 1, False, 2)), np.sqrt((diff ** 2).sum(axis=2)), atol=1e-12)
    assert np.allclose(np.asarray(_core.sample_distances(X, 2, False, 1)), np.abs(diff).sum(axis=2), atol=1e-12)
    assert np.array_equal(np.asarray(_core.sample_distances(X, 0, True, 4)), D, equal_nan=True)   # thread counts agree bitwise
