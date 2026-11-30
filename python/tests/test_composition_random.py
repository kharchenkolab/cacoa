"""The random-baseline composition test (R: lmCoda(random.baseline = TRUE)) against R's results on the same counts, model, seed
and relabelings (tests/data/coda_random, written by env/dump_coda_random.R from the phase-0 scc/paired and sle/cohort counts):
loadings, standard errors, variance ratios and null loadings to rounding, p-values, the reference block and the global test
identical."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa import build_design
from cacoa.composition import composition, group_whitener, reml_variance_ratio

DATA = Path(__file__).parent / "data" / "coda_random"
CASES = sorted(p.stem for p in DATA.glob("*.json"))


def load(case):
    js = json.loads((DATA / f"{case}.json").read_text())
    c = js["counts"]; cnts = pd.DataFrame(np.asarray(c["values"], dtype=float), index=[str(s) for s in c["samples"]], columns=c["cell_types"])
    meta = pd.DataFrame(js["meta"], index=[str(s) for s in js["samples"]])
    return js, cnts, meta


@pytest.mark.parametrize("case", CASES)
def test_random_baseline_matches_r(case):
    js, cnts, meta = load(case); e = js["expected"]; ct = e["cell_types"]
    d = build_design(meta, js["formula"], js["test"])
    r = composition(cnts, d, n_randomizations=js["n_randomizations"], seed=js["seed"], meta=meta, random_baseline=True)
    assert np.allclose(r.loadings[ct].to_numpy(), e["loadings"], rtol=1e-9, atol=1e-10)
    assert np.allclose(r.se[ct].to_numpy(), e["se"], rtol=1e-9, atol=1e-10)
    assert np.allclose(r.random["theta"][ct].to_numpy(), e["theta"])
    assert r.df == e["df"]
    assert np.allclose(r.null_loadings.loc[ct].to_numpy(), np.asarray(e["null_loadings"], dtype=float), rtol=1e-8, atol=1e-9)
    assert np.array_equal(r.p_value[ct].to_numpy(), np.asarray(e["p"], dtype=float))
    assert abs(r.global_stat - e["global_stat"]) < 1e-8 * max(1.0, abs(e["global_stat"])) and r.global_p == e["global_p"]
    assert r.reference == [t for t in r.loadings.index if t in set(e["reference"])]
    assert np.allclose(r.p_reference[ct].to_numpy(), e["p_reference"])
    assert np.allclose(r.se_reference[ct].to_numpy(), e["se_reference"], rtol=1e-8)
    assert r.loo is None and r.random["group"] == d.block_vars[0]


def test_random_baseline_needs_a_grouping_term():
    js, cnts, meta = load(CASES[0])
    d = build_design(meta, "~ " + js["test"], js["test"])
    with pytest.raises(ValueError, match="grouping term"):
        composition(cnts, d, n_randomizations=19, seed=1, meta=meta, random_baseline=True)


def test_whitener_and_reml():
    rng = np.random.default_rng(3); g = np.repeat(np.arange(30), 4); F = np.column_stack([np.ones(120), np.tile([0.0, 1.0], 60)])
    Y = np.column_stack([rng.normal(0, np.sqrt(2), 30)[g] + rng.normal(size=120) for _ in range(40)])
    assert abs(np.log(reml_variance_ratio(Y, F, g) / 2)) < np.log(1.6)   # (R's test of remlVarianceRatio())
    W = group_whitener(g, 0.0); assert np.allclose(W(Y), Y)
    th = 1.5; m = 4; V = np.kron(np.eye(30), np.eye(m) + th * np.ones((m, m)))
    Wm = group_whitener(g, th)(np.eye(120)); assert np.allclose(Wm @ V @ Wm.T, np.eye(120), atol=1e-10)
