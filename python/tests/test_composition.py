"""The composition test against the phase-0 reference: observed loadings, standard errors and statistics equal to R's; p-values
within Monte Carlo error on the designs without strata (CACOA_PHASE0 set; skipped otherwise)."""
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa import build_design
from cacoa.composition import clr_coordinates, composition

PHASE0 = os.environ.get("CACOA_PHASE0")
MODELS = [("sim", "base"), ("pf", "base"), ("pf", "age"), ("scc", "paired"), ("scc", "unpaired"), ("ms", "batch"), ("ms", "covariates"),
          ("sle", "cohort"), ("sle", "interaction"), ("onek1k", "age")]
FREE = {("sim", "base"), ("pf", "base"), ("pf", "age"), ("scc", "unpaired")}   # no grouping term: free relabelings in R too


def read(path, index_col=0):
    with gzip.open(path, "rt") as f:
        return pd.read_csv(f, index_col=index_col)


def test_clr_centering():
    c = pd.DataFrame([[3, 5, 2], [1, 0, 9]], index=["a", "b"], columns=list("xyz"))
    z = clr_coordinates(c)
    assert np.allclose(z.sum(axis=1), 0)


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
@pytest.mark.parametrize("fixture,model", MODELS)
def test_composition_matches_the_reference(fixture, model):
    root = Path(PHASE0); ref = root / "reference" / "cbe" / f"{fixture}__{model}"
    info = json.loads((root / "fixtures" / fixture / "fixture.json").read_text())
    spec = next(m for m in info["models"] if m["id"] == model)
    meta = pd.read_csv(root / "fixtures" / fixture / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    d = build_design(meta, spec["formula"], spec["test"])
    cnts = read(ref / "coda__cnts.csv.gz"); cnts.index = cnts.index.astype(str)
    B = 1999 if (fixture, model) in FREE else 0
    strata = None
    r = composition(cnts, d, n_randomizations=B, seed=1, strata=strata)
    eff = read(ref / "coda__fit__effect.csv.gz")["value"]; se = read(ref / "coda__fit__se.csv.gz")["value"]; st = read(ref / "coda__fit__stat.obs.csv.gz")["value"]
    types = list(eff.index)
    assert set(types) == set(r.loadings.index)
    assert np.allclose(r.loadings[types].to_numpy(), eff.to_numpy(), rtol=1e-9, atol=1e-10)
    assert np.allclose(r.se[types].to_numpy(), se.to_numpy(), rtol=1e-9, atol=1e-10)
    assert np.allclose(r.stat[types].to_numpy(), st.to_numpy(), rtol=1e-9, atol=1e-9)
    if B:
        pr = read(ref / "coda__fit__pval.csv.gz")["value"][types].to_numpy(); pp = r.p_value[types].to_numpy()
        tol = 4 * np.sqrt(pr * (1 - pr) * (1 / 9999 + 1 / B)) + 0.003
        assert np.all(np.abs(pp - pr) <= tol), np.column_stack([pr, pp, tol])
