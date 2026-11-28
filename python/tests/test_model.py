"""Conformance of the Python model layer with the design matrices the R package stored in the phase-0 reference runs
(set CACOA_PHASE0 to the phase0 directory; skipped otherwise)."""
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa.model import build_design, choose_reference, split_grouping

PHASE0 = os.environ.get("CACOA_PHASE0")
MODELS = [("sim", "base"), ("pf", "base"), ("pf", "age"), ("scc", "paired"), ("scc", "unpaired"), ("ms", "batch"), ("ms", "covariates"),
          ("sle", "cohort"), ("sle", "interaction"), ("onek1k", "age")]


def read(path):
    with gzip.open(path, "rt") as f:
        return pd.read_csv(f, index_col=0)


def test_split_grouping_and_reference():
    assert split_grouping("~ condition + age + (1 | cohort)") == ("~ condition + age", ["cohort"])
    assert split_grouping("~ (1 | pool) + age") == ("~ age", ["pool"])
    assert choose_reference(pd.Series(["IPF", "Control", "IPF"]))[0] == "Control"
    assert choose_reference(pd.Series(["B", "A", "B"]))[0] == "B"
    assert choose_reference(pd.Series(pd.Categorical(["b", "a"], categories=["b", "a"])))[0] == "b"


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
@pytest.mark.parametrize("fixture,model", MODELS)
def test_design_matches_the_reference(fixture, model):
    root = Path(PHASE0)
    info = json.loads((root / "fixtures" / fixture / "fixture.json").read_text())
    spec = next(m for m in info["models"] if m["id"] == model)
    meta = pd.read_csv(root / "fixtures" / fixture / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    d = build_design(meta, spec["formula"], spec["test"])
    ref = root / "reference" / "cbe" / f"{fixture}__{model}"
    F = read(ref / "coda__model__F.csv.gz"); F.index = F.index.astype(str)
    cF = pd.read_csv(gzip.open(ref / "coda__model__contrast.F.csv.gz", "rt"), index_col=0)["value"]
    X = read(ref / "coda__model__X.csv.gz"); X.index = X.index.astype(str)
    rows = [r for r in F.index if r in d.F.index]
    assert len(rows) == len(F.index), "every sample of the reference design is in the Python design"
    assert set(d.F.columns) == set(F.columns), (sorted(d.F.columns), sorted(F.columns))
    assert np.allclose(d.F.loc[rows, F.columns].values, F.values, atol=1e-9)
    assert np.allclose(d.contrast[F.columns].values, cF[F.columns].values, rtol=1e-9, atol=1e-9)
    assert np.allclose(d.X.loc[rows, "contrast"].values, X["contrast"].values, atol=1e-9)
    z_path = ref / "coda__model__Z.csv.gz"
    if z_path.exists():
        Z = read(z_path); Z.index = Z.index.astype(str)
        Zp = d.Z.loc[rows].values
        assert Zp.shape == Z.values.shape
        P1 = Zp @ np.linalg.pinv(Zp); P2 = Z.values @ np.linalg.pinv(Z.values)   # the same column space
        assert np.allclose(P1, P2, atol=1e-8)
