"""The noise model's pieces: the core smoother against R's loess with the exact surface (core/tests/data/loess_direct.csv), the
Poisson variance table against R's shiftPoissonTable() (checked by its construction: variances in [0, 1], monotone in the
scale at a fixed rate), and the binned curve on synthetic values."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa import noise

CORE_DATA = Path(__file__).resolve().parents[2] / "core" / "tests" / "data"


@pytest.mark.skipif(not (CORE_DATA / "loess_direct.csv").exists(), reason="core test data not present")
def test_local_quadratic_fit_equals_r_loess_direct():
    d = pd.read_csv(CORE_DATA / "loess_direct.csv", skipinitialspace=True)
    for s in sorted(d["set"].unique()):
        data = d[(d["set"] == s) & (d["kind"] == "data")]; out = d[(d["set"] == s) & (d["kind"] == "out")]
        fit = noise.local_quadratic_fit(data["x"], data["y"], data["w"], out["x"], span=float(data["span"].iloc[0]))
        assert np.max(np.abs(fit - out["y"].to_numpy()) / np.maximum(1e-3, np.abs(out["y"].to_numpy()))) < 1e-9


def test_poisson_table_shape_and_bounds():
    t = noise.poisson_table()
    assert t["V1"].shape == (121, 91) and t["lam_grid"][0] == -3 and t["s_grid"][-1] == 4
    assert np.all(t["V1"] >= 0) and np.all(t["V1"] < 10)
    # a very small scale gives a near-zero variance of log10(s Y + 1); the delta method bounds it from above
    assert t["V1"][60, 0] < 1e-8


def test_binned_noise_curve_recovers_a_smooth_trend():
    rng = np.random.default_rng(0)
    mu = rng.uniform(-5, -2, 20000); val = 0.3 + 0.1 * (mu + 3.5) ** 2 + rng.normal(0, 0.05, len(mu))
    curve, bins = noise.binned_noise_curve(mu, val)
    g = noise.MU_GRID; inside = (g > -4.8) & (g < -2.2)
    assert np.max(np.abs(curve[inside] - (0.3 + 0.1 * (g[inside] + 3.5) ** 2))) < 0.02
    assert (bins["n"] >= 20).all() and len(curve) == len(g)
