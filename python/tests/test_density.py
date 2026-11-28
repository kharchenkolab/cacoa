"""The density map: the scale scan against R's scanDensityScales() on the sim fixture with R's kernel strengths and probe
summaries and the core's draws from the same seed (tests/data/sim_density/scan.json, written by env/dump_density.R): per cell and
scale the pooled p, the FDR and the effect, the scan's p, q and best scale, the chosen scale, its test and the group tests; the
moderated-variance prior's pieces on synthetic data; a planted density change found on a synthetic graph."""
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

from cacoa import build_design
from cacoa.density import density_map, fit_f_prior, scan_density_scales, trigamma_inverse
from cacoa.graph import laplacian

PHASE0 = os.environ.get("CACOA_PHASE0")
DATA = Path(__file__).parent / "data" / "sim_density"


def test_trigamma_inverse_inverts_trigamma():
    from scipy.special import polygamma
    for y in [0.01, 0.5, 2.0, 50.0]:
        x = trigamma_inverse(y); assert abs(polygamma(1, x) - y) < 1e-7 * y


def test_f_prior_recovers_the_prior_df():
    rng = np.random.default_rng(1); d0, d1, s0 = 8.0, 10.0, 0.5
    v = s0 * rng.chisquare(d1, 5000) / d1 / (rng.chisquare(d0, 5000) / d0)   # s0 F(d1, d0)
    pr = fit_f_prior(v, d1)
    assert 5 < pr["df"] < 12 and abs(np.median(pr["var"]) / s0 - 1) < 0.15
    pr2 = fit_f_prior(v, d1, covariate=rng.normal(size=5000), d0_max=4)
    assert pr2["df"] == 4


def synthetic_graph(seed=2, n_cells=1200, n_s=12):
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n_s)]; meta = pd.DataFrame({"treatment": ["control"] * (n_s // 2) + ["treated"] * (n_s // 2)}, index=samples)
    spc = np.array(samples)[rng.integers(0, n_s, n_cells)]
    xy = rng.normal(size=(n_cells, 2)); treated = np.isin(spc, samples[n_s // 2:]); far = treated & (np.arange(n_cells) % 3 == 0); xy[far] += [3, 0]
    from scipy.spatial import cKDTree
    _, idx = cKDTree(xy).query(xy, k=11)
    rows = np.repeat(np.arange(n_cells), 10); cols = idx[:, 1:].ravel()
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_cells, n_cells)); A = ((A + A.T) > 0).astype(float)
    return A, spc, meta, xy[:, 0] > 2


def test_density_map_finds_a_planted_change():
    A, spc, meta, far = synthetic_graph()
    d = build_design(meta, "~ treatment", "treatment")
    r = density_map(A, spc, d, meta, scale=(0.05, 0.1), n_permutations=99, seed=3, groups=np.where(far, "far", "near"))
    q = r.cells["q"].to_numpy(); eff = r.cells["effect"].to_numpy()
    assert (q[far] < 0.1).mean() > 0.9 and np.nanmean(eff[far]) > 0
    assert r.scan.group_test[0].set_index("group").loc["far", "p.perm"] < 0.05
    assert r.scale_mode == "scan" and r.scan.P.shape == (A.shape[0], 2)


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_scan_equals_r():
    js = json.loads((DATA / "scan.json").read_text())
    fx = Path(PHASE0) / "fixtures" / "sim"
    with gzip.open(fx / "graph.mtx.gz", "rb") as f:
        A = sp.csc_matrix(scipy.io.mmread(f))
    cells = pd.read_csv(fx / "cells.csv"); meta = pd.read_csv(fx / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    assert list(cells["cell"]) == js["cells"]
    d = build_design(meta, js["formula"], js["test"]); samples = js["samples"]; assert list(d.F.index) == samples
    codes = np.array([samples.index(s) for s in cells["sample"].astype(str)])
    gl = laplacian(A)
    # the kernel strengths and probe summaries computed here equal R's (the probes come from the core's generator)
    from cacoa.graph import solve_kernel_beta
    for s, beta_r, self_r, off_r in zip(js["scales"], js["beta"], js["self"], js["off_size"]):
        sb = solve_kernel_beta(gl, round(float(s) * gl.n), n_vec=16)
        assert abs(sb["beta"] / beta_r - 1) < 1e-6, (s, sb["beta"], beta_r)
        assert np.allclose(sb["self"], np.asarray(self_r, dtype=float), rtol=1e-6, atol=1e-10) and np.allclose(sb["off_size"], np.asarray(off_r, dtype=float), rtol=1e-6, atol=1e-8), s
    sc = scan_density_scales(gl, A, codes, len(samples), d, meta, samples, js["scales"], beta=js["beta"], self_=[np.asarray(v, dtype=float) for v in js["self"]],
                             off_size=[np.asarray(v, dtype=float) for v in js["off_size"]], alpha=0.3, post="averaged", alternative="two-sided", n_permutations=js["n_permutations"],
                             seed=js["core_seed"], groups=cells["cell_type"].astype(str).to_numpy(), n_cores=4, perm_method=js["perm_method"], moderate_perm="trend", moderate_d0_max=4)
    for key in ["P", "Q", "E"]:
        a = getattr(sc, key); b = np.asarray(js[key], dtype=float)
        assert np.array_equal(np.isnan(a), np.isnan(b)), key
        assert np.allclose(a, b, rtol=1e-6, atol=1e-8, equal_nan=True), (key, np.nanmax(np.abs(a - b)))
    assert np.allclose(sc.p, np.asarray(js["p"], dtype=float), rtol=1e-6, atol=1e-8, equal_nan=True)
    assert np.allclose(sc.q, np.asarray(js["q"], dtype=float), rtol=1e-6, atol=1e-8, equal_nan=True)
    assert np.mean(sc.best == np.asarray(js["best"], dtype=int)) > 0.99
    assert abs(sc.auto["p"] - js["auto_p"]) < 1e-12 and sc.auto["n"] == js["auto_n"]
    for g, ref in zip(sc.group_test, js["group_test"]):
        rr = pd.DataFrame(ref); assert list(g["group"]) == list(rr["group"])
        assert np.allclose(g["p.perm"].to_numpy(dtype=float), rr["p.perm"].to_numpy(dtype=float), atol=1e-12, equal_nan=True)
        assert np.allclose(g["mean.stat"].to_numpy(dtype=float), rr["mean.stat"].to_numpy(dtype=float), rtol=1e-6, atol=1e-8, equal_nan=True)
