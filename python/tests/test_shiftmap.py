"""The shift map: the scale scan against R's scanShiftScales() on the sim fixture with the same neighborhoods, the core's draws
and smoother (tests/data/sim_shiftmap/scan.json, written by env/dump_shiftmap.R): per cell and scale the pooled p, the FDR, the
effect and the standardized statistic, the scan's p, q and best scale, the chosen scale and its test, the group tests; and the
neighborhood builder's properties on the fixture graph."""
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
from cacoa.graph import Neighbourhoods, default_neighbourhood_size, diffusion_neighbourhood_lists, laplacian, solve_kernel_beta
from cacoa.shiftmap import choose_scan_scale, scan_shift_scales

PHASE0 = os.environ.get("CACOA_PHASE0")
DATA = Path(__file__).parent / "data" / "sim_shiftmap"


def sim_inputs():
    fx = Path(PHASE0) / "fixtures" / "sim"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = sp.csc_matrix(scipy.io.mmread(f))
    with gzip.open(fx / "graph.mtx.gz", "rb") as f:
        A = sp.csc_matrix(scipy.io.mmread(f))
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv")
    meta = pd.read_csv(fx / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    return counts, A, genes, cells, meta


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_scan_equals_r_on_the_same_neighbourhoods():
    js = json.loads((DATA / "scan.json").read_text())
    counts, A, genes, cells, meta = sim_inputs()
    assert list(cells["cell"]) == js["cells"]
    det = np.asarray((counts > 0).mean(axis=1)).ravel(); o = np.argsort(-det, kind="stable"); gi = o[det[o] >= 0.01]
    assert [genes[i] for i in gi] == js["genes"]
    d = build_design(meta, js["formula"], js["test"]); samples = js["samples"]; assert list(d.F.index) == samples
    codes = np.array([samples.index(s) for s in cells["sample"].astype(str)])
    gl = laplacian(A)
    nbs = [Neighbourhoods(units={int(c): np.asarray(u, dtype=np.int32) for c, u in zip(nb["centres"], nb["units"])}, centres=np.asarray(nb["centres"], dtype=int), beta=float(nb["beta"]),
                          size=np.asarray(nb["size"], dtype=float), cover=np.zeros(gl.n, dtype=int), scale=float(s)) for nb, s in zip(js["neighbourhoods"], js["scales"])]
    # the neighborhoods built here from the same seed are R's (the core's generator draws the center order and the probes)
    for nb, s, beta_r in zip(nbs, js["scales"], js["beta"]):
        own = diffusion_neighbourhood_lists(gl, float(s), cover=2, seed=js["seed"], beta=beta_r, min_size=js["k"])
        assert list(own.centres) == list(nb.centres), s
        assert all(np.array_equal(own.units[c], nb.units[c]) for c in nb.centres), s
        sb = solve_kernel_beta(gl, round(float(s) * gl.n), n_vec=16)
        assert abs(sb["beta"] / beta_r - 1) < 1e-6, (s, sb["beta"], beta_r)
    lib = np.asarray(counts.sum(axis=0)).ravel()
    sc = scan_shift_scales(counts[gi], codes, gl, A, d, meta, samples, lib, js["scales"], beta=js["beta"], min_size=js["k"], neighbourhoods=nbs, n_permutations=js["n_permutations"],
                           seed=js["core_seed"], groups=cells["cell_type"].astype(str).to_numpy(), n_cores=4)
    for key in ["P", "Q", "E", "Z"]:
        a = getattr(sc, key); b = np.asarray(js[key], dtype=float)
        assert np.array_equal(np.isnan(a), np.isnan(b)), key
        tol = 1e-8 if key in ("E", "Z") else 1e-12
        assert np.allclose(a, b, rtol=tol, atol=tol, equal_nan=True), (key, np.nanmax(np.abs(a - b)))
    assert np.allclose(sc.p, np.asarray(js["p"], dtype=float), rtol=0, atol=1e-12, equal_nan=True)
    assert np.allclose(sc.q, np.asarray(js["q"], dtype=float), rtol=0, atol=1e-12, equal_nan=True)
    assert np.array_equal(sc.best, np.asarray(js["best"], dtype=int))
    assert choose_scan_scale(sc.Q, sc.p, sc.best) == js["chosen"] - 1
    assert abs(sc.auto["p"] - js["auto_p"]) < 1e-12 and sc.auto["n"] == js["auto_n"]
    if np.asarray(js["n_all"]).size:
        assert np.array_equal(sc.n_all, np.asarray(js["n_all"], dtype=int))
    for g, ref in zip(sc.group_test, js["group_test"]):
        if ref is None:
            assert g is None; continue
        rr = pd.DataFrame(ref); assert list(g["group"]) == list(rr["group"])
        assert np.allclose(g["p.perm"].to_numpy(dtype=float), rr["p.perm"].to_numpy(dtype=float), atol=1e-12, equal_nan=True)
        assert np.allclose(g["mean.z"].to_numpy(dtype=float), rr["mean.z"].to_numpy(dtype=float), rtol=1e-8, atol=1e-10, equal_nan=True)


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_neighbourhoods_cover_the_cells_at_the_scale():
    _, A, _, cells, meta = sim_inputs()
    gl = laplacian(A); N = gl.n; k = default_neighbourhood_size(N, meta.shape[0])
    sb = solve_kernel_beta(gl, round(0.03 * N), n_vec=16)
    assert 0.5 < np.median(sb["size"]) / (0.03 * N) < 2.0
    nb = diffusion_neighbourhood_lists(gl, 0.03, seed=1, beta=sb["beta"], min_size=k)
    sizes = np.array([len(u) for u in nb.units.values()])
    assert sizes.min() >= k and np.median(sizes) <= 2 * max(0.03 * N, k) + 1
    assert (nb.cover >= 1).mean() > 0.95 and np.median(nb.cover) == 2 and nb.cover.max() <= 8   # R on this graph: median 2, max 5-6
    assert all(c in set(nb.units[c]) for c in nb.centres)


def test_shift_map_auto_scale_on_synthetic_counts():
    """The whole map path (kernel strengths, neighborhoods, the scan, the automatic scale) on Poisson counts over a kNN graph."""
    from cacoa.shiftmap import shift_map
    rng = np.random.default_rng(4)
    n_cells, n_s, n_genes = 900, 10, 120
    samples = [f"S{i:02d}" for i in range(n_s)]; meta = pd.DataFrame({"treatment": ["control"] * 5 + ["treated"] * 5}, index=samples)
    spc = np.array(samples)[rng.integers(0, n_s, n_cells)]
    xy = rng.normal(size=(n_cells, 2)); region = xy[:, 0] > 0.5
    base = np.exp(rng.normal(-0.5, 1, n_genes)); mu = np.tile(base, (n_cells, 1))
    treated = np.isin(spc, samples[5:]); mu[np.ix_(treated & region, np.arange(n_genes // 4))] *= 3
    counts = sp.csc_matrix(rng.poisson(mu).T)   # genes x cells
    from scipy.spatial import cKDTree
    _, idx = cKDTree(xy).query(xy, k=11)
    rows = np.repeat(np.arange(n_cells), 10); cols = idx[:, 1:].ravel()
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_cells, n_cells)); A = ((A + A.T) > 0).astype(float)
    d = build_design(meta, "~ treatment", "treatment")
    r = shift_map(counts, [f"g{i}" for i in range(n_genes)], spc, d, meta, A, scale="auto", auto_scales=(0.05, 0.1), n_permutations=99, seed=2)
    assert r.scale_mode == "auto" and r.scale in (0.05, 0.1) and r.cells.shape[0] == n_cells
    q = r.cells["q"].to_numpy()
    assert np.nanmean(q[region] < 0.1) > np.nanmean(q[~region] < 0.1)
