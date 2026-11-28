"""The per-cell-type gsd test against R's gsdShiftsPerCellType() on the sim fixture with the core's draws and smoother
(tests/data/sim_gsd/gsd.json, written by env/dump_gsd.R): noise curves, statistics, magnitudes, errors, per-gene z-scores,
influence and null magnitudes to 1e-8, p-values exactly."""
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
from cacoa.gsd import gsd_shifts_per_cell_type
from cacoa.pseudobulk import pseudobulk

PHASE0 = os.environ.get("CACOA_PHASE0")
DATA = Path(__file__).parent / "data" / "sim_gsd"


def sim_inputs():
    fx = Path(PHASE0) / "fixtures" / "sim"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = sp.csc_matrix(scipy.io.mmread(f))
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv")
    meta = pd.read_csv(fx / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    return counts, genes, cells, meta


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_gsd_equals_r():
    js = json.loads((DATA / "gsd.json").read_text())
    counts, genes, cells, meta = sim_inputs()
    pb = pseudobulk(counts, genes, cells["cell_type"], cells["sample"], samples=list(meta.index), min_cells_per_sample=5, min_gene_frac=0.01)
    assert pb.genes == js["genes_tested"]
    gi = np.array([genes.index(g) for g in pb.genes])
    spc = cells["sample"].astype(str).to_numpy(); order = np.lexsort((np.arange(len(spc)), pd.Categorical(spc, categories=list(meta.index)).codes))
    cm = counts[gi][:, order]; lib = np.asarray(counts.sum(axis=0)).ravel()[order]
    d = build_design(meta, js["formula"], js["test"])
    r = gsd_shifts_per_cell_type(cm, pb.genes, spc[order], cells["cell_type"].astype(str).to_numpy()[order], d, meta, lib, min_cells_per_sample=5, min_samp_per_level=2,
                                 neighbourhood_gene_frac=0.05, n_permutations=js["n_permutations"], seed=js["core_seed"], seed_null=js["core_seed_null"], n_null=js["n_null"])
    nc = js["noise_curves"]
    assert np.allclose(r.noise_curves.mu_grid, nc["mu_grid"]) and r.noise_curves.n_units == nc["n_units"]
    assert np.allclose(r.noise_curves.phi, nc["phi"], rtol=1e-8, atol=1e-12) and np.allclose(r.noise_curves.tau2, nc["tau2"], rtol=1e-8, atol=1e-12)
    ref = pd.DataFrame(js["results"]).set_index("celltype"); got = r.results.set_index("celltype")
    assert list(got.index) == list(ref.index)
    for col in ["estimate", "estimate.norm", "se.jk", "statistic", "n.eff", "se.jk.norm", "p.floor", "n.perm.distinct", "ci.low", "ci.high"]:
        a = got[col].to_numpy(dtype=float); b = ref[col].to_numpy(dtype=float)
        assert np.array_equal(np.isnan(a), np.isnan(b)), col
        assert np.allclose(a, b, rtol=1e-8, atol=1e-10, equal_nan=True), (col, np.column_stack([a, b]))
    for col in ["p", "padj", "p.fwer", "n", "n.perm", "n.genes"]:
        assert np.allclose(got[col].to_numpy(dtype=float), ref[col].to_numpy(dtype=float), rtol=0, atol=1e-12, equal_nan=True), col
    assert list(got["flags"]) == list(ref["flags"]) and list(got["scheme"]) == list(ref["scheme"])
    assert abs(r.global_p["p"].iloc[0] - js["global"][0]["p"]) < 1e-12
    for ct, rows in js["genes"].items():
        rr = pd.DataFrame(rows); g = r.genes[ct].head(len(rr))
        assert list(g["gene"]) == list(rr["gene"]), ct
        for col in ["beta", "se", "z"]:
            assert np.allclose(g[col].to_numpy(), rr[col].to_numpy(dtype=float), rtol=1e-8, atol=1e-10), (ct, col)
    inf = js["influence"]
    for key, name in [("shift", "shift"), ("shift_total", "shift.total")]:
        a = r.influence[name].loc[inf["samples"], inf["types"]].to_numpy(dtype=float); b = np.asarray(inf[key], dtype=float)
        assert np.array_equal(np.isnan(a), np.isnan(b)), key
        assert np.allclose(a, b, rtol=1e-8, atol=1e-10, equal_nan=True), key
    nm = js["null_magnitudes"]
    for key in ["total", "std"]:
        a = r.null_magnitudes[key][nm["types"]].to_numpy(dtype=float)[:3]; b = np.asarray(nm[key], dtype=float)
        assert np.allclose(a, b, rtol=1e-8, atol=1e-10, equal_nan=True), key
    assert set(r.skipped["celltype"]) == set(x["celltype"] for x in js["skipped"])


def test_gsd_finds_a_planted_shift_on_synthetic_counts():
    """Poisson counts of 3 cell types x 12 samples; a quarter of the genes shifted in type A of the treated samples."""
    rng = np.random.default_rng(3)
    samples = [f"S{i:02d}" for i in range(12)]; treated = np.array([0] * 6 + [1] * 6)
    meta = pd.DataFrame({"treatment": np.where(treated == 1, "treated", "control")}, index=samples)
    n_genes, cells_per = 300, 40
    base = np.exp(rng.normal(-1, 1, n_genes)); cols = []; spc = []; cg = []
    for s, t in zip(samples, treated):
        for ct in ["A", "B", "C"]:
            mu = base.copy()
            if ct == "A" and t == 1:
                mu[: n_genes // 4] *= 2.5
            cols.append(rng.poisson(mu[:, None] * np.ones((1, cells_per)))); spc += [s] * cells_per; cg += [ct] * cells_per
    counts = sp.csc_matrix(np.hstack(cols)); genes = [f"g{i}" for i in range(n_genes)]
    d = build_design(meta, "~ treatment", "treatment")
    r = gsd_shifts_per_cell_type(counts, genes, np.array(spc), np.array(cg), d, meta, np.asarray(counts.sum(axis=0)).ravel(), n_permutations=199, seed=5, n_null=10)
    w = r.results.set_index("celltype")
    assert w.loc["A", "p"] < 0.02 and w.loc["A", "estimate"] > 5 * max(w.loc["B", "estimate"], w.loc["C", "estimate"], 1e-9)
    assert r.genes["A"]["gene"].iloc[0] in set(genes[: n_genes // 4])
    assert r.influence["shift"].shape == (12, 3) and r.null_magnitudes["total"].shape == (10, 3)
