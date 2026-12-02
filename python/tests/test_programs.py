"""Gene programs: the kernel's per-gene export equals the per-cell-type fit (`gsd_gene_fit()`, itself equal to R's) on the sim
fixture, and a planted program on synthetic counts over a graph is recovered (its genes in one program, scored in its region)."""
import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

from cacoa import build_design
from cacoa.programs import gene_programs, k_medoids
from cacoa.shiftmap import cluster_free_shifts, shift_map

PHASE0 = os.environ.get("CACOA_PHASE0")


def test_k_medoids_separates_two_blocks():
    rng = np.random.default_rng(0); X = np.vstack([rng.normal(0, 1, (20, 5)), rng.normal(6, 1, (20, 5))])
    D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(axis=2))
    lab = k_medoids(D, 2, seed=1)
    assert len(set(lab[:20])) == 1 and len(set(lab[20:])) == 1 and lab[0] != lab[20]


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_kernel_gene_export_equals_the_per_type_fit():
    from cacoa import _core
    from cacoa.gsd import gsd_gene_fit
    from cacoa.noise import fit_noise_curves, poisson_table
    fx = Path(PHASE0) / "fixtures" / "sim"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = sp.csc_matrix(scipy.io.mmread(f))
    cells = pd.read_csv(fx / "cells.csv"); meta = pd.read_csv(fx / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    d = build_design(meta, "~ treatment + age", "treatment"); samples = list(d.F.index)
    codes = np.array([samples.index(s) for s in cells["sample"].astype(str)])
    types = sorted(cells["cell_type"].unique()); tcode = np.array([types.index(t) for t in cells["cell_type"]])
    units = [np.flatnonzero(tcode == k).astype(np.int32) for k in range(len(types))]
    nn = [np.zeros(0, dtype=np.int32)] * counts.shape[1]
    for u in units:
        nn[u[0]] = u
    lib = np.asarray(counts.sum(axis=0)).ravel()
    r = cluster_free_shifts(counts, codes, nn, d, meta, lib, samples, centres=np.array([u[0] for u in units]), post="averaged", n_permutations=19, seed=3, min_n_obs_per_samp=5,
                            min_samp_per_level=2, keep_genes=True, max_enumerate=0)
    assert r.genes is not None and len(r.genes.units) > 0
    # the same quantities from the unit profiles and the per-type fit (the design restricted to the present samples)
    t = poisson_table(); nc = r.noise_curves
    opts = dict(scale=nc.scale, dist=2, noise=True, tau=True, correct=False, unit_detection=0.05, mu_grid=np.ascontiguousarray(nc.mu_grid), phi=np.ascontiguousarray(nc.phi), tau2=np.ascontiguousarray(nc.tau2),
                lam_grid=np.ascontiguousarray(t["lam_grid"]), s_grid=np.ascontiguousarray(t["s_grid"]), V1=np.asfortranarray(t["V1"]))
    cm = sp.csc_matrix(counts)
    prof = _core.cf_unit_profiles(np.ascontiguousarray(cm.data, dtype=float), np.ascontiguousarray(cm.indices, dtype=np.int32), np.ascontiguousarray(cm.indptr, dtype=np.int32), cm.shape[0], cm.shape[1],
                                  np.ascontiguousarray(codes, dtype=np.int32), [np.ascontiguousarray(u) for u in units], np.ascontiguousarray(lib), len(samples), 5,
                                  np.asfortranarray(np.array([[0, 1]], dtype=np.int32)), opts)
    Fd = d.F.loc[samples].to_numpy(dtype=float); cF = d.contrast.reindex(d.F.columns).fillna(0.0).to_numpy(dtype=float)
    checked = 0
    for k, u in enumerate(units):
        sub = r.genes.units[r.genes.units["unit"] == u[0]]
        if sub.empty:
            continue
        pr = prof[k]; pres = np.asarray(pr["present"]); x = np.asarray(pr["x"])[:, pres]; v = np.asarray(pr["v"])[:, pres]; t2 = np.asarray(pr["tau2"], dtype=float)
        f = gsd_gene_fit(x, v, t2, Fd[pres], cF, 3.0)
        g = np.asarray(pr["genes"]); idx = {gg: i for i, gg in enumerate(g)}
        sel = np.array([idx[gg] for gg in sub["gene"]])
        assert np.allclose(sub["beta"].to_numpy(), f["beta"][sel], rtol=1e-8, atol=1e-10), types[k]
        assert np.allclose(sub["se"].to_numpy(), f["se"][sel], rtol=1e-8, atol=1e-10), types[k]
        checked += 1
    assert checked >= 5


def test_planted_program_is_recovered():
    rng = np.random.default_rng(4)
    n_cells, n_s, n_genes = 900, 10, 120
    samples = [f"S{i:02d}" for i in range(n_s)]; meta = pd.DataFrame({"treatment": ["control"] * 5 + ["treated"] * 5}, index=samples)
    spc = np.array(samples)[rng.integers(0, n_s, n_cells)]
    xy = rng.normal(size=(n_cells, 2)); region = xy[:, 0] > 0.5
    base = np.exp(rng.normal(-0.5, 1, n_genes)); mu = np.tile(base, (n_cells, 1))
    treated = np.isin(spc, samples[5:]); planted = np.arange(n_genes // 4)
    mu[np.ix_(treated & region, planted)] *= 3
    counts = sp.csc_matrix(rng.poisson(mu).T)
    from scipy.spatial import cKDTree
    _, idx = cKDTree(xy).query(xy, k=11)
    rows = np.repeat(np.arange(n_cells), 10); cols = idx[:, 1:].ravel()
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_cells, n_cells)); A = ((A + A.T) > 0).astype(float)
    d = build_design(meta, "~ treatment", "treatment"); genes = [f"g{i}" for i in range(n_genes)]
    sm = shift_map(counts, genes, spc, d, meta, A, scale=0.1, n_permutations=49, seed=2, keep_genes=True)
    assert sm.genes is not None and sm.genes.beta.shape == (n_cells, n_genes)
    pr = gene_programs(sm.genes, genes, n_programs=2, min_cell_frac=0.05, seed=1)
    best = max(pr.programs, key=lambda p: len(set(pr.programs[p]) & set(genes[i] for i in planted)))
    found = set(pr.programs[best]); plant = set(genes[i] for i in planted)
    assert len(found & plant) / len(plant) > 0.8 and len(found - plant) / max(len(found), 1) < 0.3
    sc = pr.scores[best].to_numpy(); fin = np.isfinite(sc)   # log10 changes diluted over the neighborhoods: the region scores clearly higher
    assert np.nanmean(sc[region & fin]) > 0.03 and np.nanmean(sc[region & fin]) > 3 * max(np.nanmean(sc[~region & fin]), 1e-6)
    # the gene names travel with the evidence; z_clip caps the z-scores behind the loadings and the mean |z|
    assert sm.genes.genes == genes
    pr2 = gene_programs(sm.genes, n_programs=2, min_cell_frac=0.05, seed=1)
    assert pr2.programs == pr.programs and (pr2.genes["mean_abs_z"] <= 5.0 + 1e-12).all()
    pr3 = gene_programs(sm.genes, n_programs=2, min_cell_frac=0.05, seed=1, z_clip=1.0)
    assert pr3.programs == pr.programs and (pr3.genes["mean_abs_z"] <= 1.0 + 1e-12).all()
    # k: the smallest neighborhood (R: k.floor); a larger floor gives neighborhoods at least that size
    from cacoa.graph import default_neighbourhood_size
    assert sm.settings["min_size"] == default_neighbourhood_size(n_cells, n_s)
    sm_k = shift_map(counts, genes, spc, d, meta, A, scale=0.1, n_permutations=19, seed=2, k=150)
    assert sm_k.settings["min_size"] == 150


def _planted_data(seed=4, n_cells=900, n_s=10, n_genes=120):
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n_s)]; meta = pd.DataFrame({"treatment": ["control"] * (n_s // 2) + ["treated"] * (n_s // 2)}, index=samples)
    spc = np.array(samples)[rng.integers(0, n_s, n_cells)]
    xy = rng.normal(size=(n_cells, 2)); region = xy[:, 0] > 0.5
    base = np.exp(rng.normal(-0.5, 1, n_genes)); mu = np.tile(base, (n_cells, 1))
    treated = np.isin(spc, samples[n_s // 2:]); planted = np.arange(n_genes // 4)
    mu[np.ix_(treated & region, planted)] *= 3
    counts = sp.csc_matrix(rng.poisson(mu).T)
    from scipy.spatial import cKDTree
    _, idx = cKDTree(xy).query(xy, k=11)
    rows = np.repeat(np.arange(n_cells), 10); cols = idx[:, 1:].ravel()
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_cells, n_cells)); A = ((A + A.T) > 0).astype(float)
    return counts, [f"g{i}" for i in range(n_genes)], spc, meta, A, region, planted


def test_split_samples_balances_the_levels():
    from cacoa.programs import split_samples
    meta = pd.DataFrame({"treatment": ["a"] * 6 + ["b"] * 5}, index=[f"S{i}" for i in range(11)])
    d, t = split_samples(meta, "treatment", seed=3)
    assert set(d) | set(t) == set(meta.index) and not set(d) & set(t)
    assert abs(sum(meta.loc[d, "treatment"] == "a") - 3) <= 1 and abs(sum(meta.loc[d, "treatment"] == "b") - 2.5) <= 1
    assert split_samples(meta, "treatment: b vs a", seed=3)[0] == d


def test_split_samples_equal_r():
    """The split of the samples comes from the core's generator: the same seed gives R's splitSamples() halves (data/split/split_r.json,
    written in R), also with an odd count per level and levels whose byte order differs from a locale's (Y before x)."""
    import json
    from cacoa.programs import split_samples
    for c in json.load(open(os.path.join(os.path.dirname(__file__), "data", "split", "split_r.json"))):
        meta = pd.DataFrame({"group": c["group"]}, index=c["samples"])
        d, t = split_samples(meta, "group", seed=c["seed"])
        assert d == c["discovery"] and t == c["test"], c["seed"]


def test_split_test_finds_the_planted_program_and_calls_it_on_the_held_out_half():
    from cacoa.programs import split_test
    counts, genes, spc, meta, A, region, planted = _planted_data(seed=5, n_cells=1600, n_s=20)   # 5 vs 5 samples per half: 126 distinct relabelings
    st = split_test(counts, genes, spc, meta, "~ treatment", "treatment", A, cell_names=[f"c{i}" for i in range(counts.shape[1])], split_seed=2, scale=0.1, n_permutations=199, seed=1,
                    n_programs=2, min_cell_frac=0.05)
    assert len(st.discovery_samples) == 10 and len(st.test_samples) == 10 and not set(st.discovery_samples) & set(st.test_samples)
    plant = set(genes[i] for i in planted); best = max(st.programs.programs, key=lambda p: len(set(st.programs.programs[p]) & plant))
    assert len(set(st.programs.programs[best]) & plant) / len(plant) > 0.8
    tm = st.tests[best]; cells_t = np.array([int(c[1:]) for c in tm.cells.index]); q = tm.cells["q"].to_numpy(); fin = np.isfinite(q)
    assert set(tm.cells.index) == set(f"c{i}" for i in np.flatnonzero(np.isin(spc, st.test_samples)))   # the test half only
    inside = region[cells_t] & fin; outside = ~region[cells_t] & fin
    assert np.mean(q[inside] < 0.1) > 0.4 and np.mean(q[inside] < 0.1) > 3 * max(np.mean(q[outside] < 0.1), 0.02)   # the region is called, the rest is not
    assert st.summary.loc[best, "called"] > st.summary.drop(best)["called"].max() or st.summary.loc[best, "n_genes"] >= len(plant) * 0.8
    assert st.summary.loc[best, "n_genes"] == len(st.programs.programs[best])


def test_weighted_corr_matrix_form_equals_the_loop():
    from cacoa.programs import _weighted_corr, _weighted_corr_loop
    rng = np.random.default_rng(3); n, G = 400, 25
    B = rng.normal(size=(n, G)) * (rng.random((n, G)) < 0.6); W = rng.gamma(2, 1, size=(n, G)) * (rng.random((n, G)) < 0.7)
    W[:, 2] = 0; B[:, 4] = 1.0   # a gene without evidence and a constant gene: correlation 0 off the diagonal
    a = _weighted_corr_loop(B, W); b = _weighted_corr(B, W)
    assert np.allclose(a, b, atol=1e-12)
    assert np.all(np.delete(b[2], 2) == 0) and np.all(np.delete(b[4], 4) == 0)


def test_pam_equals_r_cluster_pam():
    """The Python PAM against R's cluster::pam(pamonce = 3) on four matrices (data/pam/pam_r.json, written in R): the same
    partition and the same objective."""
    import json, os
    from cacoa.programs import pam
    cases = json.load(open(os.path.join(os.path.dirname(__file__), "data", "pam", "pam_r.json")))
    for c in cases:
        D = np.array(c["D"], dtype=float); k = int(c["k"][0] if isinstance(c["k"], list) else c["k"])
        lab = pam(D, k); rl = np.array(c["clustering"]) - 1
        pairs = set(zip(lab.tolist(), rl.tolist())); assert len(pairs) == k, f"n={len(D)}: partitions differ"   # equal up to label names
        med = [int(np.flatnonzero(lab == g)[np.argmin(D[np.ix_(lab == g, lab == g)].sum(axis=1))]) for g in range(k)]
        obj = np.mean(np.min(D[:, med], axis=1)); r_obj = c["objective"][0] if isinstance(c["objective"], list) else c["objective"]
        assert abs(obj - r_obj) < 1e-9


def test_gene_programs_equal_r_on_the_same_evidence():
    """R's estimateGenePrograms(source = "shift.map") core (effectGenePrograms) and Python's gene_programs on the same per-cell
    effects and precisions (data/programs/programs_r.json, written in R): the same programs in the same order (by localization),
    the same localization and scores, for PAM and Ward."""
    import json, os
    import scipy.sparse as sp
    from cacoa.programs import gene_programs
    from cacoa.shiftmap import GeneEvidence
    f = json.load(open(os.path.join(os.path.dirname(__file__), "data", "programs", "programs_r.json")))
    ev = GeneEvidence(beta=sp.csr_matrix(np.array(f["beta"], dtype=float)), prec=sp.csr_matrix(np.array(f["prec"], dtype=float)), units=pd.DataFrame(), genes=f["genes"])
    for m in ("pam", "ward"):
        pr = gene_programs(ev, n_programs=3, method=m, min_cell_frac=0.0, z_min=2.0)
        lab = pr.genes.set_index("gene").loc[f["genes"], "program"].str[1:].astype(int).to_numpy()
        assert np.array_equal(lab, np.array(f[m]["clusters"])), m
        assert np.allclose(list(pr.settings["localization"].values()), f[m]["localization"], atol=1e-4), m
        assert np.allclose(pr.scores.to_numpy(), np.array(f[m]["scores"], dtype=float), atol=1e-8, equal_nan=True), m


def test_top_genes_and_the_score_panels_cover_every_program():
    """`GenePrograms.top_genes()` lists each program's genes by their correlation with its score (R's sim.scores order), and
    `pl.program_scores()` draws every program by default, in rows of `ncols`."""
    import json, os
    import matplotlib
    matplotlib.use("Agg")
    import anndata
    from cacoa import pl
    from cacoa.shiftmap import GeneEvidence
    f = json.load(open(os.path.join(os.path.dirname(__file__), "data", "programs", "programs_r.json")))
    ev = GeneEvidence(beta=sp.csr_matrix(np.array(f["beta"], dtype=float)), prec=sp.csr_matrix(np.array(f["prec"], dtype=float)), units=pd.DataFrame(), genes=f["genes"])
    pr = gene_programs(ev, n_programs=3, min_cell_frac=0.0, z_min=2.0)
    tg = pr.top_genes(n=2)
    assert list(tg.index) == list(pr.programs) and list(tg.n_genes) == [len(g) for g in pr.programs.values()]
    for p, genes in pr.programs.items():
        best = pr.loadings.loc[genes, p].sort_values(ascending=False).index[:2]
        assert tg.loc[p, "top_genes"] == ", ".join(best)
        assert tg.loc[p, "localization"] == pr.settings["localization"][p]
    n = pr.scores.shape[0]
    ad = anndata.AnnData(np.zeros((n, 1)), obs=pd.DataFrame(index=[str(i) for i in range(n)]))
    ad.obsm["X_umap"] = np.random.default_rng(1).normal(size=(n, 2)); pr.scores.index = ad.obs_names
    axs = pl.program_scores(ad, pr, ncols=2, show=False)
    assert axs.shape == (2, 2) and sum(a.axison for a in axs.ravel()) == 3
    assert pl.program_scores(ad, pr, n=1, show=False).shape == (1, 1)
