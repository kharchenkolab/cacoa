"""The covariate screen, the variance partition and the sensitivity analysis: R2 of the screen equal to the R package's on the
phase-0 fixtures (CACOA_PHASE0 set; the permutation p-values come from other draws), and the functions run end to end on
the shipped cohort."""
import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

anndata = pytest.importorskip("anndata")
from cacoa import tl  # noqa: E402

PHASE0 = os.environ.get("CACOA_PHASE0")


def fixture_adata(root, name):
    fx = root / "fixtures" / name
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = scipy.io.mmread(f).tocsr()
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv", index_col=0)
    samples = pd.read_csv(fx / "samples.csv", index_col=0); samples.index = samples.index.astype(str)
    obs = pd.DataFrame({"sample": cells["sample"].astype(str).to_numpy(), "cell_type": cells["cell_type"].astype(str).to_numpy()}, index=cells.index.astype(str))
    return anndata.AnnData(X=sp.csr_matrix(counts.T), obs=obs, var=pd.DataFrame(index=genes)), samples


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
@pytest.mark.parametrize("fixture,model", [("sim", "base"), ("pf", "base")])
def test_screen_matches_the_reference(fixture, model):
    root = Path(PHASE0); ref = root / "reference" / "cbe" / f"{fixture}__{model}"
    sc = pd.read_csv(ref / "screen__scalars.csv"); covs = sc.loc[sc["path"] == "covariates", "value"].iloc[0].strip().split(";")
    with gzip.open(ref / "screen__table.csv.gz", "rt") as f:
        R = pd.read_csv(f)
    ad, meta = fixture_adata(root, fixture)
    s = tl.screen_covariates(ad, covariates=[c.strip() for c in covs], sample_meta=meta, n_permutations=19, seed=1)
    j = s.table.set_index(["celltype", "covariate", "mode"]).join(R.set_index(["celltype", "covariate", "mode"]), rsuffix="_R", how="inner")
    assert len(j) == len(R) == len(s.table)
    for a, b in (("R2", "R2_R"), ("R2_adj", "R2.adj"), ("R2_partial", "R2.partial"), ("F", "F_R"), ("F_disp", "F.disp")):
        x, y = j[a].to_numpy(dtype=float), j[b].to_numpy(dtype=float); ok = np.isfinite(y)
        assert np.array_equal(np.isfinite(x), ok) and np.allclose(x[ok], y[ok], rtol=1e-8, atol=1e-10), a
    assert (j["fallback"] == j["fallback_R"]).all()


def test_screen_partition_sensitivity_and_diagnostics_run():
    import matplotlib
    matplotlib.use("Agg")
    from cacoa import pl
    from cacoa.datasets import sim_cohort
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    s = tl.screen_covariates(ad, sample_meta=meta, test="treatment", n_permutations=19, seed=1, min_cells_per_sample=3)
    assert {"all cell types", "composition"} <= set(s.table["celltype"]) and set(s.global_["covariate"]) == {"treatment", "age"}
    pl.covariate_screen(s, show=False); pl.covariate_summary(s, show=False)
    vp = tl.variance_partition(ad, ["treatment", "age"], sample_meta=meta, min_cells_per_sample=3)
    assert len(vp) and np.allclose(vp.sum(axis=1), 1)
    pl.variance_partition(vp, show=False)
    D = tl.sample_space(ad, "expression", sample_meta=meta, min_cells_per_sample=3); Dr = tl.sample_space(ad, "expression", sample_meta=meta, min_cells_per_sample=3, adjust_for=["treatment"])
    assert D.shape == (20, 20) and Dr.shape == (20, 20) and np.allclose(np.diag(Dr), 0)
    pl.sample_map(D, meta, "treatment", n_permutations=19, show=False); pl.sample_map(Dr, meta, "age", adjusted=["treatment"], n_permutations=19, show=False)
    comp = tl.composition(ad, "~ treatment", "treatment", sample_meta=meta, n_randomizations=99, seed=1)
    d = comp.sample_diagnostics(); assert len(d) == 20 * 9 and np.isfinite(d["residual"]).all()
    pl.fit_diagnostics(comp, meta, show=False); pl.composition_samples(comp, show=False); pl.predicted_composition(comp, show=False); pl.contrast_tree(comp, show=False)
    pl.design_associations(meta, test="treatment", show=False); pl.design_balance(meta, "treatment", show=False)
    sens = tl.check_composition_sensitivity(ad, "~ treatment", "treatment", meta, formulas={"current": "~ treatment", "plus age": "~ treatment + age"}, n_permutations=19, current=comp)
    assert set(sens.table["model"]) == {"current", "plus age"} and len(sens.summary) == 9
    pl.sensitivity(sens, show=False)
    sens2 = tl.check_sensitivity(ad, "~ treatment", "treatment", meta, formulas={"current": "~ treatment", "plus age": "~ treatment + age"}, n_permutations=19,
                                 min_samp_per_level=2, min_cells_per_sample=3)
    assert len(sens2.summary) > 0; pl.sensitivity(sens2, show=False)
    alt = sens2.table[sens2.table["model"] == "plus age"]; assert alt["loo_min"].notna().any()   # jackknife=True (default): every model
    sens3 = tl.check_sensitivity(ad, "~ treatment", "treatment", meta, formulas={"current": "~ treatment", "plus age": "~ treatment + age"}, n_permutations=19,
                                 min_samp_per_level=2, min_cells_per_sample=3, jackknife=False)
    t3 = sens3.table; assert t3.loc[t3["model"] == "plus age", "loo_min"].isna().all() and t3.loc[t3["model"] == "current", "loo_min"].notna().any()


def test_screen_p_does_not_depend_on_the_sample_order_and_equals_r():
    from cacoa.screen import screen_covariates
    n = 12; s = [f"s{i}" for i in range(1, n + 1)]   # s1, s2, ..., s12: their text order differs from the sample table's
    i = np.arange(1, n + 1)[:, None]; j = np.arange(1, 21)[None, :]
    Y = np.sin(i * j) + 0.8 * (i % 2) * np.cos(j)   # no random numbers: the same matrix in R
    D = pd.DataFrame(np.sqrt(((Y[:, None] - Y[None]) ** 2).sum(-1)), index=s, columns=s)
    meta = pd.DataFrame({"g": ["a", "b"] * 6, "x": np.cos(np.arange(1, n + 1))}, index=s)
    o = sorted(s)
    r1 = screen_covariates({"m": D}, meta, mode="both", dist="l2", n_permutations=99, seed=1)
    r2 = screen_covariates({"m": D.loc[o, o]}, meta, mode="both", dist="l2", n_permutations=99, seed=1)
    assert np.array_equal(r1.table["p"].to_numpy(), r2.table["p"].to_numpy())
    assert np.allclose(r1.table["p"].to_numpy(), [0.01, 0.45, 0.01, 0.30])   # as r/tests/testthat/test-covariate-screen.R
