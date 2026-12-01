"""The shipped tutorial data set loads and carries what the tutorials use."""
import numpy as np
import pytest

from cacoa.datasets import sim_cohort


def test_sim_cohort_parts():
    p = sim_cohort(as_anndata=False)
    assert p["counts"].shape == (800, 1200) and len(p["genes"]) == 800 and len(p["cells"]) == 1200 and p["sample_meta"].shape[0] == 20
    assert p["graph"].shape == (1200, 1200) and (p["graph"] != p["graph"].T).nnz == 0 and p["graph"].nnz > 0
    assert set(p["cells"]["sample"]) == set(p["sample_meta"].index) and p["cells"]["cell_type"].nunique() == 9
    assert float(p["counts"].data.min()) >= 0 and np.allclose(p["counts"].data, np.round(p["counts"].data))


def test_sim_cohort_anndata():
    pytest.importorskip("anndata")
    ad = sim_cohort()
    assert ad.shape == (1200, 800) and "sample" in ad.obs and "cell_type" in ad.obs and "connectivities" in ad.obsp and ad.obsm["X_umap"].shape == (1200, 2)
    assert ad.uns["sample_meta"].shape[0] == 20 and {"treatment", "age"} <= set(ad.uns["sample_meta"].columns)


def test_load_example_data_from_a_local_copy(tmp_path):
    """The loader fetches from a file:// URL into the cache and reads the h5ad (the thinned pf when it has been built)."""
    import os
    from pathlib import Path
    pytest.importorskip("anndata")
    src = Path(os.environ.get("CACOA_TUTORIAL_DATA", "/scratch/users/peter.kharchenko/cacoa-dev/examples/tutorial_data"))
    if not (src / "pf_tutorial.h5ad").exists():
        pytest.skip("pf_tutorial.h5ad not built")
    from cacoa.datasets import load_example_data
    ad = load_example_data("pf", cache_dir=tmp_path, url=src.as_uri())
    assert (tmp_path / "pf_tutorial.h5ad").exists() and ad.n_obs > 10000 and ad.n_vars == 2000 and "connectivities" in ad.obsp and ad.uns["sample_meta"].shape[0] == 22
    ad2 = load_example_data("pf", cache_dir=tmp_path, url="file:///nowhere")   # cached: no download
    assert ad2.shape == ad.shape


def test_plots_and_tables_on_the_simulated_cohort():
    """The plotting module and the result tables run on the shipped cohort (no display)."""
    import matplotlib
    matplotlib.use("Agg")
    pytest.importorskip("anndata")
    from cacoa import pl, tl
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    comp = tl.composition(ad, "~ treatment + age", "treatment", sample_meta=meta, n_randomizations=99, seed=1)
    t = comp.table(); assert set(t.columns) == {"loading", "se", "stat", "p", "padj", "reference"} and len(t) == 9
    assert comp.reference and comp.null_loadings.shape == (9, comp.n_randomizations) and comp.loo.shape == (20, 9)
    assert np.allclose(comp.predicted[["baseline", "target"]].sum(), 1) and len(comp.tree) == 8 and comp.table("reference")["padj"].notna().all()
    for kw in ({}, {"center": "none", "order": "magnitude"}, {"interval": "model", "order": "pvalue"}):
        pl.composition(comp, show=False, **kw)
    pl.embedding(ad, "cell_type", show=False); pl.embedding(ad, np.random.default_rng(0).normal(size=ad.n_obs), show=False)
    gs = tl.expression_shifts(ad, "~ treatment + age", "treatment", sample_meta=meta, n_permutations=19, seed=1, influence=False, n_null=0)
    pl.expression_shifts(gs, show=False)
    sh = tl.expression_shifts(ad, "~ treatment + age", "treatment", sample_meta=meta, statistic="distance", n_permutations=19, seed=1, min_samp_per_level=2, min_cells_per_sample=3)
    pl.expression_shifts(sh, gsd=gs, show=False); pl.expression_shifts(sh, effect="var", show=False)
    pl.sample_influence(sh, meta, show=False); pl.shift_detail(sh, sh.wide["celltype"].iloc[0], meta, show=False)
    dm = tl.density_map(ad, "~ treatment + age", "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1)
    ax = pl.density_map(ad, dm, show=False); assert len(ax) == 3; pl.density_map(ad, dm, label_panels="all", show=False); assert len(pl.density_map(ad, dm, panels="z_adj", show=False)) == 1
    s = pl.map_summary(ad, dm); assert len(s) == 9 and (s["frac_significant"] <= 1).all()
    pl.map_summary_plot(ad, dm, show=False)
    sm = tl.shift_map(ad, "~ treatment + age", "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1)
    assert len(pl.shift_map(ad, sm, show=False)) == 3 and len(pl.shift_map(ad, sm, panels=("effect", "z_adj"), show=False)) == 2
    assert {"z_pooled", "z_adj"} <= set(sm.cells.columns) and {"z_pooled", "z_adj"} <= set(dm.cells.columns)
    with pytest.raises(ValueError, match="panels"):
        pl.shift_map(ad, sm, panels="pvalue", show=False)
    pl.map_summary_plot(ad, sm, show=False)
    rng = np.random.default_rng(1); xy = np.r_[rng.normal(0, 1, (10000, 2)), rng.normal(6, 1, (10000, 2))]; sig = np.arange(20000) < 10000
    lines = pl.significance_contours(xy, sig); assert len(lines) == 1 and np.all(lines[0][:, 0] < 4.5)   # one loop, around the first blob
