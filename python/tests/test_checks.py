"""Argument checks (unknown choices raise, as R's match.arg()), warnings for ignored arguments, the "not testable" sensitivity
verdict, seed=None drawing a seed, and the warning for genes missing from the data."""
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

pytest.importorskip("anndata")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
from cacoa import pl, tl  # noqa: E402
from cacoa.composition import draw_permutations  # noqa: E402
from cacoa.datasets import sim_cohort  # noqa: E402
from cacoa.pseudobulk import pseudobulk  # noqa: E402
from cacoa.sensitivity import _summary  # noqa: E402


@pytest.fixture(scope="module")
def cohort():
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    comp = tl.composition(ad, "~ treatment", "treatment", sample_meta=meta, n_randomizations=49, seed=1)
    sh = tl.expression_shifts(ad, "~ treatment", "treatment", sample_meta=meta, statistic="distance", n_permutations=19, seed=1, min_cells_per_sample=3)
    gs = tl.expression_shifts(ad, "~ treatment", "treatment", sample_meta=meta, n_permutations=19, seed=1)
    return ad, meta, comp, sh, gs


def test_unknown_choices_raise(cohort):
    ad, meta, comp, sh, gs = cohort
    with pytest.raises(ValueError, match="interval must be one of"):
        pl.composition(comp, interval="ci", show=False)
    pl.composition(comp, interval="none", show=False)
    with pytest.raises(ValueError, match="order must be one of"):
        pl.expression_shifts(sh, gsd=gs, order="pvalue", show=False)
    with pytest.raises(ValueError, match="effect_scale must be one of"):
        tl.density_map(ad, "~ treatment", "treatment", sample_meta=meta, scale=[0.1, 0.2], effect_scale="largest", n_permutations=9, seed=1)
    screen = tl.screen_covariates(ad, covariates=["age"], sample_meta=meta, n_permutations=9, seed=1, min_cells_per_sample=3)
    with pytest.raises(ValueError, match="location"):
        pl.covariate_screen(screen, effect="dispersion", value="R2", show=False)
    pl.contrast_tree(comp, alpha=0.2, show=False)


def test_ignored_arguments_warn(cohort):
    ad, meta, comp, sh, gs = cohort
    with pytest.warns(UserWarning, match="ignored for a gsd result alone"):
        pl.expression_shifts(gs, show_null=False, show=False)
    import matplotlib.pyplot as plt
    _, ax = plt.subplots()
    with pytest.warns(UserWarning, match="gene margin is not drawn"):
        pl.expression_shifts(sh, gsd=gs, show_genes=True, ax=ax, show=False)


def test_not_testable_verdict():
    tab = pd.DataFrame({"celltype": ["A", "A", "B", "B"], "model": ["current", "alt"] * 2, "estimate": [0.2, 0.25, 0.1, 0.1],
                        "estimate_norm": [0.2, 0.25, 0.1, 0.1], "p": [0.01, 0.02, np.nan, 0.3], "padj": [0.02, 0.03, np.nan, 0.3]})
    s = _summary(tab, None, None, untestable={"B"}).set_index("celltype")
    assert s.loc["B", "verdict_magnitude"].startswith("not testable") and s.loc["B", "verdict_significance"] == "not testable"
    assert not s.loc["A", "verdict"].startswith("not testable")


def test_seed_none_draws_a_seed():
    a = draw_permutations(30, 50, seed=None); b = draw_permutations(30, 50, seed=None)
    assert not np.array_equal(a, b)
    assert np.array_equal(draw_permutations(30, 50, seed=7), draw_permutations(30, 50, seed=7))


def test_pseudobulk_warns_on_missing_genes():
    rng = np.random.default_rng(1); n = 60
    counts = sp.csc_matrix(rng.poisson(2, size=(5, n)).astype(float)); genes = [f"g{i}" for i in range(5)]
    ct = pd.Series(["T"] * n); spc = pd.Series([f"s{i % 4}" for i in range(n)])
    with pytest.warns(UserWarning, match="not in the data"):
        pb = pseudobulk(counts, genes, ct, spc, min_cells_per_sample=3, genes=["g0", "g1", "zz"])
    assert "zz" in pb.genes


def test_shift_genes_and_metadata_separation(cohort):
    ad, meta, comp, sh, gs = cohort
    ax = pl.shift_genes(gs, cell_types=list(gs.genes)[:3], show=False); assert len(ax.get_xticklabels()) == 3
    screen = tl.screen_covariates(ad, covariates=["treatment", "age"], sample_meta=meta, n_permutations=19, seed=1, min_cells_per_sample=3)
    ax = pl.metadata_separation(screen, show=False); assert len(ax.patches) == 2
    with pytest.raises(ValueError, match="mode must be one of"):
        pl.metadata_separation(screen, mode="both", show=False)


def test_gene_programs_reuse_a_shift_map(cohort):
    ad, meta, comp, sh, gs = cohort
    sm = tl.shift_map(ad, "~ treatment", "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1, keep_genes=True)
    p1, sm1 = tl.gene_programs(ad, "~ treatment", "treatment", sample_meta=meta, shift_map=sm, n_programs=2, z_min=1.0, min_cell_frac=0.01)
    p2, _ = tl.gene_programs(ad, "~ treatment", "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1, n_programs=2, z_min=1.0, min_cell_frac=0.01)
    assert sm1 is sm and p1.programs == p2.programs
    with pytest.raises(ValueError, match="keep_genes"):
        tl.gene_programs(ad, "~ treatment", "treatment", sample_meta=meta, shift_map=tl.shift_map(ad, "~ treatment", "treatment", sample_meta=meta, scale=0.1, n_permutations=9))


def test_sample_map_takes_the_distance_kind(cohort):
    ad, meta, comp, sh, gs = cohort
    D = tl.sample_space(ad, "expression", sample_meta=meta, min_cells_per_sample=3); Dc = tl.sample_space(ad, "composition", sample_meta=meta)
    assert D.attrs["dist"] == "cor" and Dc.attrs["dist"] == "l2"
    Dr = tl.sample_space(ad, "expression", sample_meta=meta, min_cells_per_sample=3, adjust_for=["treatment"]); assert Dr.attrs["dist"] == "cor"
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)   # no edgecolor warning for the unfilled marker
        ax = pl.sample_map(D, meta, color_by="treatment", shape_by="treatment", n_permutations=9, show=False)
    a = ax.texts[0].get_text(); b = pl.sample_map(D, meta, color_by="treatment", dist="cor", n_permutations=9, show=False).texts[0].get_text()
    assert a == b
    with pytest.raises(ValueError, match="dist must be one of"):
        pl.sample_map(D, meta, color_by="treatment", dist="euclid", show=False)


def test_composition_samples_numeric_test(cohort):
    ad, meta, comp, sh, gs = cohort
    c = tl.composition(ad, "~ age", "age", sample_meta=meta, n_randomizations=19, seed=1)
    axs = pl.composition_samples(c, n_top=4, show=False)
    vis = [a for a in axs.ravel() if a.get_visible()]
    assert len(vis) == 4 and "per unit" in vis[0].get_title(loc="left")
    xs = np.concatenate([c.get_offsets()[:, 0] for c in vis[0].collections if len(c.get_offsets())])
    assert np.allclose(sorted(xs), sorted(meta["age"].astype(float)))   # one point per sample at its age


def test_model_reports_range_and_grouping_notes():
    from cacoa.model import set_model
    meta = pd.DataFrame({"dx": ["C"] * 6 + ["D"] * 6, "age": [20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 42],
                         "site": ["a", "b"] * 6}, index=[f"s{i}" for i in range(12)])
    m = set_model(meta, "~ dx + age", "dx")
    w = [msg for sev, msg in m.issues if sev == "warning" and "the range of" in msg]   # as R: the first level with the largest share
    assert len(w) == 1 and "5 of 6 'C' samples have 'age' below the range of 'D' (42-70)" in w[0]
    g = set_model(meta, "~ dx + age + (1 | site)", "dx")
    assert any("continuous covariate(s) age with grouping variable(s) site" in msg for _, msg in g.issues)
    assert not any("grouping variable" in msg for _, msg in m.issues)


def test_sample_space_one_cell_type(cohort):
    ad, meta, comp, sh, gs = cohort
    from cacoa.anndata import sample_distances
    ct = sorted(ad.obs["cell_type"].unique())[0]
    D1 = tl.sample_space(ad, "expression", sample_meta=meta, min_cells_per_sample=3, cell_types=ct)
    Dl = sample_distances(ad, min_cells_per_sample=3)[ct]
    assert np.allclose(D1.loc[Dl.index, Dl.index].to_numpy(), Dl.to_numpy(), atol=1e-12) and D1.attrs["dist"] == "cor"
    with pytest.raises(ValueError, match="no sample distances"):
        tl.sample_space(ad, "expression", sample_meta=meta, cell_types="none.such")
    with pytest.raises(ValueError, match="expression space only"):
        tl.sample_space(ad, "composition", sample_meta=meta, cell_types=ct)
    pl.composition_samples(tl.composition(ad, "~ age", "age", sample_meta=meta, n_randomizations=9, seed=1), n_top=3, show=False)


def test_composition_samples_shape_by(cohort):
    ad, meta, comp, sh, gs = cohort
    m = meta.copy(); m["sex"] = ["female", "male"] * (len(m) // 2) + ["female"] * (len(m) % 2)
    axs = pl.composition_samples(comp, n_top=3, shape_by="sex", sample_meta=m, show=False)
    from matplotlib.collections import PathCollection
    markers = {c.get_paths()[0].vertices.shape[0] for a in axs.ravel() if a.get_visible() for c in a.collections
               if isinstance(c, PathCollection) and len(c.get_offsets())}
    assert len(markers) == 2   # a circle and a triangle
    with pytest.raises(ValueError, match="sample_meta"):
        pl.composition_samples(comp, shape_by="sex", show=False)


def test_shift_plot_without_distance_fits():
    """No cell type with enough cells for the distance model: the combined plot shows the gsd p-values, sizes "n/a" (as R)."""
    from cacoa.datasets import sim_cohort
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    gs = tl.expression_shifts(ad, "~ treatment", "treatment", sample_meta=meta, n_permutations=19, seed=1)
    sh = tl.expression_shifts(ad, "~ treatment", "treatment", sample_meta=meta, statistic="distance", n_permutations=19, seed=1)
    assert sh.wide is None or not len(sh.wide)
    pl.expression_shifts(sh, gsd=gs, show=False)
    with pytest.raises(ValueError, match="no cell type was tested"):
        pl.expression_shifts(sh, show=False)


def test_set_model_reports_sample_table_mismatches():
    from cacoa.datasets import sim_cohort
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    with pytest.warns(UserWarning, match="have no row in sample_meta; their cells are left out: S01, S02, S03"):
        m = tl.set_model(ad, "~ treatment", "treatment", sample_meta=meta.iloc[3:])
    assert len(m.meta) == len(meta) - 3
    extra = pd.concat([meta, pd.DataFrame({"treatment": ["control", "treated"], "age": [50, 60]}, index=["X1", "X2"])])
    m2 = tl.set_model(ad, "~ treatment", "treatment", sample_meta=extra)
    assert any("no cells and are left out: X1, X2" in msg for _, msg in m2.issues) and "X1" not in m2.meta.index
    tl.composition(ad, m2, n_randomizations=9, seed=1)
    with pytest.raises(ValueError, match="none of the samples"):
        tl.set_model(ad, "~ treatment", "treatment", sample_meta=pd.DataFrame({"treatment": ["a"]}, index=["Z"]))


def test_joint_distance_leaves_out_samples_without_shared_types():
    import warnings
    from cacoa.datasets import sim_cohort
    from cacoa.screen import additive_completion, drop_incomplete_samples
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    with pytest.warns(UserWarning, match="left out of the joint expression distance"):
        sc = tl.screen_covariates(ad, covariates=["treatment", "age"], sample_meta=meta, n_permutations=19, seed=1)
    r = sc.table[sc.table["celltype"] == "all cell types"]
    assert ((r["R2"] <= 1) & (r["R2"] >= 0)).all() and (r["R2_adj"] <= 1).all()
    D = np.array([[0, 1, np.nan], [1, 0, np.nan], [np.nan, np.nan, 0]])
    assert np.isnan(additive_completion(D)[0, 2])
    with pytest.raises(ValueError, match="too few samples"):
        drop_incomplete_samples(pd.DataFrame(additive_completion(D), index=list("abc"), columns=list("abc")))


def test_map_panels_z_floor_axes_and_titles():
    import matplotlib.pyplot as plt
    from cacoa.datasets import sim_cohort
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    dm = tl.density_map(ad, "~ treatment", "treatment", sample_meta=meta, n_permutations=9, seed=1)
    dm.cells["z_adj"] = 1e-16   # no signal: the colors stay pale (the scale spans at least +-z_floor)
    ax = pl.density_map(ad, dm, panels="z_adj", show=False)
    sc = [c for c in ax[0].collections if c.get_array() is not None][0]
    lo, hi = sc.get_clim(); assert hi >= 2.3 and lo <= -2.3
    fig, axs = plt.subplots(1, 2)
    out = pl.density_map(ad, dm, panels=["effect", "z_adj"], ax=axs, titles=["a", "b"], show=False)
    assert [a.get_title(loc="left") or a.get_title() for a in out] == ["a", "b"]
    with pytest.raises(ValueError, match="one axes per panel"):
        pl.density_map(ad, dm, panels=["effect", "z_adj"], ax=axs[:1], show=False)


def test_cell_type_colors_do_not_depend_on_skipped_types():
    from types import SimpleNamespace
    from cacoa.pl import _all_types, palette
    a = SimpleNamespace(skipped=pd.DataFrame({"celltype": ["C"], "reason": ["few cells"]}))
    b = SimpleNamespace(skipped=pd.DataFrame({"celltype": [], "reason": []}))
    pa, pb = palette(_all_types(a, ["A", "B"])), palette(_all_types(b, ["A", "B", "C"]))
    assert pa["B"] == pb["B"] and pa["A"] == pb["A"]
