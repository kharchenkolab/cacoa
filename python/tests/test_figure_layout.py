"""Figures sized for a notebook page: every figure at pl.DPI, at most PAGE_WIDTH x MAX_HEIGHT inches (shown unscaled on GitHub
and in Jupyter), text of at least MIN_FONT points, cell-type labels without a box edge, color keys inside the map panels, and
several results side by side as one call with a list."""
import numpy as np
import pytest

from cacoa.datasets import sim_cohort


@pytest.fixture(scope="module")
def cohort():
    import matplotlib
    matplotlib.use("Agg")
    pytest.importorskip("anndata")
    from cacoa import tl
    ad = sim_cohort(); meta = ad.uns["sample_meta"]; f = "~ treatment + age"
    r = dict(ad=ad, meta=meta)
    r["comp"] = tl.composition(ad, f, "treatment", sample_meta=meta, n_randomizations=49, seed=1)
    r["comp2"] = tl.composition(ad, "~ treatment", "treatment", sample_meta=meta, n_randomizations=49, seed=1)
    r["gs"] = tl.expression_shifts(ad, f, "treatment", sample_meta=meta, n_permutations=19, seed=1, influence=False, n_null=0)
    r["sh"] = tl.expression_shifts(ad, f, "treatment", sample_meta=meta, statistic="distance", n_permutations=19, seed=1, min_samp_per_level=2, min_cells_per_sample=3)
    r["dm"] = tl.density_map(ad, f, "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1)
    r["sm"] = tl.shift_map(ad, f, "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1)
    r["sm2"] = tl.shift_map(ad, "~ treatment", "treatment", sample_meta=meta, scale=0.1, n_permutations=19, seed=1)
    r["D"] = tl.sample_space(ad, "expression", sample_meta=meta)
    return r


def _check_page(fig):
    """The figure fits the page at the package's resolution and no visible text is below the minimum."""
    import matplotlib.text as mtext
    from cacoa import pl
    w, h = fig.get_size_inches()
    assert fig.dpi == pl.DPI
    assert w <= pl.PAGE_WIDTH + 1e-6 and h <= pl.MAX_HEIGHT + 1e-6, (w, h)
    small = [(t.get_text(), t.get_fontsize()) for t in fig.findobj(mtext.Text) if t.get_visible() and t.get_text().strip() and t.get_fontsize() < pl.MIN_FONT - 1e-6]
    assert not small, small[:5]


def test_every_figure_fits_the_page_with_readable_text(cohort):
    import matplotlib.pyplot as plt
    from cacoa import pl
    c = cohort; ad, meta = c["ad"], c["meta"]
    draws = [lambda: pl.embedding(ad, "cell_type", show=False), lambda: pl.embeddings(ad, ["cell_type", "sample"], show=False),
             lambda: pl.composition(c["comp"], show=False), lambda: pl.expression_shifts(c["sh"], gsd=c["gs"], show=False),
             lambda: pl.expression_shifts(c["sh"], effect="var", show=False), lambda: pl.expression_shifts(c["gs"], show=False),
             lambda: pl.density_map(ad, c["dm"], show=False), lambda: pl.shift_map(ad, c["sm"], show=False),
             lambda: pl.map_summary_plot(ad, c["sm"], show=False), lambda: pl.sample_map(c["D"], meta, color_by="treatment", show=False),
             lambda: pl.sample_map(c["D"], meta, color_by="age", shape_by="treatment", show=False),
             lambda: pl.predicted_composition(c["comp"], show=False), lambda: pl.contrast_tree(c["comp"], show=False),
             lambda: pl.design_associations(meta, test="treatment", show=False), lambda: pl.design_balance(meta, "treatment", show=False),
             lambda: pl.shift_detail(c["sh"], c["sh"].wide["celltype"].iloc[0], meta, show=False),
             lambda: pl.sample_influence(c["sh"], meta, show=False)]
    for d in draws:
        plt.close("all"); d(); _check_page(plt.gcf())
    plt.close("all")


def test_requests_beyond_the_page_are_cut_to_it():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from cacoa import pl
    fig, _ = pl._figure(18, 12, ncols=3); assert tuple(fig.get_size_inches()) == (pl.PAGE_WIDTH, pl.MAX_HEIGHT); plt.close(fig)
    w, h = pl._embed_size(np.random.default_rng(1).normal(size=(500, 2)) * [1, 3], ncols=3)   # a tall embedding: narrower panels, the page height
    assert w <= pl.PAGE_WIDTH and h <= pl.MAX_HEIGHT


def test_labels_are_plain_and_sized_by_population(cohort):
    import matplotlib.pyplot as plt
    from cacoa import pl
    ad = cohort["ad"]; plt.close("all")
    ax = pl.embedding(ad, "cell_type", show=False)
    labs = [t for t in ax.texts if t.get_text() in set(ad.obs["cell_type"].astype(str))]
    assert len(labs) == ad.obs["cell_type"].nunique()
    for t in labs:   # no border around the text, a faint backing at most
        b = t.get_bbox_patch(); assert b is None or b.get_linewidth() == 0 or b.get_edgecolor()[3] == 0
    n = ad.obs["cell_type"].astype(str).value_counts(); fs = {t.get_text(): t.get_fontsize() for t in labs}
    assert fs[n.index[0]] >= fs[n.index[-1]] and min(fs.values()) >= pl.MIN_FONT   # the largest population gets the largest label
    plt.close("all")


def test_map_color_keys_are_inside_the_panels(cohort):
    import matplotlib.pyplot as plt
    from cacoa import pl
    plt.close("all"); axs = pl.shift_map(cohort["ad"], cohort["sm"], show=False); fig = axs[0].figure; fig.canvas.draw()   # insets placed at draw time
    assert len(fig.axes) == len(axs)   # no column of color bars beside the panels: each key is a child of its panel
    for a in axs:
        keys = [ch for ch in a.child_axes]; assert len(keys) == 1
        x0, y0, w, h = keys[0].get_position().bounds; X0, Y0, W, H = a.get_position().bounds
        assert X0 - 1e-6 <= x0 and x0 + w <= X0 + W + 1e-6 and Y0 - 1e-6 <= y0 and y0 + h <= Y0 + H + 1e-6
    plt.close("all")


def test_lists_draw_results_side_by_side(cohort):
    import matplotlib.pyplot as plt
    from cacoa import pl
    c = cohort; ad, meta = c["ad"], c["meta"]
    for draw, n, titles in [
        (lambda t: pl.shift_map(ad, [c["sm"], c["sm2"]], panels=("z_adj",), titles=t, show=False), 2, ["full", "plain"]),
        (lambda t: pl.density_map(ad, [c["dm"], c["dm"], c["dm"]], panels="z_adj", titles=t, show=False), 3, ["a", "b", "c"]),
        (lambda t: pl.composition([c["comp"], c["comp2"]], title=t, show=False), 2, ["full", "plain"]),
        (lambda t: pl.expression_shifts([c["sh"], c["sh"]], gsd=[c["gs"], None], title=t, show=False), 2, ["gsd", "distance"]),
        (lambda t: pl.expression_shifts([c["gs"], c["gs"]], title=t, show=False), 2, ["gsd alone", "again"]),   # gsd results alone
        (lambda t: pl.sample_map([c["D"], c["D"]], meta, color_by=["treatment", "age"], title=t, show=False), 2, ["by treatment", "by age"]),
        (lambda t: pl.map_summary_plot(ad, [c["dm"], c["sm"]], title=t, show=False), 2, ["density map", "shift map"]),
    ]:
        plt.close("all"); axs = np.ravel(draw(titles)); fig = plt.gcf()
        assert len(plt.get_fignums()) == 1 and len([a for a in axs if a.get_visible()]) == n
        assert [a.get_title(loc="left") for a in axs[:n]] == titles
        _check_page(fig)
    plt.close("all")
    axs = pl.shift_map(ad, [c["sm"], c["sm2"]], panels=("effect", "z_adj"), titles=["full", "plain"], show=False)   # several panels: a row per map
    assert axs.shape == (2, 2) and axs[1, 0].get_title(loc="left").startswith("plain: ")
    labelled = [len([t for t in a.texts if t.get_text() in set(ad.obs["cell_type"].astype(str))]) > 0 for a in axs.ravel()]
    assert labelled == [True, False, False, False]   # the cell types on the first map's first panel only
    with pytest.raises(ValueError, match="one value per result"):
        pl.composition([c["comp"], c["comp2"]], title=["only one"], show=False)
    with pytest.raises(ValueError, match="ax"):
        pl.shift_map(ad, [c["sm"], c["sm2"]], ax=axs[0], show=False)
    plt.close("all")


def test_sensitivity_draws_at_most_max_types_and_says_so(cohort):
    import matplotlib.pyplot as plt
    import matplotlib.text as mtext
    from cacoa import pl, tl
    c = cohort; ad, meta = c["ad"], c["meta"]
    comp = tl.composition(ad, "~ treatment", "treatment", sample_meta=meta, n_randomizations=19, seed=1)
    sens = tl.check_composition_sensitivity(ad, "~ treatment", "treatment", meta, formulas={"current": "~ treatment", "plus age": "~ treatment + age"},
                                            n_permutations=19, current=comp)
    n_all = len(sens.summary); plt.close("all")
    axs = pl.sensitivity(sens, max_types=4, show=False); fig = plt.gcf()
    assert sum(a.get_visible() for a in axs.ravel()) == min(4, n_all); _check_page(fig)
    if n_all > 4:
        assert any(f"4 of {n_all} cell types" in t.get_text() for t in fig.findobj(mtext.Text))
    plt.close("all"); axs = pl.sensitivity(sens, max_types=None, show=False)
    assert sum(a.get_visible() for a in axs.ravel()) == n_all
    plt.close("all")


def test_figure_titles_start_at_the_first_panel(cohort):
    """Figure-level titles start at the left edge of the first panel's box, not at the figure's edge (left of the axis labels)."""
    import matplotlib.pyplot as plt
    from cacoa import pl, tl
    c = cohort; ad, meta = c["ad"], c["meta"]
    comp = tl.composition(ad, "~ treatment", "treatment", sample_meta=meta, n_randomizations=19, seed=1)
    sens = tl.check_composition_sensitivity(ad, "~ treatment", "treatment", meta, formulas={"current": "~ treatment", "plus age": "~ treatment + age"},
                                            n_permutations=19, current=comp)
    for draw in (lambda: pl.sensitivity(sens, show=False), lambda: pl.shift_detail(c["sh"], c["sh"].wide["celltype"].iloc[0], meta, show=False)):
        plt.close("all"); axs = draw(); fig = plt.gcf()
        x0 = min(a.get_position().x0 for a in np.ravel(axs) if a.get_visible())
        assert fig._suptitle is not None and abs(fig._suptitle.get_position()[0] - x0) < 1e-9 and x0 > 0.03
    plt.close("all")


def test_map_key_avoids_labels():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from cacoa import pl
    rng = np.random.default_rng(1); xy = rng.uniform(size=(400, 2)); xy = xy[~((xy[:, 0] > 0.75) & (xy[:, 1] > 0.6))]   # upper right: no cells
    fig, ax = plt.subplots(); sc = ax.scatter(xy[:, 0], xy[:, 1], c=xy[:, 0])
    pl._inset_colorbar(ax, sc, xy, "v", 7); assert ax.child_axes[-1].get_position().x0 > 0.5   # the empty corner, upper right
    fig, ax = plt.subplots(); sc = ax.scatter(xy[:, 0], xy[:, 1], c=xy[:, 0])
    pl._inset_colorbar(ax, sc, xy, "v", 7, labels=[(0.9, 0.9)])                                     # a label there: another corner
    b = ax.child_axes[-1].get_position(); p = ax.get_position()
    assert not ((b.x0 - p.x0) / p.width > 0.5 and (b.y0 - p.y0) / p.height > 0.5)
    plt.close("all")


def test_contrast_tree_flip(cohort):
    """flip=True rotates the contrast tree: the cell types along the y-axis (horizontal labels), none on the x-axis."""
    import matplotlib.pyplot as plt
    from cacoa import pl
    c = cohort; plt.close("all")
    ax = pl.contrast_tree(c["comp"], flip=True, show=False)
    labels = [t.get_text() for t in ax.get_yticklabels()]
    assert len(labels) == len(c["comp"].loadings) and not [t for t in ax.get_xticklabels() if t.get_text()]
    assert all(t.get_rotation() == 0 for t in ax.get_yticklabels())
    _check_page(plt.gcf()); plt.close("all")
    ax = pl.contrast_tree(c["comp"], show=False); assert len([t for t in ax.get_xticklabels() if t.get_text()]) == len(c["comp"].loadings)
    plt.close("all")


def test_composition_names_the_dashed_line_in_the_legend(cohort):
    """The dashed line (the other frame's zero) is a legend entry, not a label inside the panel."""
    import matplotlib.pyplot as plt
    from cacoa import pl
    plt.close("all"); ax = pl.composition(cohort["comp"], show=False)
    legend = [t.get_text() for t in ax.get_legend().get_texts()]
    in_panel = [t.get_text() for t in ax.texts]
    if cohort["comp"].reference:
        assert "geometric mean (all types)" in legend
    assert not any("geometric mean" in t for t in in_panel)
    plt.close("all")


def test_labels_keep_out_of_the_inside_key():
    """A labeled group in every corner: the key has to sit on one, and the labels there move out of it."""
    anndata = pytest.importorskip("anndata")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from cacoa import pl
    rng = np.random.default_rng(1); centers = {"upper right group": (9, 9), "upper left group": (1, 9), "lower left group": (1, 1),
                                               "lower right group": (9, 1), "middle": (5, 5)}
    xy = np.concatenate([rng.normal(c, 0.4, size=(200, 2)) for c in centers.values()])
    ad = anndata.AnnData(X=np.zeros((len(xy), 1)), obs=pd.DataFrame({"ct": np.repeat(list(centers), 200)}, index=[f"c{i}" for i in range(len(xy))]))
    ad.obsm["X_umap"] = xy
    ax = pl.embedding(ad, values=xy[:, 0] - 5, groups=ad.obs["ct"].to_numpy(), colorbar_label="value", show=False)
    fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer()
    key = ax.child_axes[0].get_tightbbox(r)
    labels = [t for t in ax.texts if t.get_text() in centers]
    assert len(labels) == 5
    for t in labels:
        b = t.get_window_extent(r)
        assert b.x1 <= key.x0 or b.x0 >= key.x1 or b.y1 <= key.y0 or b.y0 >= key.y1, t.get_text()
        a = ax.get_window_extent(r); assert a.x0 - 1 <= b.x0 and b.x1 <= a.x1 + 1, t.get_text()   # still inside the panel
    plt.close("all")
