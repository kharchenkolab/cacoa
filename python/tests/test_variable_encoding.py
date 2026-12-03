"""The encoding of a sample-table variable decides how plots and models treat it, never the number of its values."""
import numpy as np
import pandas as pd
import pytest

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from cacoa import pl  # noqa: E402
from cacoa.model import set_model  # noqa: E402


def _dist(n, seed=0):
    X = np.random.default_rng(seed).normal(size=(n, 3)); idx = [f"s{i}" for i in range(n)]
    return pd.DataFrame(np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)), index=idx, columns=idx)


def test_variable_kind_follows_the_encoding():
    assert pl._variable_kind(pd.Series([1, 2, 3, 1])) == "continuous"            # few values: still a number
    assert pl._variable_kind(pd.Series([0.5, 1.5])) == "continuous"
    assert pl._variable_kind(pd.Series(list("abc"))) == "categorical"
    assert pl._variable_kind(pd.Series([True, False])) == "categorical"
    assert pl._variable_kind(pd.Series(pd.Categorical([1, 2, 3]))) == "categorical"
    assert pl._variable_kind(pd.Series(pd.Categorical(list("lmh"), categories=list("lmh"), ordered=True))) == "ordinal"


def test_level_colors_distinct_and_ordered():
    c = pl._level_colors([str(i) for i in range(15)])
    assert len({tuple(np.round(v, 4)) for v in c.values()}) == 15                 # no cycling through ten colors
    o = pl._level_colors(["low", "mid", "high"], ordinal=True)
    assert np.allclose(o["low"], plt.cm.viridis(0.0)) and np.allclose(o["high"], plt.cm.viridis(1.0))


def test_sample_map_numeric_with_few_values_is_a_color_scale():
    D = _dist(12); meta = pd.DataFrame({"pool": [1, 2, 3] * 4}, index=D.index)
    ax = pl.sample_map(D, meta, "pool", test_covariates=[], show=False)
    assert len(ax.figure.axes) == 2 and ax.get_legend() is None                    # a color bar, no legend of values
    plt.close("all")


def test_sample_map_ordinal_and_many_levels():
    D = _dist(16); lv = ["low", "mid", "high"]
    meta = pd.DataFrame({"dose": pd.Categorical((lv * 6)[:16], categories=lv, ordered=True),
                         "donor": [f"d{i:02d}" for i in range(16)]}, index=D.index)
    ax = pl.sample_map(D, meta, "dose", test_covariates=[], show=False)
    h = ax.get_legend(); assert [t.get_text() for t in h.get_texts()] == lv       # the levels' order
    cols = [matplotlib.colors.to_rgba(l.get_color()) for l in h.legend_handles]
    assert np.allclose(cols[0], plt.cm.viridis(0.0)) and np.allclose(cols[-1], plt.cm.viridis(1.0))
    ax2 = pl.sample_map(D, meta, "donor", test_covariates=[], show=False)
    assert ax2.get_legend() is None                                                # 16 levels: no legend
    plt.close("all")


def test_sample_map_numeric_shape_is_an_error():
    D = _dist(8); meta = pd.DataFrame({"g": list("ab") * 4, "batch": [1, 2] * 4}, index=D.index)
    with pytest.raises(ValueError, match="shapes need categories"):
        pl.sample_map(D, meta, "g", shape_by="batch", test_covariates=[], show=False)
    meta["batch"] = meta["batch"].astype("category")
    pl.sample_map(D, meta, "g", shape_by="batch", test_covariates=[], show=False)
    plt.close("all")


def test_model_note_for_a_number_with_few_values():
    meta = pd.DataFrame({"dx": ["C", "D"] * 6, "batch": [1, 2, 3] * 4, "two": [0, 1, 1, 0] * 3}, index=[f"s{i}" for i in range(12)])
    m = set_model(meta, "~ dx + batch + two", "dx")
    notes = [msg for sev, msg in m.issues if sev == "note"]
    assert any("'batch' is numeric with 3 values" in n for n in notes)
    assert not any("'two' is numeric" in n for n in notes)                          # two values: the same fit as a factor
    meta["batch"] = meta["batch"].astype("category")
    assert not any("is numeric with" in msg for _, msg in set_model(meta, "~ dx + batch", "dx").issues)
