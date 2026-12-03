"""Plots of the results (matplotlib), drawn as the R package draws them: `embedding()` colors the cells of an AnnData object by a
label or a value, `density_map()` and `shift_map()` draw a map on the embedding with the outline of its significant regions,
`map_summary_plot()` the per-cell-type test of a map, `composition()` and `expression_shifts()` the per-cell-type results.
Every function returns the matplotlib axes; `show=False` leaves the figure open for changes.

Figures are sized for a notebook page: at `DPI` (110) dots per inch they are at most `PAGE_WIDTH` inches wide (about 1000 pixels,
the width at which GitHub and Jupyter show a figure without shrinking it) and `MAX_HEIGHT` inches tall, with text of at least
`MIN_FONT` points, so that what is drawn is what is read. Several results side by side are one call with a list of results
(e.g. ``shift_map(adata, [sm1, sm2], titles=[...])``), sized like one figure."""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from ._checks import check_choice

DPI = 110          # as R's notebook figures
EMBED_DPI = DPI    # (one resolution for all figures; cell points are drawn as an image at it)
PAGE_WIDTH = 9.0   # inches: about 1000 pixels at DPI, shown unscaled on a notebook page
MAX_HEIGHT = 7.0   # inches: about 770 pixels, a screen
MIN_FONT = 7.0     # points: about 11 pixels at DPI
ROW = 0.22         # inches per row of the per-cell-type charts (less when the height limit binds)
DIVERGING = ["#1f1fff", "#ececec", "#ff1f1f"]     # R's density and z palettes: blue, light grey, red
SEQUENTIAL = ["#f5f5f5", "#f4a582", "#d6604d", "#b2182b", "#67001f"]   # adjusted z of the shift map: light grey to dark red


def _plt():
    import matplotlib.pyplot as plt
    return plt


def _cmap(colors, name):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(name, colors)


def _figure(w: float, h: float, ncols: int = 1, nrows: int = 1, dpi: float | None = None, **kw):
    """A new figure of at most PAGE_WIDTH x MAX_HEIGHT inches (larger requests are cut to the limits)."""
    plt = _plt()
    fig, ax = plt.subplots(nrows, ncols, figsize=(min(w, PAGE_WIDTH), min(h, MAX_HEIGHT)), dpi=dpi or DPI, **kw)
    return fig, ax


def palette(categories) -> dict:
    """One color per category, the same in every plot of the package: blue and red for two (the conditions, reference first),
    the tab10 colors up to ten, evenly spaced hues for more.

    Parameters
    ----------
    categories : iterable of str
        The categories, in order; with two, the first gets blue and the second red.

    Returns
    -------
    dict of str to color
        Category -> color (a hex string or an RGB(A) tuple).
    """
    plt = _plt(); cats = list(categories)
    if len(cats) == 2:   # two conditions: R's blue for the first (the reference), red for the second
        return dict(zip(cats, ["#4575b4", "#d73027"]))
    if len(cats) <= 10:
        cols = [plt.cm.tab10(i) for i in range(len(cats))]
    else:
        import colorsys
        hues = np.linspace(0, 1, len(cats), endpoint=False); order = np.argsort(np.arange(len(cats)) * 7 % len(cats))   # neighbors in the list far apart in hue
        cols = [colorsys.hsv_to_rgb(hues[o], 0.75, 0.88) for o in order]
    return dict(zip(cats, cols))


MAX_LEGEND_LEVELS = 12   # above this many levels a categorical legend is hidden by default


def _variable_kind(x) -> str:
    """The kind of a sample-table variable, decided by its encoding only (never by the number of its values): an ordered
    categorical is "ordinal", a number (not bool) "continuous", anything else (categorical, str, bool) "categorical"."""
    dt = getattr(x, "dtype", None)
    if isinstance(dt, pd.CategoricalDtype):
        return "ordinal" if dt.ordered else "categorical"
    if dt is not None and pd.api.types.is_numeric_dtype(dt) and not pd.api.types.is_bool_dtype(dt):
        return "continuous"
    return "categorical"


def _level_colors(levels, ordinal: bool = False) -> dict:
    """Distinct colors for the levels of a variable that is not the tested condition (no cycling): the tab10 colors up to ten,
    evenly spaced hues for more; an ordinal variable gets viridis colors in its levels' order."""
    plt = _plt(); lv = list(levels)
    if ordinal:
        return {l: plt.cm.viridis(t) for l, t in zip(lv, np.linspace(0, 1, len(lv)) if len(lv) > 1 else [0.0])}
    if len(lv) <= 10:
        return {l: plt.cm.tab10(i) for i, l in enumerate(lv)}
    return palette(lv)   # evenly spaced hues


def _point_style(n: int, size, alpha):
    """Point area (points^2) and alpha from the number of cells: large faint points for few cells, small denser ones for many."""
    s = float(np.clip(40000.0 / max(n, 1), 0.7, 12.0)) if size is None else float(size)
    a = (0.8 if n < 3000 else 0.55 if n < 30000 else 0.35 if n < 300000 else 0.2) if alpha is None else float(alpha)
    return s, a


def _cell_values(adata, values):
    if values is None:
        return None
    v = adata.obs[values] if isinstance(values, str) else values
    if isinstance(v, pd.Series) and not v.index.equals(adata.obs_names):
        v = v.reindex(adata.obs_names)
    if isinstance(getattr(v, "dtype", None), pd.CategoricalDtype):   # keep the level order (e.g. reference first)
        return pd.Categorical(v)
    return np.asarray(v)


def _label_groups(ax, xy, groups, fontsize, avoid=()):
    """Each group's name at its densest region (R: the cell-type labels of plotEmbedding()): plain text with a thin white
    outline (no box), from `fontsize` for the smallest groups to 1.5 times it for the largest (by the square root of the number
    of cells), never below MIN_FONT; overlapping labels are moved apart, and out of the `avoid` axes (the inside color key)."""
    from matplotlib import patheffects
    g = pd.Series(np.asarray(groups)).astype(str); texts, anchors = [], []
    sizes = g.value_counts(); big = float(np.sqrt(sizes.max())) if len(sizes) else 1.0
    for c, idx in g.groupby(g.to_numpy()).groups.items():
        idx = np.asarray(idx)
        if len(idx) == 0:
            continue
        x0, y0 = _densest_point(xy[idx]); anchors.append((x0, y0))
        fs = max(MIN_FONT, fontsize * (1 + 0.5 * np.sqrt(len(idx)) / big))
        texts.append(ax.text(x0, y0, c, fontsize=fs, ha="center", va="center", zorder=5,   # a white outline, no box: readable over the cells
                             path_effects=[patheffects.withStroke(linewidth=max(1.5, 0.22 * fs), foreground="white", alpha=0.9)]))
    _repel(ax, texts, anchors, avoid=avoid)


def _embed_aspect(xy) -> float:
    """Height over width of an embedding's range (between 0.6 and 1.5)."""
    xy = np.asarray(xy, dtype=float)[:, :2]; xy = xy[np.isfinite(xy).all(axis=1)]
    if len(xy) < 2:
        return 1.0
    r = np.ptp(xy, axis=0); return float(np.clip(r[1] / r[0] if r[0] > 0 else 1.0, 0.6, 1.5))


def _embed_size(xy, ncols: int = 1, nrows: int = 1, max_panel: float = 5.0):
    """Figure size (inches) for `nrows` x `ncols` panels of an embedding: the panels share the page width (at most `max_panel`
    inches each) and take the embedding's aspect, plus room for the title."""
    pw = min(PAGE_WIDTH / ncols, max_panel); ph = pw * _embed_aspect(xy) + 0.3
    if ph * nrows > MAX_HEIGHT:   # too tall: narrower panels
        ph = MAX_HEIGHT / nrows; pw = min(pw, (ph - 0.3) / _embed_aspect(xy))
    return pw * ncols, ph * nrows


def _inset_colorbar(ax, mappable, xy, label: str, fontsize: float, labels=None):
    """The color key inside the panel (R: the legend in the emptiest corner): a short bar in the corner of the embedding's
    bounding box with the fewest cells, away from the `labels` (label positions, each weighing as all the cells)."""
    xy = np.asarray(xy, dtype=float)[:, :2]; xy = xy[np.isfinite(xy).all(axis=1)]
    lo, hi = xy.min(axis=0), xy.max(axis=0); span = np.where(hi > lo, hi - lo, 1.0); u = (xy - lo) / span
    lu = (np.asarray(labels, dtype=float).reshape(-1, 2) - lo) / span if labels is not None and len(labels) else np.zeros((0, 2))
    box = {"upper right": lambda p: (p[:, 0] > 0.75) & (p[:, 1] > 0.6), "upper left": lambda p: (p[:, 0] < 0.25) & (p[:, 1] > 0.6),
           "lower right": lambda p: (p[:, 0] > 0.75) & (p[:, 1] < 0.4), "lower left": lambda p: (p[:, 0] < 0.25) & (p[:, 1] < 0.4)}
    where = min(box, key=lambda k: int(box[k](u).sum()) + len(u) * int(box[k](lu).sum()))   # ties: the first, upper right
    left = where.endswith("left"); top = where.startswith("upper")
    cax = ax.inset_axes([0.035 if left else 0.925, 0.6 if top else 0.06, 0.035, 0.3])
    cb = ax.figure.colorbar(mappable, cax=cax); cb.solids.set_alpha(1); cb.outline.set_linewidth(0.4)
    cax.yaxis.set_ticks_position("right" if left else "left"); cax.tick_params(labelsize=fontsize, length=2, pad=1)
    cax.set_title(label, fontsize=fontsize, loc="left" if left else "right", pad=3)
    return cb


def _densest_point(p, n_bins: int = 30, w: int = 2):
    """Where to label a group of points: the median of the points around the busiest region of a coarse grid over them (counts
    summed over a (2w+1) x (2w+1) window of cells), so that a group split over several islands is labeled on its largest one,
    not between them or on a small tight island."""
    if len(p) < 20:
        return float(np.median(p[:, 0])), float(np.median(p[:, 1]))
    H, ex, ey = np.histogram2d(p[:, 0], p[:, 1], bins=n_bins)
    Hp = np.pad(H, w); S = sum(Hp[i:i + n_bins, j:j + n_bins] for i in range(2 * w + 1) for j in range(2 * w + 1))
    i, j = np.unravel_index(np.argmax(S), S.shape)
    lo_x, hi_x = ex[max(i - w, 0)], ex[min(i + w + 1, n_bins)]; lo_y, hi_y = ey[max(j - w, 0)], ey[min(j + w + 1, n_bins)]
    sel = (p[:, 0] >= lo_x) & (p[:, 0] <= hi_x) & (p[:, 1] >= lo_y) & (p[:, 1] <= hi_y)
    return float(np.median(p[sel, 0])), float(np.median(p[sel, 1]))


def _repel(ax, texts, anchors, n_iter: int = 200, avoid=()):
    """Moves overlapping labels apart (a simple version of ggrepel): pairs of overlapping boxes are pushed apart along the
    axis of least overlap, in display coordinates, and labels over one of the `avoid` axes (with its title and tick labels:
    the inside color key) are moved out of it the short way; a label that moved is joined to its anchor by a thin line."""
    if len(texts) < 2 and not len(avoid):
        return
    fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer()
    axb = ax.get_window_extent(r); obst = [a.get_tightbbox(r) for a in avoid]; obst = [(b.x0 - 2, b.y0 - 2, b.x1 + 2, b.y1 + 2) for b in obst if b is not None]
    bb = np.array([t.get_window_extent(r).expanded(1.05, 1.15).bounds for t in texts])   # x, y, w, h in pixels
    pos = ax.transData.transform(np.array([t.get_position() for t in texts])); start = pos.copy(); w, h = bb[:, 2], bb[:, 3]
    for _ in range(n_iter):
        moved = False
        for i in range(len(texts)):
            dx = pos[i, 0] - pos[:, 0]; dy = pos[i, 1] - pos[:, 1]
            ox = (w[i] + w) / 2 - np.abs(dx); oy = (h[i] + h) / 2 - np.abs(dy); hit = (ox > 0) & (oy > 0); hit[i] = False
            for j in np.flatnonzero(hit):
                if oy[j] < ox[j]:
                    s = np.sign(dy[j]) if dy[j] != 0 else (1 if i < j else -1); pos[i, 1] += s * oy[j] / 2 + 0.5; pos[j, 1] -= s * oy[j] / 2 + 0.5
                else:
                    s = np.sign(dx[j]) if dx[j] != 0 else (1 if i < j else -1); pos[i, 0] += s * ox[j] / 2 + 0.5; pos[j, 0] -= s * ox[j] / 2 + 0.5
                moved = True
            for x0, y0, x1, y1 in obst:   # out of the key, the short way (it does not move)
                lx0, lx1 = pos[i, 0] - w[i] / 2, pos[i, 0] + w[i] / 2; ly0, ly1 = pos[i, 1] - h[i] / 2, pos[i, 1] + h[i] / 2
                if lx1 <= x0 or lx0 >= x1 or ly1 <= y0 or ly0 >= y1:
                    continue
                shifts = [(x0 - lx1 - 1, 0), (x1 - lx0 + 1, 0), (0, y0 - ly1 - 1), (0, y1 - ly0 + 1)]
                inside = [d for d in shifts if lx0 + d[0] >= axb.x0 and lx1 + d[0] <= axb.x1 and ly0 + d[1] >= axb.y0 and ly1 + d[1] <= axb.y1]
                dx_, dy_ = min(inside or shifts, key=lambda d: abs(d[0]) + abs(d[1])); pos[i, 0] += dx_; pos[i, 1] += dy_; moved = True
        before = pos.copy()   # inside the panel (as ggrepel)
        pos[:, 0] = np.clip(pos[:, 0], axb.x0 + w / 2 + 1, np.maximum(axb.x1 - w / 2 - 1, axb.x0 + w / 2 + 1))
        pos[:, 1] = np.clip(pos[:, 1], axb.y0 + h / 2 + 1, np.maximum(axb.y1 - h / 2 - 1, axb.y0 + h / 2 + 1))
        if not moved and np.allclose(before, pos):
            break
    inv = ax.transData.inverted()
    for t, p_, a, s0 in zip(texts, pos, anchors, start):
        t.set_position(inv.transform(p_))
        if np.hypot(*(p_ - s0)) > 8:
            ax.plot([a[0], inv.transform(p_)[0]], [a[1], inv.transform(p_)[1]], color="0.4", lw=0.5, zorder=4)


def embedding(adata, values=None, title: str = "", basis: str = "X_umap", categorical: bool | None = None, cmap=None, symmetric: bool = True,
              vmin: float | None = None, vmax: float | None = None, size: float | None = None, alpha: float | None = None, label: bool | None = None,
              legend: bool | None = None, groups=None, outline=None, outline_level: float = 0.5, colorbar_label: str = "", palette_: dict | None = None,
              font_size: float = 7, seed: int = 1, colorbar: bool = True, ax=None, show: bool = True):
    """The cells on `adata.obsm[basis]`, colored by `values` (R: plotEmbedding()).

    Categorical values get one color per level, labeled at the level's densest region or in a legend; numeric values a color
    scale (symmetric about 0 by default), with cells without a finite value in light grey. Cells are drawn in a fixed random
    order for categories, so that no level hides another, and by increasing magnitude for values. Point size and alpha follow
    the number of cells unless given.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the embedding in ``obsm[basis]`` (its first two columns are drawn).
    values : str, array-like (n_cells,) or pandas.Series, optional
        A column name of ``adata.obs``, or one value per cell (a Series is aligned to ``adata.obs_names``); None: all cells grey.
    title : str, default ""
        Panel title, top left.
    basis : str, default "X_umap"
        Key of ``adata.obsm`` with the coordinates.
    categorical : bool, optional
        Draw `values` as categories (True) or on a color scale (False); None: categories for a
        pandas categorical or non-numeric values.
    cmap : str or matplotlib.colors.Colormap, optional
        Colormap for numeric values; None: blue-grey-red when `symmetric`, light grey to dark red otherwise.
    symmetric : bool, default True
        Numeric values: a scale symmetric about 0 (limits at the 99th percentile of ``|value|``), cells drawn by increasing ``|value|``;
        False: limits at the 1st and 99th percentiles, cells drawn by increasing value.
    vmin : float, optional
        Lower limit of the color scale; None: from the percentiles (see `symmetric`).
    vmax : float, optional
        Upper limit of the color scale; None: from the percentiles (see `symmetric`).
    size : float, optional
        Point area in points^2; None: larger points for fewer cells.
    alpha : float in [0, 1], optional
        Point opacity; None: more transparent for more cells (numeric values are drawn somewhat more opaque).
    label : bool, optional
        Categorical values: write each level's name at its densest region; None: when there are more than two levels.
    legend : bool, optional
        Categorical values: draw a legend of the levels; None: when the levels are not labeled.
    groups : str or array-like (n_cells,), optional
        Numeric values only: a column name of ``adata.obs`` or one label per cell; each group's name is written at its
        densest region.
    outline : array-like of bool (n_cells,), optional
        Cells whose regions to outline (e.g. the significant cells); see `significance_contours()`. None: no outline.
    outline_level : float in (0, 1), default 0.5
        Local fraction of `outline` cells at which the outline is drawn.
    colorbar_label : str, default ""
        Label of the color bar (numeric values).
    palette_ : dict of str to color, optional
        Level -> color for categorical values (must cover every level); None: ``palette()`` of the levels.
    font_size : float, default 7
        Font size of the labels and legend; the title is 3 points larger.
    seed : int, default 1
        Seed of the random drawing order of the cells for categorical values.
    colorbar : bool, default True
        Numeric values: draw the color key inside the panel (False: none, e.g. for a grid that shares one key).
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    plt = _plt(); xy = np.asarray(adata.obsm[basis])[:, :2]
    if ax is None:
        ax = _figure(*_embed_size(xy))[1]
    ax.set_aspect("equal", adjustable="datalim")   # before the labels: their places are worked out on the final limits
    n = len(xy); s, a = _point_style(n, size, alpha)
    rng = np.random.default_rng(seed); v = _cell_values(adata, values)
    if v is None:
        ax.scatter(xy[:, 0], xy[:, 1], s=s, c="lightgrey", alpha=a, lw=0, rasterized=True)
    else:
        if categorical is None:
            categorical = isinstance(v, pd.Categorical) or not np.issubdtype(np.asarray(v).dtype, np.number)
        if categorical:
            cats = v if isinstance(v, pd.Categorical) else pd.Categorical(pd.Series(v).astype(str).where(pd.Series(v).notna(), None))
            cats = cats.rename_categories([str(c) for c in cats.categories]); levels = list(cats.categories)
            pal = palette_ or palette(levels); codes = np.asarray(cats.codes)
            from matplotlib.colors import to_rgba
            col = np.array([to_rgba(pal[l]) for l in levels] + [(0.85, 0.85, 0.85, 1.0)])[codes]   # code -1 (missing): the last row, grey
            o = rng.permutation(n)
            ax.scatter(xy[o, 0], xy[o, 1], s=s, c=col[o], alpha=a, lw=0, rasterized=True)
            if label is None:
                label = len(levels) > 2
            if legend is None:
                legend = not label
            if label:
                _label_groups(ax, xy[codes >= 0], np.asarray(levels, dtype=object)[codes[codes >= 0]], font_size)
            if legend:
                from matplotlib.lines import Line2D
                h = [Line2D([], [], marker="o", ls="", color=pal[c], markersize=6) for c in levels]
                ax.legend(h, levels, frameon=True, framealpha=0.85, edgecolor="none", fontsize=font_size + 1, loc="best", handletextpad=0.2)   # inside the box: panels keep one size
        else:
            v = v.astype(float); fin = np.isfinite(v)
            ax.scatter(xy[~fin, 0], xy[~fin, 1], s=s, c="#e6e6e6", alpha=a, lw=0, rasterized=True)
            if symmetric:
                lim = float(np.nanpercentile(np.abs(v[fin]), 99)) if fin.any() else 1.0
                lo, hi = (-lim if vmin is None else vmin), (lim if vmax is None else vmax)
            else:
                lo = float(np.nanpercentile(v[fin], 1)) if vmin is None and fin.any() else vmin
                hi = float(np.nanpercentile(v[fin], 99)) if vmax is None and fin.any() else vmax
            cm = cmap if cmap is not None else _cmap(DIVERGING if symmetric else SEQUENTIAL, "cacoa")
            idx = np.flatnonzero(fin); idx = idx[np.argsort(np.abs(v[idx]) if symmetric else v[idx], kind="stable")]
            sc = ax.scatter(xy[idx, 0], xy[idx, 1], s=s, c=v[idx], cmap=cm, vmin=lo, vmax=hi, alpha=min(1.0, a + (0.1 if n < 30000 else 0.3)), lw=0, rasterized=True)
            gv = _cell_values(adata, groups) if groups is not None else None
            anchors = None
            if gv is not None:   # where the labels will go: the key avoids them
                g_ = pd.Series(np.asarray(gv)).astype(str); anchors = [_densest_point(xy[np.asarray(ix)]) for ix in g_.groupby(g_.to_numpy()).groups.values() if len(ix)]
            cb = _inset_colorbar(ax, sc, xy, colorbar_label, font_size, labels=anchors) if colorbar else None
            if gv is not None:
                _label_groups(ax, xy, gv, font_size, avoid=[cb.ax] if cb is not None else ())
    if outline is not None:
        for line in significance_contours(xy, np.asarray(outline, dtype=bool), level=outline_level):
            ax.plot(line[:, 0], line[:, 1], color="black", lw=0.6, zorder=4)
    ax.set_title(title, loc="left", fontsize=font_size + 3); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal", adjustable="datalim")
    for sp in ax.spines.values():
        sp.set_color("0.4"); sp.set_linewidth(0.6)
    if show:
        plt.show()
    return ax


def _kde2d(x, y, h, gx, gy, chunk: int = 50000):
    """Two-dimensional Gaussian kernel density on the grid gx x gy (R: MASS::kde2d, whose bandwidth h is four standard deviations)."""
    hx, hy = h[0] / 4, h[1] / 4; z = np.zeros((len(gx), len(gy)))
    for i in range(0, len(x), chunk):
        ax_ = np.exp(-0.5 * ((gx[:, None] - x[None, i:i + chunk]) / hx) ** 2); ay = np.exp(-0.5 * ((gy[:, None] - y[None, i:i + chunk]) / hy) ** 2)
        z += ax_ @ ay.T
    return z / (2 * np.pi * len(x) * hx * hy)


def significance_contours(xy, significant, level: float = 0.5, bandwidth=None, n: int = 200, min_cells: float = 1, min_area: float = 0.001) -> list:
    """Outline of the significant regions of a cell map (R: significanceContours()).

    The local fraction of significant cells, a two-dimensional kernel density of the significant cells over that of all cells on
    an `n` x `n` grid, contoured at `level`; grid points with fewer than `min_cells` expected cells are masked, and loops
    enclosing less than `min_area` of the bounding box are dropped.

    Parameters
    ----------
    xy : numpy.ndarray (cells, 2)
        Cell coordinates (further columns are ignored; cells with non-finite coordinates are left out).
    significant : array-like of bool (n_cells,)
        Which cells are significant; with fewer than 10 no outline is returned.
    level : float in (0, 1), default 0.5
        Fraction of significant cells at which to draw the contour.
    bandwidth : tuple of float (x, y), optional
        Kernel bandwidth in each direction, as in R's MASS::kde2d (four standard deviations);
        None: 1/30 of the range of the cells.
    n : int, default 200
        Number of grid points along each axis.
    min_cells : float, default 1
        Grid points where fewer cells than this are expected are set to 0 (no contour through empty space).
    min_area : float, default 0.001
        Smallest area of a kept loop, as a fraction of the grid's bounding box.

    Returns
    -------
    list of numpy.ndarray (k, 2)
        The contour lines, each a sequence of x, y points; empty when there is nothing to outline.
    """
    import contourpy
    xy = np.asarray(xy, dtype=float)[:, :2]; sig = np.asarray(significant, dtype=bool)
    ok = np.isfinite(xy).all(axis=1); sig = sig & ok
    if sig.sum() < 10:
        return []
    rx = (xy[ok, 0].min(), xy[ok, 0].max()); ry = (xy[ok, 1].min(), xy[ok, 1].max()); pad = (0.03 * (rx[1] - rx[0]), 0.03 * (ry[1] - ry[0]))
    gx = np.linspace(rx[0] - pad[0], rx[1] + pad[0], n); gy = np.linspace(ry[0] - pad[1], ry[1] + pad[1], n)
    h = bandwidth if bandwidth is not None else ((rx[1] - rx[0]) / 30, (ry[1] - ry[0]) / 30)
    d_all = _kde2d(xy[ok, 0], xy[ok, 1], h, gx, gy); d_sig = _kde2d(xy[sig, 0], xy[sig, 1], h, gx, gy)
    area_cell = (gx[1] - gx[0]) * (gy[1] - gy[0]); n_ok, n_sig = ok.sum(), sig.sum()
    expected = d_all * n_ok * area_cell
    frac = d_sig * n_sig / np.maximum(d_all * n_ok, 1e-300); frac[expected < min_cells] = 0
    lines = contourpy.contour_generator(gx, gy, frac.T).lines(level)
    box = (gx[-1] - gx[0]) * (gy[-1] - gy[0]); out = []
    for ln in lines:
        x, y = ln[:, 0], ln[:, 1]
        if abs(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)) / 2 >= min_area * box:
            out.append(ln)
    return out


def _map_scale_index(m) -> int:
    sc = list(m.scan.scales["scale"]) if "scale" in m.scan.scales.columns else []
    return sc.index(m.scale) if m.scale is not None and m.scale in sc else 0


MAP_PANELS = ("effect", "z", "z_adj")


def _map_panels(adata, c, panels, alpha, group_key, basis, outline, show, effect_kw, z_kw, titles, label_panels="first", z_floor=2.326,
                ax=None, panel_titles=None):
    """The panels of a cluster-free map (R: plotDensityMap() / plotShiftMap(), argument `panels`): "effect" (the magnitude),
    "z" (the unadjusted z-score, against the pooled null) and "z_adj" (the adjusted z-score), in the order given, each with the
    cell types labeled and, with `outline`, the outline of the regions where the cells at adjusted p < `alpha` are the
    majority. One panel draws one plot."""
    plt = _plt(); panels = [panels] if isinstance(panels, str) else list(panels)
    bad = [p for p in panels if p not in MAP_PANELS]
    if bad or not panels:
        raise ValueError(f"panels must be one or more of {MAP_PANELS}")
    own = ax is None
    if own:
        fig, ax = _figure(*_embed_size(np.asarray(adata.obsm[basis])[:, :2], ncols=len(panels)), ncols=len(panels))
    ax = np.atleast_1d(ax)
    if len(ax) != len(panels):
        raise ValueError(f"ax: one axes per panel ({len(panels)}), got {len(ax)}")
    if panel_titles is not None:   # replace the panel titles (a dict by panel, or a list in the order of `panels`)
        titles = {**titles, **(panel_titles if isinstance(panel_titles, dict) else dict(zip(panels, panel_titles)))}
    sig = (c["q"] < alpha).to_numpy() if outline else None
    col = {"effect": c[effect_kw.pop("column")], "z": c["z_pooled"], "z_adj": c["z_adj"]}
    from ._checks import check_choice
    check_choice("label_panels", label_panels, ("first", "all"))
    for i, (a, p) in enumerate(zip(ax, panels)):
        kw = dict(effect_kw if p == "effect" else z_kw[p])
        if p != "effect" and kw.get("vmax") is None:   # as R's z.floor: the colors saturate only beyond it, so a map without signal stays pale
            v = col[p].to_numpy(dtype=float); fin = np.isfinite(v)
            lim = max(float(np.nanpercentile(np.abs(v[fin]), 99.5)) if fin.any() else 0.0, z_floor)
            kw["vmax"] = lim
            if kw.get("symmetric", True):
                kw["vmin"] = -lim
        lab = group_key if (label_panels == "all" or i == 0) else None   # the cell-type labels on the first panel by default
        embedding(adata, col[p], titles[p], basis=basis, groups=lab, outline=sig, ax=a, show=False, **kw)
    if own:
        fig.tight_layout()
    if show:
        plt.show()
    return ax


def _align_titles(fig, axes, *texts):
    """Figure-level title texts start at the left edge of the leftmost visible panel's box (as an axes title with
    loc="left"), not at the figure's edge left of the axis labels; call after the layout."""
    x0 = min(a.get_position().x0 for a in np.ravel(axes) if a.get_visible())
    for t in texts:
        t.set_x(x0); t.set_ha("left")


def _wrap_title(t, width_in: float, fontsize: float = 10):
    """A panel title wrapped to the panel's width (about 0.55 em per character)."""
    import textwrap
    if not isinstance(t, str):
        return t
    return "\n".join(textwrap.wrap(t, max(12, int(width_in * 72 / (0.55 * fontsize))))) or t


def _as_list(v, n: int, name: str, default=None):
    """`v` per result of a list of `n`: a list or tuple of `n` values as is, a single value repeated (None: `default`)."""
    if isinstance(v, (list, tuple)):
        if len(v) != n:
            raise ValueError(f"{name}: one value per result ({n}), got {len(v)}")
        return list(v)
    return [default if v is None else v] * n


def _map_list(adata, results, draw, panels, titles, basis, group_key, ax, show, **kw):
    """Several maps in one figure (R: cowplot::plot_grid() of the maps): with one panel each, the results side by side (three to
    a row); with several, one row per result. `basis`, `group_key` and `titles` take one value per result; the cell types are
    labeled on the first result's map only unless `group_key` is a list."""
    plt = _plt(); n = len(results); ps = [panels] if isinstance(panels, str) else list(panels)
    if ax is not None:
        raise ValueError("ax: not with a list of results (they get their own figure)")
    ads = _as_list(adata, n, "adata")   # one AnnData per map, e.g. models fitted on different subsets of the cells
    bases = _as_list(basis, n, "basis"); keys = group_key if isinstance(group_key, (list, tuple)) else [group_key] + [None] * (n - 1)
    keys = _as_list(keys, n, "group_key"); tl = _as_list(titles, n, "titles") if titles is not None else [None] * n
    one = len(ps) == 1; nc = min(n, 3) if one else len(ps); nr = -(-n // nc) if one else n
    tl = [_wrap_title(t, PAGE_WIDTH / nc - 0.2) for t in tl]   # long titles wrap to the panel
    fig, axs = _figure(*_embed_size(np.asarray(ads[0].obsm[bases[0]])[:, :2], nc, nr), ncols=nc, nrows=nr, squeeze=False)
    for i, r in enumerate(results):
        a = axs.ravel()[i:i + 1] if one else axs[i]
        draw(ads[i], r, panels=ps, basis=bases[i], group_key=keys[i], ax=a, titles=[tl[i]] if one and tl[i] is not None else None, show=False, **kw)
        if not one and tl[i] is not None:
            for aa in a:
                aa.set_title(f"{tl[i]}: {aa.get_title(loc='left')}", loc="left", fontsize=aa.title.get_fontsize())
    for a in axs.ravel()[n if one else n * len(ps):]:
        a.set_visible(False)
    fig.tight_layout()
    if show:
        plt.show()
    return axs


def _chart_list(items, draw, titles, height: float, show, per_item=(), ncols: int | None = None, **kw):
    """Several charts of one kind side by side, sharing the page width (R: cowplot::plot_grid() with titles), `ncols` to a row
    (default: all in one) and `height` inches per row; the arguments named in `per_item` take one value per chart."""
    plt = _plt(); n = len(items); nc = min(ncols or n, n); nr = -(-n // nc)
    tl = _as_list(titles, n, "title") if titles is not None else [None] * n
    tl = [_wrap_title(t, PAGE_WIDTH / nc - 0.6) for t in tl]   # long titles wrap to the panel
    fig, axs = _figure(PAGE_WIDTH, height * nr, ncols=nc, nrows=nr, squeeze=False)
    for i, (it, a) in enumerate(zip(items, axs.ravel())):
        k = {key: (_as_list(v, n, key)[i] if key in per_item else v) for key, v in kw.items()}
        draw(it, ax=a, title=tl[i], show=False, **k)
    for a in axs.ravel()[n:]:
        a.set_visible(False)
    fig.tight_layout()
    if show:
        plt.show()
    return axs.ravel()


def density_map(adata, dm, panels=MAP_PANELS, alpha: float = 0.05, group_key: str | None = "cell_type", basis: str = "X_umap",
                outline: bool = True, label_panels: str = "first", z_floor: float = 2.326, ax=None, titles=None, show: bool = True):
    """The density map (R: `plotDensityMap()`), one panel per entry of `panels`, each with the cell types labeled
    and the outline of the regions where the cells at adjusted p < `alpha` are the majority.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the embedding in ``obsm[basis]``.
    dm : DensityMap or list of DensityMap
        Result of ``tl.density_map()``; its ``cells`` table is aligned to ``adata.obs_names``. A list draws the maps in one figure: with
        one panel each, side by side (three to a row); with several, one row per map. `adata` (e.g. models fitted on different
        subsets of the cells), `basis`, `group_key` and `titles` then take one value per map (`titles`: one title per map), and
        the cell types are labeled on the first map only unless `group_key` is a list.
    panels : str or sequence of str, default ("effect", "z", "z_adj")
        Panels to draw, in order, one or more of "effect" (the density change, log2 fold change),
        "z" (the unadjusted z-score against the pooled null) and "z_adj" (the adjusted z-score).
    alpha : float, default 0.05
        Adjusted p-value (``cells["q"]``) below which a cell counts as significant for the outline.
    group_key : str or None, default "cell_type"
        Column of ``adata.obs`` whose labels (the cell types) are written on the panels; None: no labels.
    basis : str, default "X_umap"
        Key of ``adata.obsm`` with the coordinates.
    outline : bool, default True
        Outline the regions where the significant cells are the majority (see `significance_contours()`).
    label_panels : {"first", "all"}, default "first"
        Label the cell types on the first panel only, or on every panel.
    z_floor : float, default 2.326
        Smallest half-range of the z panels' color scale (R: ``z.floor = qnorm(0.99)``): the colors saturate only beyond it, so
        a map without signal stays pale.
    ax : matplotlib.axes.Axes or sequence of them, optional
        Axes to draw into, one per panel (e.g. to put two maps side by side); None: a new figure.
    titles : dict or sequence of str, optional
        Panel titles replacing the defaults, by panel name or in the order of `panels`.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes
        One axes per panel, in the order of `panels`.
    """
    if isinstance(dm, (list, tuple)):
        return _map_list(adata, dm, density_map, panels, titles, basis, group_key, ax, show, alpha=alpha, outline=outline, label_panels=label_panels, z_floor=z_floor)
    c = dm.cells.reindex(adata.obs_names)
    return _map_panels(adata, c, panels, alpha, group_key, basis, outline, show,
                       effect_kw=dict(column="effect", colorbar_label="log2 FC"),
                       z_kw={"z": dict(colorbar_label="z (pooled)"), "z_adj": dict(colorbar_label="z (adj.)")},
                       titles={"effect": "density change (log2 FC)", "z": "z-score (pooled null)", "z_adj": "adjusted z-score"}, label_panels=label_panels,
                       z_floor=z_floor, ax=ax, panel_titles=titles)


def shift_map(adata, sm, panels=MAP_PANELS, alpha: float = 0.05, group_key: str | None = "cell_type", basis: str = "X_umap",
              outline: bool = True, label_panels: str = "first", z_floor: float = 2.326, ax=None, titles=None, show: bool = True):
    """The expression-shift map (R: `plotShiftMap()`), one panel per entry of `panels`, each with the cell types
    labeled and the outline of the regions where the cells at adjusted p < `alpha` are the majority.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the embedding in ``obsm[basis]``.
    sm : ShiftMap or list of ShiftMap
        Result of ``tl.shift_map()``; its ``cells`` table is aligned to ``adata.obs_names``. A list draws the maps in one figure: with
        one panel each, side by side (three to a row); with several, one row per map. `adata` (e.g. models fitted on different
        subsets of the cells), `basis`, `group_key` and `titles` then take one value per map (`titles`: one title per map), and
        the cell types are labeled on the first map only unless `group_key` is a list.
    panels : str or sequence of str, default ("effect", "z", "z_adj")
        Panels to draw, in order, one or more of "effect" (the shift magnitude),
        "z" (the unadjusted z-score against the pooled null) and "z_adj" (the adjusted z-score).
    alpha : float, default 0.05
        Adjusted p-value (``cells["q"]``) below which a cell counts as significant for the outline.
    group_key : str or None, default "cell_type"
        Column of ``adata.obs`` whose labels (the cell types) are written on the panels; None: no labels.
    basis : str, default "X_umap"
        Key of ``adata.obsm`` with the coordinates.
    outline : bool, default True
        Outline the regions where the significant cells are the majority (see `significance_contours()`).
    label_panels : {"first", "all"}, default "first"
        Label the cell types on the first panel only, or on every panel.
    z_floor : float, default 2.326
        Smallest half-range of the z panels' color scale (R: ``z.floor = qnorm(0.99)``): the colors saturate only beyond it, so
        a map without signal stays pale.
    ax : matplotlib.axes.Axes or sequence of them, optional
        Axes to draw into, one per panel (e.g. to put two maps side by side); None: a new figure.
    titles : dict or sequence of str, optional
        Panel titles replacing the defaults, by panel name or in the order of `panels`.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes
        One axes per panel, in the order of `panels`.
    """
    if isinstance(sm, (list, tuple)):
        return _map_list(adata, sm, shift_map, panels, titles, basis, group_key, ax, show, alpha=alpha, outline=outline, label_panels=label_panels, z_floor=z_floor)
    c = sm.cells.reindex(adata.obs_names)
    zk = dict(symmetric=False, vmin=0)
    return _map_panels(adata, c, panels, alpha, group_key, basis, outline, show,
                       effect_kw=dict(column="shift", symmetric=False, cmap=_cmap(["#ffffcc", "#fed976", "#fd8d3c", "#e31a1c", "#800026"], "ylorrd"), colorbar_label="shift"),
                       z_kw={"z": dict(colorbar_label="z (pooled)", **zk), "z_adj": dict(colorbar_label="z (adj.)", **zk)},
                       titles={"effect": "expression shift", "z": "z-score (pooled null)", "z_adj": "adjusted z-score"}, label_panels=label_panels,
                       z_floor=z_floor, ax=ax, panel_titles=titles)


def map_summary(adata, m, group_key: str = "cell_type", alpha: float = 0.05) -> pd.DataFrame:
    """Per cell type of a density or shift map: the cells tested, the share called at adjusted p < `alpha`, the
    median effect, and the group test stored with the map (the group's mean statistic against its relabeled values).

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the groups in ``obs[group_key]``.
    m : DensityMap or ShiftMap
        Result of ``tl.density_map()`` or ``tl.shift_map()``.
    group_key : str, default "cell_type"
        Column of ``adata.obs`` with the groups (cell types) to summarize over.
    alpha : float, default 0.05
        Adjusted p-value below which a cell counts as significant in ``frac_significant``.

    Returns
    -------
    pandas.DataFrame (rows = groups)
        Columns ``n_cells`` (cells with a finite adjusted p), ``frac_significant``, ``median_effect`` and, when the map holds a
        group test, ``p`` (permutation p) and ``padj`` (BH across groups);
        sorted by ``p``, else by decreasing ``frac_significant``.
    """
    c = m.cells.reindex(adata.obs_names); g = adata.obs[group_key].astype(str).to_numpy()
    eff = c["effect"] if "effect" in c.columns else c["shift"]
    d = pd.DataFrame({"group": g, "q": c["q"].to_numpy(), "effect": eff.to_numpy()})
    out = d.groupby("group").agg(n_cells=("q", lambda x: int(np.isfinite(x).sum())), frac_significant=("q", lambda x: float(np.mean(x < alpha))),
                                 median_effect=("effect", "median"))
    gt = m.scan.group_test[_map_scale_index(m)] if getattr(m.scan, "group_test", None) else None
    if isinstance(gt, pd.DataFrame) and len(gt):
        gt = gt.set_index("group"); out["p"] = gt["p.perm"].reindex(out.index); out["padj"] = gt["padj"].reindex(out.index)
    return out.sort_values("p" if "p" in out.columns else "frac_significant", ascending="p" in out.columns)


def map_summary_plot(adata, m, group_key: str = "cell_type", alpha: float = 0.05, signed: bool | None = None, title: str | None = None, ax=None,
                     show: bool = True):
    """The per-cell-type test of a map as R draws it (`plotClusterFreeSummary()`): -log10 of the group p-value
    (signed by the direction of the median effect for a density map), blue where significant after BH across the cell types,
    labeled with the share of cells called at adjusted p < `alpha`.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the groups in ``obs[group_key]``.
    m : DensityMap or ShiftMap, or a list of them
        Result of ``tl.density_map()`` or ``tl.shift_map()``, computed with the cell types as groups
        (it must hold the group test). A list draws the maps' summaries side by side in one figure, `title` then one title per map.
    group_key : str, default "cell_type"
        Column of ``adata.obs`` with the groups (cell types).
    alpha : float, default 0.05
        Threshold for both the BH-adjusted group p-value (blue bars) and the per-cell adjusted p-value (the percentage labels).
    signed : bool, optional
        Sign each bar by the direction of the group's median effect; None: signed for a density map, unsigned for a shift map.
    title : str, optional
        Panel title, top left; None: no title.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    if isinstance(m, (list, tuple)):
        n = max(len(map_summary(adata, r, group_key, alpha)) for r in m)
        return _chart_list(m, lambda r, **k: map_summary_plot(adata, r, **k), title, min(0.22 * n + 1.3, MAX_HEIGHT), show, group_key=group_key, alpha=alpha, signed=signed)
    plt = _plt(); s = map_summary(adata, m, group_key, alpha)
    if "p" not in s.columns:
        raise ValueError("the map holds no group test: compute it with the cell types as groups")
    s = s[np.isfinite(s["p"])]
    if signed is None:
        signed = "effect" in m.cells.columns
    val = -np.log10(s["p"]) * (np.sign(s["median_effect"]).replace(0, 1) if signed else 1); s = s.assign(val=val).sort_values("val")
    if ax is None:
        ax = _figure(5.2, 0.22 * len(s) + 1.3)[1]
    col = np.where(s["padj"] < alpha, "#2a7ad5", "#b3b3b3")
    ax.barh(s.index, s["val"], color=col, height=0.7)
    for i, (v, f) in enumerate(zip(s["val"], s["frac_significant"])):
        ax.text(v + (0.03 if v >= 0 else -0.03) * max(1, np.nanmax(np.abs(s["val"]))), i, f"{100 * f:.0f}%", va="center", ha="left" if v >= 0 else "right", fontsize=7, color="0.3")
    lim = np.nanmax(np.abs(s["val"])) * 1.25 if len(s) else 1
    ax.set_xlim(-lim if signed else 0, lim); ax.axvline(0, color="0.4", lw=0.6)
    ax.set_xlabel(("signed " if signed else "") + "-log10 p (group permutation test)", fontsize=9); ax.tick_params(labelsize=8)
    from matplotlib.patches import Patch
    ax_h = ax.figure.get_figheight() * ax.get_position().height   # the legend 0.6 inch below the axes, whatever their height
    ax.legend([Patch(color="#b3b3b3"), Patch(color="#2a7ad5")], ["n.s.", "significant"], title=f"BH across groups, {100 * alpha:g}%", fontsize=7, title_fontsize=8,
              frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.6 / max(ax_h, 0.5)), ncol=2)
    ax.grid(axis="x", color="0.92"); ax.set_axisbelow(True)
    if title:
        ax.set_title(title, loc="left", fontsize=10)
    if show:
        plt.tight_layout(); plt.show()
    return ax


def _bars(values: pd.Series, se: pd.Series | None, significant: pd.Series, xlabel: str, ax=None, show: bool = True, order: str = "loading"):
    plt = _plt()
    if order not in ("loading", "magnitude"):
        raise ValueError("order must be 'loading' or 'magnitude'")
    o = values.sort_values() if order == "loading" else values.reindex(values.abs().sort_values().index)   # the largest on top
    ax = ax or _figure(7, ROW * len(o) + 1)[1]
    ax.barh(o.index, o.to_numpy(), xerr=None if se is None else se.reindex(o.index).to_numpy(), color=np.where(significant.reindex(o.index).to_numpy(), "#d73027", "grey"))
    ax.axvline(0, color="black", lw=0.5); ax.set_xlabel(xlabel)
    if show:
        plt.show()
    return ax


def _effect_dots(ax, d: pd.DataFrame, pal: dict, xlabel: str, sig_label: str, p_label: str = "padj", show_pvals: bool = True,
                 null_label: str | None = None, interval_label: str | None = None, other: float | None = None, other_label: str = "",
                 labels=None, note=None):
    """R's effect dot plot (plotCodaLoadings, plotShiftMagnitudes): rows of `d` bottom to top with `value`, `lo`/`hi` (the
    interval), `nlo`/`nhi` (the null band), `p_show`, `sig`; points in the row's color, filled when significant."""
    from matplotlib.lines import Line2D
    y = np.arange(len(d)); ax.axvline(0, color="0.7", lw=0.8, zorder=1)
    row_pt = 72 * ax.figure.get_figheight() * ax.get_position().height / max(len(d) + 1.5, 1)   # points per row: bands and dots fit the rows
    band = float(np.clip(0.55 * row_pt, 3, 9)); dot = float(np.clip((0.5 * row_pt) ** 2, 16, 55))
    has_other = other is not None and abs(other) > 1e-8
    if has_other:   # the other frame's zero, named in the legend
        ax.axvline(other, color="0.55", lw=0.8, ls=(0, (3, 3)), zorder=1)
    has_null = null_label is not None and np.isfinite(d["nlo"]).any(); has_int = interval_label is not None and np.isfinite(d["lo"]).any()
    if has_null:
        ax.hlines(y, d["nlo"], d["nhi"], color="0.88", lw=band, zorder=1)
    if has_int:
        ok = np.isfinite(d["lo"]).to_numpy()
        ax.errorbar(d["value"][ok], y[ok], xerr=[(d["value"] - d["lo"])[ok], (d["hi"] - d["value"])[ok]], fmt="none", ecolor="0.3", elinewidth=0.9, capsize=3, zorder=2)
    for yi, (ct, row) in zip(y, d.iterrows()):
        c = pal.get(ct, "0.3")
        if np.isfinite(row["value"]):
            ax.scatter(row["value"], yi, s=dot, color=c if row["sig"] else "white", edgecolors=c, linewidths=1.4, zorder=3)
        elif note is not None:
            ax.text(0, yi, "  " + note, fontsize=7, color="0.45", style="italic", va="center")
    ax.set_yticks(y); ax.set_yticklabels(labels if labels is not None else list(d.index), fontsize=8.5)
    ax.set_ylim(-0.9, len(d) - 0.3 + (0.6 if show_pvals else 0))
    vals = np.r_[0, other if other is not None else 0, d["value"], d["lo"] if has_int else [], d["hi"] if has_int else [], d["nlo"] if has_null else [],
                 d["nhi"] if has_null else []].astype(float)
    vals = vals[np.isfinite(vals)]; lo, hi = vals.min(), vals.max(); span = (hi - lo) or 1.0
    if show_pvals:   # a column right of the panel (in axes coordinates), so the layout keeps room for it on any panel width
        import matplotlib.transforms as mtrans
        tr = mtrans.blended_transform_factory(ax.transAxes, ax.transData)
        for yi, pv in zip(y, d["p_show"]):
            if np.isfinite(pv):
                ax.text(1.02, yi, f"{pv:.2g}", fontsize=7, color="0.35", va="center", transform=tr, clip_on=False)
        ax.text(1.02, len(d) - 0.2, p_label, fontsize=7, color="0.35", style="italic", va="center", transform=tr, clip_on=False)
    ax.set_xlim(lo - 0.04 * span, hi + 0.04 * span)
    if ax.figure.get_figwidth() * ax.get_position().width <= 5.5 and len(xlabel) > 45:   # a narrow panel: the short form of a long label
        xlabel = xlabel.split(" (")[0]
    ax.set_xlabel(xlabel, fontsize=9.5); ax.tick_params(axis="x", labelsize=8); ax.grid(axis="x", color="0.93"); ax.set_axisbelow(True)
    h = [Line2D([], [], marker="o", ls="", color="0.25", markersize=7), Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="0.25", markersize=7)]
    lab = [sig_label, "not significant"]
    if has_null:
        h.append(Line2D([], [], color="0.88", lw=8)); lab.append(null_label)
    if has_int:
        h.append(Line2D([], [], color="0.3", lw=1)); lab.append(interval_label)
    if has_other:
        h.append(Line2D([], [], color="0.45", lw=0.8, ls=(0, (3, 3)))); lab.append(other_label)
    ax_h = ax.figure.get_figheight() * ax.get_position().height   # the legend 0.65 inch below the axes, whatever their height
    ax_w = ax.figure.get_figwidth() * ax.get_position().width       # a narrow panel (charts side by side): the legend in two columns
    ax.legend(h, lab, fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.65 / max(ax_h, 0.5)), ncol=min(len(h), 3) if ax_w > 5.5 else 2 if ax_w > 4 else 1)


def composition(comp, alpha: float = 0.05, order: str = "loading", center: str = "reference", interval: str = "jackknife", show_null: bool = True,
                show_pvals: bool = True, palette_: dict | None = None, title: str | None = None, ax=None, show: bool = True):
    """The composition loadings as R draws them (`plotCodaLoadings()`): one point per cell type (log2), filled
    where the adjusted p-value of the composition test is below `alpha`, with an interval, the grey band of 95 % of the null
    loadings from the relabelings, and the adjusted p-values on the right.

    Parameters
    ----------
    comp : Composition or list of Composition
        Result of ``tl.composition()``; a list draws the results side by side in one figure, `title` then one title per result.
    alpha : float, default 0.05
        Adjusted p-value at or below which a point is filled.
    order : {"loading", "magnitude", "pvalue"}, default "loading"
        Row order, bottom to top: by the loading, by its absolute value (the largest on top) or by the p-value
        (the smallest on top).
    center : {"reference", "none"}, default "reference"
        "reference": loadings relative to the reference block (the largest set of cell types unchanged among themselves, marked
        "(ref)"; the geometric mean of all cell types is the dashed line); "none": relative to the geometric mean.
    interval : str, default "jackknife"
        "jackknife": the 95 % interval from the leave-one-sample-out refits (the model interval when the result has none);
        "model": the model-based 95 % interval; "none": no interval.
    show_null : bool, default True
        Draw the grey band of 95 % of the loadings over the relabelings.
    show_pvals : bool, default True
        Write the adjusted p-values on the right.
    palette_ : dict of str to color, optional
        Cell type -> color; None: ``palette()`` of the cell types, so that the colors match the other plots.
    title : str, optional
        Panel title, top left; None: no title.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    from scipy.stats import t as tdist
    plt = _plt(); ln2 = np.log(2)
    if order not in ("loading", "magnitude", "pvalue"):
        raise ValueError("order must be 'loading', 'magnitude' or 'pvalue'")
    if center not in ("reference", "none"):
        raise ValueError("center must be 'reference' or 'none'")
    check_choice("interval", interval, ("jackknife", "model", "none"))
    if isinstance(comp, (list, tuple)):
        return _chart_list(comp, composition, title, max(ROW * len(c.loadings) + 1.9 for c in comp), show, alpha=alpha, order=order, center=center,
                           interval=interval, show_null=show_null, show_pvals=show_pvals, palette_=palette_)
    l = comp.loadings; cts = list(l.index); ref = [c for c in (comp.reference or []) if c in cts]
    off = float(l[ref].mean()) if ref else 0.0; shift = -off if center == "reference" else 0.0
    d = pd.DataFrame({"value": (l + shift) / ln2, "p_show": comp.p_adjusted.reindex(cts), "reference": [c in ref for c in cts]}, index=cts)
    d["sig"] = np.isfinite(d["p_show"]) & (d["p_show"] <= alpha)
    d["lo"] = d["hi"] = np.nan; int_lab = None
    if interval == "jackknife" and comp.loo is not None:
        jk = comp.jackknife_interval(center if ref else "none"); d["lo"] = jk["lo"] / ln2; d["hi"] = jk["hi"] / ln2; int_lab = "jackknife 95 % interval"
    elif interval in ("jackknife", "model"):
        se = comp.se_reference if center == "reference" and comp.se_reference is not None else comp.se
        tq = tdist.ppf(0.975, comp.df); d["lo"] = d["value"] - tq * se / ln2; d["hi"] = d["value"] + tq * se / ln2; int_lab = "model 95 % interval"
    d["nlo"] = d["nhi"] = np.nan
    if show_null and comp.null_loadings is not None:
        q = comp.null_loadings.loc[cts].quantile([0.025, 0.975], axis=1).T; d["nlo"] = (q[0.025] + shift) / ln2; d["nhi"] = (q[0.975] + shift) / ln2
    key = {"loading": d["value"], "magnitude": d["value"].abs(), "pvalue": -d["p_show"].fillna(1)}[order]
    d = d.loc[key.sort_values(kind="stable").index]
    pal = palette_ or palette(sorted(comp.counts.columns) if comp.counts is not None else cts)
    if ax is None:
        ax = _figure(8.0, ROW * len(d) + 1.9)[1]
    other = (-off if center == "reference" else off) / ln2 if ref else None
    _effect_dots(ax, d, pal, f"loading (log2)   (<- {comp.levels[0]}   |   {comp.levels[1]} ->)", f"padj < {alpha:g}", show_pvals=show_pvals,
                 null_label="null: 95 % of permutations" if show_null else None, interval_label=int_lab, other=other,
                 other_label="geometric mean (all types)" if center == "reference" else "reference cell types", labels=[f"{c} (ref)" if r else c for c, r in zip(d.index, d["reference"])])
    if title:
        ax.set_title(title, loc="left", fontsize=10)
    if show:
        plt.tight_layout(); plt.show()
    return ax


def expression_shifts(res, gsd=None, effect: str = "shift", alpha: float = 0.05, order: str = "magnitude", show_null: bool = True, show_ci: bool = True,
                      show_pvals: bool = True, show_genes: bool | None = None, gene_fdr: float = 0.1, palette_: dict | None = None, title: str | None = None,
                      ax=None, show: bool = True):
    """The expression shift per cell type as R draws it (`plotExpressionShifts()`): the distance model's
    normalized shift (or dispersion change) as a point in the cell-type color, the grey band of 95 % of its values over the
    relabelings, the jackknife 95 % interval, and the adjusted p-values. With `gsd` the shift's significance and p-values are
    gsd's, as in R, and a margin counts the genes changed per cell type. A gsd result alone draws its statistic per cell type.

    Parameters
    ----------
    res : ExpressionShifts or GsdShifts, or a list of them
        Result of ``tl.expression_shifts(..., statistic="distance")``; or a gsd result (``tl.expression_shifts()`` with the
        default ``statistic="gsd"``) alone, which draws the gsd statistic and ignores `gsd`, `effect`, `show_null`, `show_ci`,
        `show_genes`, `gene_fdr` and `title`. A list draws the results side by side in one figure (without the gene margin);
        `gsd` and `title` then take one value per result.
    gsd : GsdShifts or list of GsdShifts, optional
        Result of ``tl.expression_shifts(..., statistic="gsd")`` on the same model; its adjusted p-values replace the distance
        model's (with ``effect="shift"`` only). None: the distance model's own p-values.
    effect : {"shift", "var"}, default "shift"
        "shift": the normalized shift (distance between the condition means over the within-group spread); "var": the dispersion
        change, log2(s.alt / s.ref).
    alpha : float, default 0.05
        Adjusted p-value below which a point is filled.
    order : {"magnitude", "significance"}, default "magnitude"
        "magnitude": rows by the effect (by its absolute value for "var"), the largest on top; "significance": significant
        cell types on top, by p-value.
    show_null : bool, default True
        Draw the grey band of 95 % of the effect over the relabelings.
    show_ci : bool, default True
        Draw the jackknife 95 % interval.
    show_pvals : bool, default True
        Write the adjusted p-values on the right.
    show_genes : bool, optional
        Add a margin with the number of genes at gene-level FDR `gene_fdr` per cell type (needs `gsd`, and a new figure, i.e.
        ``ax=None``); None: when `gsd` is given and ``effect="shift"``.
    gene_fdr : float, default 0.1
        BH-adjusted gene-level p-value below which a gene counts in the margin.
    palette_ : dict of str to color, optional
        Cell type -> color; None: ``palette()`` of the cell types, so that the colors match the other plots.
    title : str, optional
        Panel title, top left; None: no title.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes of the effect plot (not of the gene margin).
    """
    from scipy.stats import norm
    import warnings
    plt = _plt()
    check_choice("order", order, ("magnitude", "significance"))
    check_choice("effect", effect, ("shift", "var"))
    if isinstance(res, (list, tuple)):
        def n_types(r):   # rows of the chart: the distance model's cell types, or the gsd result's
            w = getattr(r, "wide", None)
            return int(w["celltype"].nunique()) if w is not None and len(w) else len(r.results)
        rows = max(n_types(r) for r in res)
        return _chart_list(res, expression_shifts, title, ROW * rows + 1.9, show, per_item=("gsd",), gsd=gsd, effect=effect, alpha=alpha, order=order,
                           show_null=show_null, show_ci=show_ci, show_pvals=show_pvals, show_genes=False, gene_fdr=gene_fdr, palette_=palette_)
    if not hasattr(res, "wide"):   # a gsd result alone: its statistic per cell type
        changed = [a for a, v, d0 in [("effect", effect, "shift"), ("show_null", show_null, True), ("show_ci", show_ci, True), ("show_genes", show_genes, None),
                                     ("gene_fdr", gene_fdr, 0.1)] if v != d0 and not (a == "show_genes" and v is False)]
        if changed:   # R keeps gsd and the distance model in one result; here the gsd result has no band, interval or dispersion effect
            warnings.warn(f"{', '.join(changed)} ignored for a gsd result alone: pass the distance-model result with gsd=", stacklevel=2)
        g = res.results.set_index("celltype")
        d = pd.DataFrame({"value": g["statistic"], "p_show": g["padj"], "lo": np.nan, "hi": np.nan, "nlo": np.nan, "nhi": np.nan}); d["sig"] = d["p_show"] < alpha
        d = d.loc[(d["value"] if order == "magnitude" else -d["p_show"]).sort_values(kind="stable").index]
        ax = ax or _figure(7.5, ROW * len(d) + 1.8)[1]
        _effect_dots(ax, d, palette_ or palette(_all_types(res, d.index)), "gsd statistic", f"gsd padj < {alpha:g}", show_pvals=show_pvals)
        if title:
            ax.set_title(title, loc="left", fontsize=10)
        if show:
            plt.tight_layout(); plt.show()
        return ax
    if effect not in ("shift", "var"):
        raise ValueError("effect must be 'shift' or 'var'")
    if res.wide is None or not len(res.wide):
        if gsd is None or effect != "shift":
            raise ValueError("no cell type was tested by the distance model (see res.skipped)")
        # no cell type with enough cells for the distance model: the gsd p-values, each cell type "size n/a" (as R)
        cols = ["s.ref", "s.alt", "shift.norm", "se.shift", "null.shift.lo", "null.shift.hi", "padj.shift"]
        w = pd.DataFrame(np.nan, index=pd.Index(gsd.results["celltype"], name="celltype"), columns=cols)
    else:
        w = res.wide.set_index("celltype")
    S = w["s.ref"] + w["s.alt"]
    if effect == "shift":
        val = w["shift.norm"]; se = w["se.shift"] / S; nlo, nhi = w.get("null.shift.lo"), w.get("null.shift.hi")
        xlab = "normalized shift (distance between condition means / within-group spread)"
    else:
        val = w["var.norm"]; se = w["se.var"] / (4 * np.log(2)) * (1 / w["s.alt"] + 1 / w["s.ref"]); nlo, nhi = w.get("null.var.lo"), w.get("null.var.hi")
        xlab = "dispersion change, log2(s.alt / s.ref)"
    d = pd.DataFrame({"value": val, "lo": val - 1.96 * se, "hi": val + 1.96 * se, "nlo": np.nan if nlo is None else nlo, "nhi": np.nan if nhi is None else nhi,
                      "p_show": w.get(f"padj.{effect}", pd.Series(np.nan, index=w.index))})
    use_gsd = gsd is not None and effect == "shift"
    if use_gsd:
        g = gsd.results.set_index("celltype"); d = d.reindex(d.index.union(g.index)); d["p_show"] = g["padj"].reindex(d.index)
    d["sig"] = np.isfinite(d["p_show"]) & (d["p_show"] < alpha); nomag = ~np.isfinite(d["value"]) & np.isfinite(d["p_show"])
    d = d[np.isfinite(d["value"]) | nomag]
    key = d["value"].abs() if effect == "var" else d["value"]
    if order == "magnitude":
        d = d.assign(_k=key.fillna(-np.inf), _m=np.isfinite(d["value"])).sort_values(["_m", "_k"], kind="stable").drop(columns=["_k", "_m"])
    else:
        d = d.assign(_s=d["sig"], _p=-d["p_show"].fillna(1), _k=key.fillna(-np.inf)).sort_values(["_s", "_p", "_k"], kind="stable").drop(columns=["_s", "_p", "_k"])
    pal = palette_ or palette(_all_types(res, w.index.union(d.index)))
    counts = None
    if show_genes is None:
        show_genes = use_gsd and ax is None
    elif show_genes and ax is not None:   # the margin needs its own axes next to the plot
        warnings.warn("show_genes needs a new figure (ax=None): the gene margin is not drawn", stacklevel=2)
    if show_genes and gsd is not None and gsd.genes:
        from .composition import bh_adjust
        counts = pd.Series({k: int(np.sum(bh_adjust(2 * norm.sf(np.abs(v["z"].to_numpy()))) < gene_fdr)) for k, v in gsd.genes.items()})
    if ax is None:
        if counts is not None:
            fig, axs = _figure(9.5, ROW * len(d) + 1.9, ncols=2, nrows=1, gridspec_kw=dict(width_ratios=[1, 0.17], wspace=0.14)); ax, axg = axs   # the gap holds the p-value column
        else:
            ax = _figure(8.0, ROW * len(d) + 1.9)[1]; axg = None
    else:
        axg = None
    _effect_dots(ax, d, pal, xlab, f"{'gsd ' if use_gsd else ''}padj < {alpha:g}", show_pvals=show_pvals, null_label="noise: 95 % of relabelings" if show_null else None,
                 interval_label="jackknife 95 % interval" if show_ci else None, note="size n/a")
    if axg is not None:
        n = counts.reindex(d.index).to_numpy(dtype=float); y = np.arange(len(d))
        axg.barh(y, np.sqrt(np.nan_to_num(n)), color=np.where(d["sig"], "0.75", "white"), edgecolor="0.3", lw=0.4, height=0.6)
        for yi, v in zip(y, n):
            if np.isfinite(v):
                axg.text(0.02 * np.sqrt(np.nanmax(n) or 1), yi, f"{v:.0f}", fontsize=7, va="center")
        axg.set_ylim(ax.get_ylim()); axg.set_yticks([]); mx = np.nanmax(n) if np.isfinite(n).any() else 1
        tk = [t for t in np.unique(np.round(np.linspace(0, mx, 3), -1 if mx > 50 else 0)) if t <= mx]
        axg.set_xticks(np.sqrt(tk)); axg.set_xticklabels([f"{t:.0f}" for t in tk], fontsize=7)
        axg.set_xlabel(f"genes, FDR {100 * gene_fdr:g} %\n(grey: significant)", fontsize=7)
    if title:
        ax.set_title(title, loc="left", fontsize=10)
    if show:
        plt.show()
    return ax


def _sample_groups(res, sample_meta: pd.DataFrame, variable: str | None):
    """The tested variable per sample (a categorical in the design's level order, or numbers) and its name."""
    des = res.design; var = variable or des.tested; g = sample_meta[var]
    if variable is None and des.target is not None:
        g = pd.Series(pd.Categorical(g.astype(str), categories=[des.reference, des.target]), index=sample_meta.index)
    elif not pd.api.types.is_numeric_dtype(g):
        g = pd.Series(pd.Categorical(g.astype(str)), index=sample_meta.index)
    return g, var


def sample_influence(res, sample_meta: pd.DataFrame, effect: str = "shift", normalized: bool = True, variable: str | None = None, ax=None, show: bool = True):
    """The influence of single samples on the distance model's effect per cell type, as R draws it
    (`plotSampleInfluence()`): a samples x cell types heatmap of the change of the effect when the sample is left out, samples
    ordered by group and by their mean influence, grey where the sample is not in the cell type's estimate, the group in the
    first column.

    Parameters
    ----------
    res : ExpressionShifts
        Result of ``tl.expression_shifts(..., statistic="distance")`` with the influence computed (the default).
    sample_meta : pandas.DataFrame (rows = samples)
        The sample table (e.g. ``tl.sample_table()``), with the tested variable and `variable` as columns.
    effect : {"shift", "var", "total"}, default "shift"
        Which effect's influence to draw.
    normalized : bool, default True
        Express the change in standard errors of the cell type's effect; False: in the effect's own units.
    variable : str, optional
        Column of `sample_meta` that groups the samples; None: the model's tested variable, its two levels in the design's order
        (reference first).
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    from matplotlib.colors import TwoSlopeNorm
    plt = _plt()
    if res.influence is None or effect not in res.influence:
        raise ValueError(f"no {effect!r} influence in the result (run the distance model with influence)")
    m = res.influence[effect].copy()
    if normalized:
        se = res.wide.set_index("celltype")[f"se.{effect}"].reindex(m.columns).replace(0, np.nan); m = m / se
    g, var = _sample_groups(res, sample_meta, variable); g = g.reindex(m.index)
    order = list(m.abs().mean(axis=1).sort_values(ascending=False, kind="stable").index)   # bottom to top, as R: by group, then the largest influence first
    if g.notna().any():
        key = (lambda x: (float(g[x]) if pd.notna(g[x]) else np.inf)) if pd.api.types.is_numeric_dtype(g) else (lambda x: str(g[x]) if pd.notna(g[x]) else "~")
        order = sorted(order, key=key)
    m = m.loc[order]
    if ax is None:
        ax = _figure(min(0.4 * m.shape[1] + 3.6, 12.0), min(0.25 * m.shape[0] + 1.8, 9.0))[1]
    lim = float(np.nanmax(np.abs(m.to_numpy()))) or 1.0
    cm = _cmap(["#2166ac", "white", "#b2182b"], "infl").with_extremes(bad="0.8")
    im = ax.imshow(np.ma.masked_invalid(m.to_numpy()), aspect="auto", cmap=cm, norm=TwoSlopeNorm(0, -lim, lim), extent=(0.5, m.shape[1] + 0.5, -0.5, m.shape[0] - 0.5), origin="lower")
    num = pd.api.types.is_numeric_dtype(g)
    if num:
        sc = ax.scatter(np.zeros(len(m)), np.arange(len(m)), c=g.reindex(m.index).to_numpy(dtype=float), cmap="Spectral_r", marker="s", s=40)
    else:
        pal = palette(list(g.cat.categories)); ax.scatter(np.zeros(len(m)), np.arange(len(m)), c=[pal.get(x, "0.5") for x in g.reindex(m.index)], marker="s", s=40)
        from matplotlib.lines import Line2D
        ax.legend([Line2D([], [], marker="s", ls="", color=pal[c]) for c in pal], list(pal), title=var, fontsize=7.5, title_fontsize=8, frameon=False,
                  loc="upper left", bbox_to_anchor=(1.18, 1.0))
    ax.set_xlim(-0.6, m.shape[1] + 0.5); ax.set_xticks(np.arange(1, m.shape[1] + 1)); ax.set_xticklabels(m.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(m))); ax.set_yticklabels(m.index if len(m) <= 60 else [""] * len(m), fontsize=7.5)
    cb = plt.colorbar(im, ax=ax, shrink=0.45, aspect=10, pad=0.02); cb.set_label(f"change in {effect}" + (" (SE units)" if normalized else ""), fontsize=8); cb.ax.tick_params(labelsize=7)
    sub = m.isna().to_numpy().any()
    ax.set_title(f"Influence of single samples on {effect}", loc="left", fontsize=10, pad=14 if sub else 6)
    if sub:
        ax.text(0, 1.01, "grey: sample not in the cell type's estimate", transform=ax.transAxes, fontsize=7, color="0.35", va="bottom")
    for sp in ax.spines.values():
        sp.set_color("0.4")
    if show:
        plt.tight_layout(); plt.show()
    return ax


def shift_detail(res, cell_type: str, sample_meta: pd.DataFrame, variable: str | None = None, label_samples: bool = True, show: bool = True):
    """One cell type's distance-model fit as R draws it (`plotExpressionShiftDetail()`): the samples on a
    classical MDS of the adjusted distances, the squared pair distances within each condition and between them (with the
    normalized effects; for a two-level grouping only), and the per-sample dispersion by group (leverage-corrected).

    Parameters
    ----------
    res : ExpressionShifts
        Result of ``tl.expression_shifts(..., statistic="distance")``.
    cell_type : str
        The cell type to draw (a key of ``res.fits``).
    sample_meta : pandas.DataFrame (rows = samples)
        The sample table (e.g. ``tl.sample_table()``), with the tested variable and `variable` as columns.
    variable : str, optional
        Column of `sample_meta` that groups the samples; None: the model's tested variable, its two levels in the design's order
        (reference first).
    label_samples : bool, default True
        Name the samples on the MDS panel (only with at most 40 samples).
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes
        The panels: MDS, pair distances (two-level grouping only) and dispersion.
    """
    plt = _plt(); f = res.fits[cell_type]; A = res.adjusted_distances[cell_type]; samples = list(A.index)
    D2 = A.to_numpy() ** 2 if res.settings.get("dist") == "l2" else A.to_numpy()
    g, var = _sample_groups(res, sample_meta, variable); g = g.reindex(samples); two = hasattr(g, "cat") and len(g.cat.categories) == 2
    pal = palette(list(g.cat.categories)) if hasattr(g, "cat") else {}
    n = len(samples); J = np.eye(n) - 1 / n; Bm = -0.5 * J @ np.maximum(D2, 0) @ J; w, V = np.linalg.eigh(Bm); o = np.argsort(w)[::-1][:2]
    X = V[:, o] * np.sqrt(np.maximum(w[o], 0))
    fig, ax = _figure(9.0, 3.9, ncols=3 if two else 2)
    cols = [pal.get(x, "0.3") for x in g] if pal else "0.3"
    ax[0].scatter(X[:, 0], X[:, 1], c=cols, s=50 if n <= 40 else 15, alpha=0.9 if n <= 100 else 0.7)
    if label_samples and n <= 40:
        for (x, y), sname, c in zip(X, samples, cols if pal else ["0.3"] * n):
            ax[0].annotate(sname, (x, y), xytext=(3, 3), textcoords="offset points", fontsize=7, color=c)
    ax[0].set_xlabel("MDS 1", fontsize=9); ax[0].set_ylabel("MDS 2", fontsize=9); ax[0].set_title("adjusted sample distances", loc="left", fontsize=10, pad=24)
    k = 1
    if two:
        a, b = list(g.cat.categories); iu = np.triu_indices(n, 1); gv = np.asarray(g.astype(str))
        kind = np.where(gv[iu[0]] == gv[iu[1]], np.where(gv[iu[0]] == a, f"within {a}", f"within {b}"), "between")
        groups = [f"within {a}", f"within {b}", "between"]; data = [D2[iu][kind == kk] for kk in groups]
        bp = ax[1].boxplot(data, widths=0.6, patch_artist=True, showfliers=False, medianprops=dict(color="0.15", lw=1.5))
        for patch, c in zip(bp["boxes"], [pal[a], pal[b], "0.4"]):
            patch.set_facecolor(c); patch.set_alpha(0.6)
        rng = np.random.default_rng(1)
        for i, dd in enumerate(data):
            ax[1].scatter(i + 1 + rng.uniform(-0.15, 0.15, len(dd)), dd, s=8, color="0.2", alpha=0.5, zorder=3)
        ax[1].set_xticks([1, 2, 3]); ax[1].set_xticklabels([x.replace("within ", "within\n") for x in groups], fontsize=8); ax[1].set_ylabel("adjusted squared distance", fontsize=9)
        wr = res.wide.set_index("celltype").loc[cell_type]
        ax[1].set_title("pair distances", loc="left", fontsize=10, pad=24)
        ax[1].text(0, 1.01, f"normalized (as in the results):\nshift {wr['shift.norm']:.2f}   var {wr['var.norm']:.2f}   total {wr['total.norm']:.2f}",
                   transform=ax[1].transAxes, fontsize=7, va="bottom"); k = 2
    v = pd.Series(f["v"], index=f["samples"]).reindex(samples); ok = np.isfinite(v.to_numpy())
    if hasattr(g, "cat"):
        levels = list(g.cat.categories); data = [v[(g == l).to_numpy() & ok].to_numpy() for l in levels]
        ax[k].boxplot(data, widths=0.6, showfliers=False, medianprops=dict(color="0.4", lw=1.5)); rng = np.random.default_rng(2)
        for i, (l, dd) in enumerate(zip(levels, data)):
            ax[k].scatter(i + 1 + rng.uniform(-0.15, 0.15, len(dd)), dd, s=25, color=pal.get(l, "0.3"), zorder=3)
        ax[k].set_xticks(range(1, len(levels) + 1)); ax[k].set_xticklabels(levels, fontsize=8)
    else:
        ax[k].scatter(g.to_numpy(dtype=float)[ok], v.to_numpy()[ok], s=20, color="0.3"); ax[k].set_xlabel(var, fontsize=9)
    ax[k].set_ylabel("per-sample dispersion", fontsize=9); ax[k].set_title("dispersion\n(leverage-corrected)", loc="left", fontsize=10, pad=6)
    for a_ in ax:
        a_.tick_params(labelsize=7.5); a_.grid(color="0.93"); a_.set_axisbelow(True)
    st = fig.suptitle(f"{cell_type}: {res.design.tested}" + (f": {res.design.target} vs {res.design.reference}" if res.design.target else ""), x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(); _align_titles(fig, ax, st)
    if show:
        plt.show()
    return ax


def predicted_composition(comp, alpha: float = 0.05, palette_: dict | None = None, ax=None, show: bool = True):
    """The fitted cell-type proportions at the two endpoints of the contrast with their 95 % intervals,
    as R draws them (`plotPredictedComposition()`): pale bars for the reference, full bars for the target, stars by the
    adjusted p-value of the composition test (``*`` below `alpha`, ``**`` below 0.01, ``***`` below 0.001).

    Parameters
    ----------
    comp : Composition
        Result of ``tl.composition()`` with a two-endpoint contrast (it must hold ``predicted``).
    alpha : float, default 0.05
        Adjusted p-value below which a cell type gets one star.
    palette_ : dict of str to color, optional
        Cell type -> color; None: ``palette()`` of the cell types, so that the colors match the other plots.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    from matplotlib.colors import to_rgba
    plt = _plt(); pr = comp.predicted
    if pr is None:
        raise ValueError("no predicted compositions in this result")
    cts = sorted(pr.index); pal = palette_ or palette(sorted(comp.counts.columns) if comp.counts is not None else cts)
    if ax is None:
        ax = _figure(min(max(5.0, 0.5 * len(cts) + 2.5), 16.0), 4.6)[1]
    x = np.arange(len(cts)); w = 0.4
    for i, ct in enumerate(cts):
        c = to_rgba(pal.get(ct, "0.4"))
        for j, (k, a) in enumerate((("baseline", 0.3), ("target", 1.0))):
            v = pr.loc[ct, k]; xx = x[i] + (j - 0.5) * w
            ax.bar(xx, v, width=w, color=(*c[:3], a), edgecolor="none")
            if f"{k}_lo" in pr.columns:
                ax.errorbar(xx, v, yerr=[[v - pr.loc[ct, f"{k}_lo"]], [pr.loc[ct, f"{k}_hi"] - v]], fmt="none", ecolor="0.3", elinewidth=0.8, capsize=3)
        pv = comp.p_adjusted.get(ct, np.nan)
        star = "***" if pv < 0.001 else "**" if pv < 0.01 else "*" if pv < alpha else ""
        if star:
            top = pr.loc[ct, "target_hi"] if "target_hi" in pr.columns else pr.loc[ct, "target"]
            ax.text(x[i] + 0.5 * w, top + 0.01, star, ha="center", va="bottom", fontsize=11)
    ax.set_xticks(x); ax.set_xticklabels(cts, rotation=45, ha="right", fontsize=8); ax.set_ylabel("predicted proportion", fontsize=9)
    ax.set_xlabel("cell type", fontsize=9); ax.tick_params(axis="y", labelsize=8); ax.grid(axis="y", color="0.93"); ax.set_axisbelow(True)
    from matplotlib.patches import Patch
    ref_l, tgt_l = comp.levels
    ax.legend([Patch(color="0.85"), Patch(color="0.35")], [ref_l, tgt_l], title="condition", fontsize=8, title_fontsize=8.5, frameon=False,
              loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.text(0, 1.01, "stars: FDR relative to the geometric mean of all cell types (* < 0.05, ** < 0.01, *** < 0.001); "
            "error bars: 95 % intervals of the fitted proportions", transform=ax.transAxes, ha="left", va="bottom", fontsize=7, color="0.3")
    if show:
        plt.tight_layout(); plt.show()
    return ax


def contrast_tree(comp, min_share: float = 0.05, alpha: float = 0.05, flip: bool = False, ax=None, show: bool = True):
    """The contrast tree as R draws it (`plotContrastTree()`): the sequential binary partition of the cell
    types that explains the compositional shift, leaves in the order of their loadings and colored by the reference-centered
    loading (log2); significant nodes (adjusted p at most `alpha`) drawn filled.

    Parameters
    ----------
    comp : Composition
        Result of ``tl.composition()`` (it must hold the contrast ``tree``).
    min_share : float in [0, 1], default 0.05
        Nodes explaining at least this share of the shift are labeled with the log2 ratio of their two sides and the share.
    alpha : float in (0, 1), default 0.05
        Adjusted p-value (BH over the nodes) at or below which a node is drawn filled (R: `plotContrastTree(alpha =)`).
    flip : bool, default False
        Rotate the tree: the cell types down the left side (labels horizontal), the root on the right (R: `flip = TRUE`).
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    from matplotlib.colors import TwoSlopeNorm
    P = (lambda x, y: (y, x)) if flip else (lambda x, y: (x, y))   # tree coordinates (leaf position, height) -> the axes
    plt = _plt(); t = comp.tree
    if t is None:
        raise ValueError("no contrast tree in this result")
    leaves = list(comp.loadings.sort_values(kind="stable").index); xl = {c: i for i, c in enumerate(leaves)}
    members = {int(r.node): r.plus.split(",") + r.minus.split(",") for r in t.itertuples()}
    max_depth = int(t["depth"].max()); pos = {}

    def height(node):   # leaves at 0; a node one above its highest child
        r = t.set_index("node").loc[node]; kids = t.loc[t["parent"] == node, "node"].tolist()
        return 1 + max([height(k) for k in kids], default=0)
    if ax is None:
        ax = _figure(7.5, 0.24 * len(leaves) + 1.2)[1] if flip else _figure(min(max(6.0, 0.5 * len(leaves) + 2), 13.0), 4.6)[1]
    for r in t.sort_values("depth", ascending=False).itertuples():
        node = int(r.node); h = height(node)
        sides = []
        for side in (r.minus.split(","), r.plus.split(",")):
            if len(side) == 1:
                sides.append((xl[side[0]], 0.0))
            else:
                kid = next(int(k.node) for k in t.itertuples() if k.parent == node and set(k.plus.split(",") + k.minus.split(",")) == set(side))
                sides.append(pos[kid])
        x = (sides[0][0] + sides[1][0]) / 2; pos[node] = (x, h)
        for sx, sy in sides:
            (ax0, ay0), (ax1, ay1), (ax2, ay2) = P(sx, sy), P(sx, h), P(x, h)
            ax.plot([ax0, ax1, ax2], [ay0, ay1, ay2], color="black", lw=1.1, solid_capstyle="butt")
        ax.scatter(*P(x, h), s=28, facecolor="black" if r.padj <= alpha else "white", edgecolor="black", zorder=3)
        if r.share >= min_share:   # above the node; flipped: to its right, above the line
            ax.text(*P(x, h + 0.08), f"{r.log2_ratio:+.2f}  {100 * r.share:.0f}%", ha="left" if flip else "center", va="bottom", fontsize=7.5, color="0.2")
    ref = set(comp.reference or []); off = comp.reference_mean
    v = (comp.loadings[leaves] - off) / np.log(2); lim = float(np.nanmax(np.abs(v))) or 1
    cm = _cmap(["#2166ac", "#f7f7f7", "#b2182b"], "tree")
    sc = ax.scatter(*P(np.arange(len(leaves)), np.full(len(leaves), -0.35)), c=v.to_numpy(), cmap=cm, norm=TwoSlopeNorm(0, -lim, lim), marker="s", s=280 if not flip else 160)
    names = [f"{c} (ref)" if c in ref else c for c in leaves]; top = max(h for _, h in pos.values())
    if flip:
        ax.set_yticks(range(len(leaves))); ax.set_yticklabels(names, fontsize=8); ax.set_xticks([]); ax.set_xlim(-0.7, top + 1.6)
        ax.set_ylim(-0.6, len(leaves) - 0.4)
    else:
        ax.set_xticks(range(len(leaves))); ax.set_xticklabels(names, rotation=90, fontsize=8); ax.set_yticks([]); ax.set_ylim(-0.7, top + 0.5)
    for s_ in (("bottom", "right", "top") if flip else ("left", "right", "top")):
        ax.spines[s_].set_visible(False)
    cb = plt.colorbar(sc, ax=ax, orientation="vertical", shrink=0.6, pad=0.01, aspect=15); cb.set_label("reference-centered\nloading (log2)", fontsize=8); cb.ax.tick_params(labelsize=7)   # beside: clear of the long labels
    if show:
        plt.tight_layout(); plt.show()
    return ax


def design_associations(meta: pd.DataFrame, covariates=None, test: str | None = None, ax=None, show: bool = True):
    """The associations among the covariates of the sample table as R draws them
    (`plotDesign("associations")`): bias-corrected Cramer's V for two factors, the correlation ratio for a factor and a number,
    ``|Spearman|`` for two numbers; values of at least 0.3 are written in the tiles.

    Parameters
    ----------
    meta : pandas.DataFrame (rows = samples)
        The sample table (e.g. ``tl.sample_table()``).
    covariates : sequence of str, optional
        Columns of `meta` to show; None: the columns usable as covariates (``design.usable_covariates()``).
    test : str, optional
        The tested variable: added first if not among `covariates`, its column framed. None: no frame.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    from .design import association_matrix, usable_covariates
    from matplotlib.patches import Rectangle
    plt = _plt(); cov = list(covariates) if covariates is not None else usable_covariates(meta)
    if test is not None and test not in cov:
        cov = [test] + cov
    A = association_matrix(meta, cov)
    if ax is None:
        ax = _figure(0.55 * len(cov) + 2.4, 0.45 * len(cov) + 1.4)[1]
    cm = _cmap(["#ffffff", "#f4a582", "#b2182b"], "assoc").with_extremes(bad="0.9")
    im = ax.imshow(np.ma.masked_invalid(A.to_numpy()), cmap=cm, vmin=0, vmax=1, origin="lower")
    for i in range(len(cov)):
        for j in range(len(cov)):
            a = A.iloc[i, j]
            if i != j and np.isfinite(a) and a >= 0.3:
                ax.text(j, i, f"{a:.2f}", ha="center", va="center", fontsize=7.5)
    ax.set_xticks(range(len(cov))); ax.set_xticklabels(cov, rotation=45, ha="right", fontsize=8); ax.set_yticks(range(len(cov))); ax.set_yticklabels(cov, fontsize=8)
    if test is not None:
        j = cov.index(test); ax.add_patch(Rectangle((j - 0.5, -0.5), 1, len(cov), fill=False, lw=2, ec="black"))
    cb = plt.colorbar(im, ax=ax, shrink=0.5, aspect=10); cb.set_label("association", fontsize=8); cb.ax.tick_params(labelsize=7)
    ax.set_title("Covariate associations", loc="left", fontsize=10, pad=14)
    ax.text(0, 1.01, "Cramer's V (two factors), correlation ratio (factor vs numeric), |Spearman| (two numerics)", transform=ax.transAxes, fontsize=7, color="0.35", va="bottom")
    if show:
        plt.tight_layout(); plt.show()
    return ax


def design_balance(meta: pd.DataFrame, test: str, covariates=None, levels=None, ncols: int = 3, show: bool = True):
    """Each covariate against the tested variable as R draws it (`plotDesign("balance")`): for a factor the
    share of samples per level (stacked bars), for a number box plots with the samples; a numeric tested variable gets scatter
    plots.

    Parameters
    ----------
    meta : pandas.DataFrame (rows = samples)
        The sample table (e.g. ``tl.sample_table()``).
    test : str
        Column of `meta` with the tested variable.
    covariates : sequence of str, optional
        Columns of `meta` to show, one panel each (`test` is skipped); None: the columns usable as covariates.
    levels : sequence of str, optional
        Order of the tested variable's levels; None: its category order, else alphabetical. Ignored for a numeric `test`.
    ncols : int, default 3
        Panels per row.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes (rows, cols)
        The panels; unused ones are hidden.
    """
    from .design import usable_covariates
    plt = _plt(); cov = [c for c in (list(covariates) if covariates is not None else usable_covariates(meta)) if c != test]
    if not cov:
        raise ValueError("no covariates to show")
    nr = int(np.ceil(len(cov) / ncols)); fig, axs = _figure(3.0 * min(ncols, len(cov)), 2.5 * nr, ncols=min(ncols, len(cov)), nrows=nr, squeeze=False)
    g = meta[test]; num_test = pd.api.types.is_numeric_dtype(g) and not pd.api.types.is_bool_dtype(g)
    if levels is None and not num_test:
        levels = list(g.cat.categories) if hasattr(g, "cat") else sorted(g.dropna().astype(str).unique())
    lvl_pal = _level_colors   # covariate levels: not the conditions' blue and red
    rng = np.random.default_rng(1)
    for a, v in zip(axs.ravel(), cov):
        x = meta[v]; disc = not pd.api.types.is_numeric_dtype(x) or pd.api.types.is_bool_dtype(x)
        if num_test:
            if disc:
                cats = [str(l) for l in x.cat.categories if (x == l).any()] if hasattr(x, "cat") else sorted(x.dropna().astype(str).unique())
                pal = lvl_pal(cats, _variable_kind(x) == "ordinal")
                for c in cats:
                    m = (x.astype(str) == c).to_numpy(); a.scatter(g[m], rng.uniform(-0.2, 0.2, m.sum()) + cats.index(c), s=14, color=pal[c])
                a.set_yticks(range(len(cats))); a.set_yticklabels(cats, fontsize=7)
            else:
                a.scatter(g, x, s=14, color="0.3")
            a.set_xlabel(test, fontsize=8)
        elif disc:
            tab = pd.crosstab(g.astype(str), x.astype(str), normalize="index").reindex(levels)
            pal = lvl_pal(list(tab.columns)); bottom = np.zeros(len(tab))
            for c in tab.columns:
                a.bar(range(len(tab)), tab[c].to_numpy(), bottom=bottom, color=pal[c], edgecolor="0.3", lw=0.4, label=c); bottom += tab[c].to_numpy()
            a.set_xticks(range(len(tab))); a.set_xticklabels(levels, fontsize=7.5); a.set_ylabel("fraction of samples", fontsize=8)
            a.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), title=v, title_fontsize=7)
        else:
            data = [x[(g.astype(str) == l).to_numpy()].dropna().to_numpy(dtype=float) for l in levels]
            a.boxplot(data, widths=0.55, showfliers=False, patch_artist=True, boxprops=dict(facecolor="0.9"), medianprops=dict(color="0.2", lw=1.5))
            for i, d in enumerate(data):
                a.scatter(i + 1 + rng.uniform(-0.12, 0.12, len(d)), d, s=10, color="0.25", alpha=0.8, zorder=3)
            a.set_xticks(range(1, len(levels) + 1)); a.set_xticklabels(levels, fontsize=7.5); a.set_ylabel(v, fontsize=8)
        a.set_title(v, loc="left", fontsize=9.5); a.tick_params(labelsize=7); a.grid(color="0.93"); a.set_axisbelow(True)
    for a in axs.ravel()[len(cov):]:
        a.set_visible(False)
    fig.tight_layout()
    if show:
        plt.show()
    return axs


def _term_label(t: str, width: int = 60) -> str:
    """A readable gene-set name: MSigDB's ``GOBP_T_CELL_ACTIVATION`` -> "t cell activation (BP)"; others as they are."""
    import re
    m = re.match(r"^GO(BP|CC|MF)_(.*)$", t)
    lab = f"{m.group(2).replace('_', ' ').lower()} ({m.group(1)})" if m else t
    return lab if len(lab) <= width else lab[:width - 1] + "…"


def enrichment(enr, p_adj: float = 0.05, n_terms: int = 30, max_overlap: float = 0.5, cell_types=None, ax=None, show: bool = True):
    """The enriched gene sets across cell types (R: ``plotOntologyHeatmapCollapsed()``): one row per group of similar gene sets,
    one column per cell type. Gene sets significant (adjusted p below `p_adj`) in some cell type are grouped: from the most
    significant down, a set sharing more than `max_overlap` of its genes (leading edge or overlapping genes, Jaccard) with a group's
    representative joins that group (R groups GO terms into families instead). Each dot shows a group in a cell type: its color
    the mean enrichment of the group's sets significant there (GSEA: NES, red up in the target; ORA: -log10 adjusted p signed by the
    direction of the genes), its size the share of the group's sets significant there (R: "Cluster GOs %"). The rows are the
    `n_terms` groups with the most significant representatives, named by the representative and the number of sets it stands for.

    Parameters
    ----------
    enr : Enrichment
        From ``tl.enrichment()``.
    p_adj : float, default 0.05
        Significance threshold on the adjusted p-values (GSEA: the false-discovery rate).
    n_terms : int, default 30
        Most groups shown.
    max_overlap : float in [0, 1], default 0.5
        Jaccard overlap of the genes above which a set joins a group.
    cell_types : sequence of str, optional
        Columns to show, in order; None: the cell types with a significant set, by name.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure sized to the rows.
    show : bool, default True
        Call ``plt.show()`` at the end.

    Returns
    -------
    matplotlib.axes.Axes or None
        None when no gene set is significant.
    """
    plt = _plt()
    gsea_ = enr.method == "gsea"; rows = []
    for ct, d in enr.results.items():
        if not len(d):
            continue
        if gsea_:
            dd = d.assign(value=d["NES"], gen=d["leading_edge"])
        else:
            dd = d[d["direction"] != "all"].assign(value=lambda x: -np.log10(np.maximum(x["padj"], 1e-300)) * np.where(x["direction"] == "up", 1, -1), gen=d["genes"])
        rows.append(dd.assign(celltype=ct)[["celltype", "term", "value", "padj", "gen"]])
    if not rows:
        return None
    t = pd.concat(rows, ignore_index=True); sig = t[t["padj"] < p_adj].sort_values("padj", kind="stable")
    if not len(sig):
        print(f"no gene set at adjusted p < {p_adj}")
        return None
    reps, rep_genes, group = [], [], {}
    for _, r in sig.drop_duplicates("term").iterrows():   # most significant first: a new group, or into the group it overlaps most
        g = set(str(r["gen"]).split("/")) if isinstance(r["gen"], str) else set()
        ov = [len(g & h) / max(len(g | h), 1) for h in rep_genes]
        if ov and max(ov) > max_overlap:
            group[r["term"]] = reps[int(np.argmax(ov))]
        else:
            reps.append(r["term"]); rep_genes.append(g); group[r["term"]] = r["term"]
    shown = reps[:n_terms]
    cts = list(cell_types) if cell_types is not None else sorted(sig["celltype"].unique())
    members = pd.Series(group); size_g = members.value_counts()
    s2 = sig.assign(group=sig["term"].map(group))
    agg = s2.groupby(["group", "celltype"]).agg(value=("value", "mean"), n=("term", "nunique")).reset_index()
    agg = agg[agg["group"].isin(shown) & agg["celltype"].isin(cts)]
    agg["share"] = agg["n"] / agg["group"].map(size_g)
    yi = {g: len(shown) - 1 - k for k, g in enumerate(shown)}; xi = {c: k for k, c in enumerate(cts)}
    if ax is None:
        ax = _figure(min(max(4.5, 0.38 * len(cts) + 4.6), 13.0), min(0.24 * len(shown) + 1.8, 10.0))[1]
    lim = np.nanmax(np.abs(agg["value"])) if len(agg) else 1.0
    sc = ax.scatter(agg["celltype"].map(xi), agg["group"].map(yi), s=12 + 110 * agg["share"], c=agg["value"], cmap="RdBu_r", vmin=-lim, vmax=lim,
                    edgecolor="0.3", linewidth=0.3, zorder=3)
    ax.set_yticks(range(len(shown)))
    ax.set_yticklabels([f"{_term_label(g)}" + (f"  (+{size_g[g] - 1})" if size_g[g] > 1 else "") for g in shown][::-1], fontsize=7)
    ax.set_xticks(range(len(cts))); ax.set_xticklabels(cts, rotation=45, ha="right", fontsize=8)
    ax.set_xlim(-0.6, len(cts) - 0.4); ax.set_ylim(-0.6, len(shown) - 0.4); ax.grid(color="0.93", lw=0.5); ax.set_axisbelow(True)
    cb = plt.colorbar(sc, ax=ax, shrink=0.45, aspect=12, pad=0.02); cb.ax.tick_params(labelsize=7)
    cb.set_label("mean NES" if gsea_ else "mean signed -log10 adj. p", fontsize=8)
    for sh_ in (0.25, 0.5, 1.0):
        ax.scatter([], [], s=12 + 110 * sh_, color="0.6", edgecolor="0.3", linewidth=0.3, label=f"{int(sh_ * 100)} %")
    ax.legend(title="share of the group's\nsets significant", fontsize=7, title_fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.18, 1.0))
    ax.set_title(f"{'GSEA' if gsea_ else 'Over-representation'}: groups of gene sets at adjusted p < {p_adj:g} (in parentheses: similar sets)",
                 fontsize=9, loc="left")
    if show:
        plt.show()
    return ax



def _all_types(res, shown) -> list:
    """The cell types a result was asked about (those shown and those it skipped), sorted: the palette over them gives a cell type
    the same color in every plot, even when one analysis skips a type that another keeps."""
    sk = getattr(res, "skipped", None)
    extra = set(sk["celltype"].astype(str)) if isinstance(sk, pd.DataFrame) and "celltype" in sk.columns else set()
    return sorted(set(map(str, shown)) | extra)

def de_counts(de, alpha: float = 0.05, palette_: dict | None = None, title: str | None = None, ax=None, show: bool = True):
    """The number of genes at adjusted p < `alpha` per cell type, as R draws it (`plotNumberOfDEGenes()`), in the
    cell-type colors.

    Parameters
    ----------
    de : DEResults or list of DEResults
        Result of ``tl.de_per_cell_type()``; a list draws the results side by side in one figure, `title` then one title per result.
    alpha : float, default 0.05
        Adjusted p-value below which a gene counts.
    palette_ : dict of str to color, optional
        Cell type -> color; None: ``palette()`` of the cell types, so that the colors match the other plots.
    title : str, optional
        Panel title, top left; None: no title.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    if isinstance(de, (list, tuple)):
        return _chart_list(de, de_counts, title, 4.0, show, alpha=alpha, palette_=palette_)
    plt = _plt(); n = pd.Series({k: int((v["padj"] < alpha).sum()) for k, v in de.results.items()}).sort_values(kind="stable")
    pal = palette_ or palette(_all_types(de, n.index))
    if ax is None:
        ax = _figure(max(5.0, 0.42 * len(n) + 1.5), 4.0)[1]
    ax.bar(range(len(n)), n.to_numpy(), color=[pal.get(c, "0.4") for c in n.index], width=0.85)
    ax.set_xticks(range(len(n))); ax.set_xticklabels(n.index, rotation=90, fontsize=8); ax.set_ylabel(f"number of DE genes (padj < {alpha:g})", fontsize=9)
    ax.tick_params(axis="y", labelsize=8); ax.grid(axis="y", color="0.93"); ax.set_axisbelow(True)
    if title:
        ax.set_title(title, loc="left", fontsize=10)
    if show:
        plt.tight_layout(); plt.show()
    return ax


def volcano(de, cell_type: str, alpha: float = 0.05, lfc: float = 1.0, n_labels: int = 15, ax=None, show: bool = True):
    """The volcano plot of one cell type's differential expression: log2 fold change against -log10 p; genes at
    adjusted p < `alpha` and ``|log2 FC|`` >= `lfc` in red (up) and blue (down), the `n_labels` most significant of them named.

    Parameters
    ----------
    de : DEResults
        Result of ``tl.de_per_cell_type()``.
    cell_type : str
        The cell type to draw (a key of ``de.results``).
    alpha : float, default 0.05
        Adjusted p-value below which a gene can be colored; the dashed horizontal line is at the least significant such gene.
    lfc : float, default 1.0
        Smallest ``|log2 fold change|`` of a colored gene (the dashed vertical lines).
    n_labels : int, default 15
        Number of colored genes named, the most significant first.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    plt = _plt(); r = de.results[cell_type].copy()
    gene = r["Gene"] if "Gene" in r.columns else pd.Series(r.index, index=r.index)
    x = r["log2FoldChange"].to_numpy(dtype=float); y = -np.log10(np.clip(r["pvalue"].to_numpy(dtype=float), 1e-300, 1)); padj = r["padj"].to_numpy(dtype=float)
    sig = (padj < alpha) & (np.abs(x) >= lfc); col = np.where(sig & (x > 0), "#d73027", np.where(sig & (x < 0), "#4575b4", "0.75"))
    if ax is None:
        ax = _figure(5.6, 4.8)[1]
    o = np.argsort(sig, kind="stable"); ax.scatter(x[o], y[o], s=6, c=col[o], lw=0, alpha=0.8, rasterized=True)
    ax.axvline(-lfc, color="0.5", ls="--", lw=0.7); ax.axvline(lfc, color="0.5", ls="--", lw=0.7)
    if np.any(padj < alpha):
        ax.axhline(np.min(y[padj < alpha]), color="0.5", ls="--", lw=0.7)
    idx = np.flatnonzero(sig); idx = idx[np.argsort(-y[idx])][:n_labels]
    for i in idx:
        ax.annotate(str(gene.iloc[i]), (x[i], y[i]), xytext=(4 if x[i] > 0 else -4, 2), textcoords="offset points", fontsize=7, ha="left" if x[i] > 0 else "right")
    lim = np.nanmax(np.abs(x[np.isfinite(x)])) * 1.1 if np.isfinite(x).any() else 1
    ax.set_xlim(-lim, lim); ax.set_xlabel("log2 fold change", fontsize=9); ax.set_ylabel("-log10 p", fontsize=9); ax.tick_params(labelsize=8)
    ax.set_title(f"{cell_type}: {int(sig.sum())} genes at padj < {alpha:g}, |log2 FC| >= {lfc:g}", loc="left", fontsize=9.5); ax.grid(color="0.94"); ax.set_axisbelow(True)
    if show:
        plt.tight_layout(); plt.show()
    return ax


def covariate_screen(screen, effect: str = "location", mode: str | None = None, value: str = "R2_adj", alpha: float | None = None, cluster: bool = True,
                     ax=None, show: bool = True):
    """The covariate screen as R draws it (`plotCovariateScreen()`): covariates by cell types (the summary
    columns first), filled by the chance-corrected R2, grey where it is negative, a dot where the adjusted p-value is below
    `alpha`, a ring where a covariate is significant alone but not next to the others, and the per-covariate global p-value
    (max-statistic across cell types) in the last column.

    Parameters
    ----------
    screen : CovariateScreen
        Result of ``tl.screen_covariates()``.
    effect : {"location", "dispersion"}, default "location"
        Association with the samples' positions (location) or with their spread (dispersion).
    mode : {"partial", "marginal"}, optional
        The covariate alone ("marginal") or next to the others ("partial"); None: "partial" when the screen has it, else its
        first mode. Rings are drawn only in the partial mode with the marginal one computed.
    value : {"R2_adj", "R2", "neglog10p"}, default "R2_adj"
        Tile fill: the chance-corrected R2, the raw R2 (location only) or -log10 of the p-value.
    alpha : float, optional
        Adjusted p-value for the dots and rings; None: the screen's own (``screen.settings["alpha"]``, default 0.05).
    cluster : bool, default True
        Order the covariates and cell types by hierarchical clustering (with more than two of each); False: in the screen's order.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    plt = _plt(); alpha = screen.settings.get("alpha", 0.05) if alpha is None else alpha
    mode = mode or ("partial" if "partial" in screen.modes else screen.modes[0]); t = screen.table; tb = t[t["mode"] == mode].copy()
    check_choice("effect", effect, ("location", "dispersion")); check_choice("value", value, ("R2_adj", "R2", "neglog10p"))
    if effect == "dispersion" and value == "R2":   # (as R) the screen computes only the chance-corrected R2 of the dispersion
        raise ValueError('value="R2" is available for effect="location" only; the dispersion has the chance-corrected R2 ("R2_adj")')
    if effect == "dispersion":
        est, pv, pa = tb["R2_disp_adj"], tb["p_disp"], tb["padj_disp"]
    else:
        est, pv, pa = (tb["R2"] if value == "R2" else tb["R2_adj"]), tb["p"], tb["padj"]
    tb["fill"] = -np.log10(np.maximum(pv, 1e-6)) if value == "neglog10p" else np.maximum(est, 0); tb["neg"] = (est < 0) & (value != "neglog10p")
    tb["sig"] = pa < alpha; tb["ring"] = False
    if mode == "partial" and "marginal" in screen.modes:
        pm = t[t["mode"] == "marginal"].set_index(["celltype", "covariate"]); col = "padj_disp" if effect == "dispersion" else "padj"
        sm = (pm[col] < alpha).reindex(pd.MultiIndex.from_frame(tb[["celltype", "covariate"]])).fillna(False).to_numpy()
        tb["ring"] = ~tb["sig"].to_numpy() & sm
    summ = [s for s in screen.summaries if s in set(tb["celltype"])]; cts = [c for c in dict.fromkeys(tb["celltype"]) if c not in summ]; covs = list(dict.fromkeys(tb["covariate"]))
    M = tb[~tb["celltype"].isin(summ)].pivot_table(index="covariate", columns="celltype", values="fill", aggfunc="mean").reindex(index=covs, columns=cts).fillna(0)
    if cluster and len(cts) > 2 and len(covs) > 2:
        from scipy.cluster.hierarchy import linkage, leaves_list
        covs = [covs[i] for i in leaves_list(linkage(M.to_numpy(), "complete"))]
        cts = [cts[i] for i in leaves_list(linkage(M.to_numpy().T, "complete"))] if len(cts) > 2 else cts
    xs = summ + cts; F = tb.pivot_table(index="covariate", columns="celltype", values="fill", aggfunc="mean").reindex(index=covs, columns=xs)
    if ax is None:
        ax = _figure(min(0.5 * (len(xs) + 1) + 3.0, 13.0), min(0.38 * len(covs) + 2.0, 9.0))[1]
    cm = _cmap(["#ffffff", "#2c7fb8"], "screen").with_extremes(bad="#f2f2f2")
    im = ax.imshow(np.ma.masked_invalid(F.to_numpy(dtype=float)), aspect="auto", cmap=cm, vmin=0, origin="lower", extent=(-0.5, len(xs) - 0.5, -0.5, len(covs) - 0.5))
    key = {(r.celltype, r.covariate): r for r in tb.itertuples()}
    for i, cv in enumerate(covs):
        for j, ct in enumerate(xs):
            r = key.get((ct, cv))
            if r is None:
                continue
            if r.neg:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color="0.85", lw=0))
            if r.sig:
                ax.scatter(j, i, s=14, color="black", zorder=3)
            if r.ring:
                ax.scatter(j, i, s=55, facecolor="none", edgecolor="black", lw=1.1, zorder=3)
    g = screen.global_[screen.global_["mode"] == mode].set_index("covariate")
    for i, cv in enumerate(covs):
        if cv in g.index and np.isfinite(g.loc[cv, "p_global"]):
            pg = g.loc[cv, "p_global"]; ax.text(len(xs) - 0.05, i, f"{pg:.2g}", fontsize=7, va="center", ha="right")
            if pg < alpha:
                ax.scatter(len(xs) + 0.3, i, s=10, color="black", clip_on=False)
    ax.set_xlim(-0.5, len(xs) + 0.5); ax.axvspan(len(xs) - 0.5, len(xs) + 0.5, color="0.95", zorder=0)
    if summ:
        ax.axvline(len(summ) - 0.5, color="0.4", lw=0.8)
    ax.set_xticks(range(len(xs) + 1)); ax.set_xticklabels(xs + ["global"], rotation=45, ha="right", fontsize=8); ax.set_yticks(range(len(covs))); ax.set_yticklabels(covs, fontsize=8)
    cb = plt.colorbar(im, ax=ax, shrink=0.6, aspect=12, pad=0.02); cb.set_label({"neglog10p": "-log10 p", "R2": "R2"}.get(value, "R2 adj." if effect == "location" else "adj. R2 (disp.)"), fontsize=8)
    cb.ax.tick_params(labelsize=7)
    nfb = tb.loc[tb["fallback"] & ~tb["celltype"].isin(summ), "celltype"].nunique() if "fallback" in tb.columns and mode == "partial" else 0
    sub = f"dot: FDR < {alpha:g}; ring: marginal only; grey: negative adj. R2; blank: not tested; 'global': max-statistic p across cell types"
    if nfb:
        sub += f"\npartial mode fell back to marginal in {nfb} of {len(cts)} cell types"
    ax.set_title(f"Covariate screen: {effect} ({mode})", loc="left", fontsize=10, pad=24 if nfb else 14)
    ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=7, color="0.35", va="bottom")
    if show:
        plt.tight_layout(); plt.show()
    return ax


def metadata_separation(screen, mode: str = "marginal", alpha: float = 0.05, ax=None, show: bool = True):
    """How much each sample-table column separates the samples' expression (R: ``plotMetadataSeparation()``): per covariate the
    chance-corrected R2 on the distances combined over all cell types (the screen's "all cell types" row), with its permutation
    p-value adjusted over the covariates (BH).

    Parameters
    ----------
    screen : CovariateScreen
        From ``tl.screen_covariates()``; its summary row "all cell types" is used, so screen the columns of interest (e.g. all
        usable columns of the sample table).
    mode : {"marginal", "partial"}, default "marginal"
        Each covariate alone (R's metadata separation), or adjusted for the others.
    alpha : float, default 0.05
        Adjusted p-value below which a bar is drawn dark.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end.

    Returns
    -------
    matplotlib.axes.Axes
    """
    from ._checks import check_choice
    from .composition import bh_adjust
    check_choice("mode", mode, ("marginal", "partial"))
    plt = _plt(); t = screen.table
    d = t[(t["celltype"] == "all cell types") & (t["mode"] == mode)].copy()
    if not len(d):
        raise ValueError(f"the screen has no 'all cell types' row in mode {mode!r}")
    d["padj_sep"] = bh_adjust(d["p"].fillna(1).to_numpy()); d = d.sort_values("R2_adj", ascending=False, kind="stable")
    if ax is None:
        ax = _figure(max(4.0, 0.5 * len(d) + 1.5), 3.6)[1]
    v = np.maximum(d["R2_adj"].fillna(0).to_numpy(), 0); x = np.arange(len(d))
    ax.bar(x, v, color=["#2b8cbe" if p < alpha else "#a6bddb" for p in d["padj_sep"]], width=0.7)
    top = max(v.max() if len(v) else 0, 0.05) * 1.18
    for xi, vi, p in zip(x, v, d["padj_sep"]):
        ax.text(xi, vi + top * 0.02, f"{p:.2g}", ha="center", va="bottom", fontsize=7, color="0.3")
    ax.set_xticks(x); ax.set_xticklabels(d["covariate"], rotation=45, ha="right", fontsize=8); ax.set_ylim(0, top)
    ax.set_ylabel("adjusted R2 (all cell types)", fontsize=9); ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"Metadata separation ({mode}; labels: BH-adjusted p)", fontsize=9, loc="left")
    if show:
        plt.show()
    return ax


def shift_genes(gsd, cell_types=None, n_genes: int = 8, gene_fdr: float = 0.1, alpha: float = 0.05, max_types: int = 6, ax=None, show: bool = True):
    """The genes behind the cell-type expression shifts (R: ``plotExpressionShiftGenes()``): the top genes of each cell type's gsd
    test by |z|; genes changed at gene-level FDR `gene_fdr` as dots sized by |z| and colored by the log2 fold change, the others
    as small grey dots.

    Parameters
    ----------
    gsd : GsdShifts
        From ``tl.expression_shifts()`` with the default gsd statistic (its per-gene tables, ``genes``).
    cell_types : sequence of str, optional
        Columns, in order; None: the cell types significant at adjusted p below `alpha`, by the gsd statistic, at most
        `max_types`.
    n_genes : int, default 8
        Top genes taken from each cell type (their union are the rows).
    gene_fdr : float, default 0.1
        Gene-level FDR (BH over the type's genes) of the colored dots.
    alpha : float, default 0.05
        Significance of the cell types chosen by default.
    max_types : int, default 6
        Most cell types chosen by default.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure sized to the rows.
    show : bool, default True
        Call ``plt.show()`` at the end.

    Returns
    -------
    matplotlib.axes.Axes
    """
    from scipy.stats import norm
    from .composition import bh_adjust
    plt = _plt(); G = gsd.genes or {}
    if cell_types is None:
        r = gsd.results[gsd.results["padj"] < alpha].sort_values("statistic", ascending=False, kind="stable")
        cell_types = [c for c in r["celltype"] if c in G][:max_types]
    cell_types = [c for c in cell_types if c in G]
    if not cell_types:
        raise ValueError("no gene tables for these cell types")
    top = []
    for ct in cell_types:
        for g in G[ct]["gene"].head(n_genes):
            if g not in top:
                top.append(g)
    rows = []
    for ct in cell_types:
        g = G[ct]; q = bh_adjust(2 * norm.sf(np.abs(g["z"].to_numpy(dtype=float)))); k = g["gene"].isin(top).to_numpy()
        rows.append(pd.DataFrame({"celltype": ct, "gene": g["gene"][k].to_numpy(), "lfc": g["beta"][k].to_numpy() * np.log2(10),
                                  "z": np.abs(g["z"][k].to_numpy()), "changed": q[k] < gene_fdr}))
    d = pd.concat(rows, ignore_index=True)
    lim = max(np.nanmax(np.abs(d.loc[d["changed"], "lfc"])) if d["changed"].any() else 0.1, 0.1); d["lfc"] = d["lfc"].clip(-lim, lim)
    yi = {g: len(top) - 1 - i for i, g in enumerate(top)}; xi = {c: j for j, c in enumerate(cell_types)}
    if ax is None:
        ax = _figure(max(3.5, 0.45 * len(cell_types) + 2.4), 0.12 * len(top) + 1.4)[1]   # compact: about 0.12 inch per gene (as R)
    o = d[~d["changed"]]; ax.scatter(o["celltype"].map(xi), o["gene"].map(yi), s=4, color="0.7", zorder=2)
    c = d[d["changed"]]
    sc = ax.scatter(c["celltype"].map(xi), c["gene"].map(yi), s=8 + 55 * c["z"] / max(d["z"].max(), 1e-9), c=c["lfc"], cmap="RdBu_r",
                    vmin=-lim, vmax=lim, edgecolor="none", zorder=3)
    ax.set_xticks(range(len(cell_types))); ax.set_xticklabels(cell_types, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(top))); ax.set_yticklabels(top[::-1], fontsize=7); ax.set_xlim(-0.6, len(cell_types) - 0.4)
    ax.grid(color="0.94", lw=0.6); ax.set_axisbelow(True)
    cb = plt.colorbar(sc, ax=ax, shrink=0.5, aspect=12, pad=0.02); cb.ax.tick_params(labelsize=7); cb.set_label("log2 FC", fontsize=8)
    ax.set_title(f"Top genes of the shifts (dots: gene FDR < {gene_fdr:g}, size |z|)", fontsize=9, loc="left")
    if show:
        plt.show()
    return ax


def covariate_summary(screen, mode: str | None = None, ax=None, show: bool = True):
    """The covariate screen summarized per covariate as R draws it (`plotCovariateSummary()`): the median
    chance-corrected R2 (location) across cell types, labeled with the number of cell types where the covariate is significant
    (and, in red, those with a dispersion association), at the screen's own `alpha`.

    Parameters
    ----------
    screen : CovariateScreen
        Result of ``tl.screen_covariates()``.
    mode : {"partial", "marginal"}, optional
        The covariate alone ("marginal") or next to the others ("partial"); None: "partial" when the screen has
        it, else its first mode.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    plt = _plt(); mode = mode or ("partial" if "partial" in screen.modes else screen.modes[0]); a = screen.settings.get("alpha", 0.05)
    tb = screen.table[(screen.table["mode"] == mode) & ~screen.table["summary"]]
    agg = tb.groupby("covariate").agg(value=("R2_adj", "median"), n_types=("p", lambda x: int(np.isfinite(x).sum())), n_sig=("padj", lambda x: int((x < a).sum())),
                                      n_sig_disp=("padj_disp", lambda x: int((x < a).sum()))).fillna({"value": 0}).sort_values("value", kind="stable")
    if ax is None:
        ax = _figure(7.0, 0.4 * len(agg) + 1.8)[1]
    y = np.arange(len(agg)); v = np.maximum(agg["value"].to_numpy(), 0); ymax = max(v.max(), 0.01)
    ax.barh(y, v, color="#2c7fb8", height=0.7)
    for yi, (vv, r) in enumerate(zip(v, agg.itertuples())):
        if r.n_sig > 0:
            ax.text(vv + 0.01 * ymax, yi, f" {r.n_sig} of {r.n_types}", va="center", fontsize=7.5)
        if r.n_sig_disp > 0:
            ax.text(ymax * 1.35, yi, f"dispersion: {r.n_sig_disp}", va="center", fontsize=7.5, color="#b2182b")
    ax.set_yticks(y); ax.set_yticklabels(agg.index, fontsize=8); ax.set_xlim(0, ymax * 1.7)
    ax.set_xlabel("median chance-corrected R2 across cell types (location)", fontsize=9); ax.tick_params(axis="x", labelsize=8); ax.grid(axis="x", color="0.93"); ax.set_axisbelow(True)
    sub = f"labels: cell types with location FDR < {a:g}\nred: cell types with a dispersion association at FDR < {a:g}"
    nfb = tb.loc[tb["fallback"], "celltype"].nunique() if mode == "partial" else 0
    if nfb:
        sub += f"\npartial mode fell back to marginal in {nfb} of {tb['celltype'].nunique()} cell types"
    ax.set_title(f"Covariate summary ({mode})", loc="left", fontsize=10, pad=8 + 9 * sub.count("\n") + 9)
    ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=7, color="0.35", va="bottom")
    if show:
        plt.tight_layout(); plt.show()
    return ax


def variance_partition(parts: pd.DataFrame, ax=None, show: bool = True):
    """The variance partition per cell type as R draws it (`plotVariancePartition()`): stacked bars of the
    unique fraction of each covariate, the shared and the residual fraction (negative chance-corrected parts drawn as zero).

    Parameters
    ----------
    parts : pandas.DataFrame (rows = cell types)
        Result of ``tl.variance_partition()``: one column per covariate (2-4) with its unique fraction, plus ``shared`` and
        ``residual``.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    plt = _plt(); comps = [c for c in parts.columns if c not in ("shared", "residual")] + ["shared", "residual"]
    P = parts[comps].clip(lower=0).copy(); P["residual"] = np.maximum(0, 1 - P.drop(columns="residual").sum(axis=1))
    P = P.loc[(1 - parts["residual"]).sort_values(kind="stable").index]
    pal = dict(zip(comps[:-2], ["#e16a86", "#50a315", "#009ade", "#aa8000"][:len(comps) - 2])); pal.update(shared="0.6", residual="0.9")
    if ax is None:
        ax = _figure(7.5, min(0.32 * len(P) + 1.5, 9.0))[1]
    left = np.zeros(len(P))
    for c in comps:
        ax.barh(range(len(P)), P[c].to_numpy(), left=left, color=pal[c], edgecolor="0.3", lw=0.3, height=0.75, label=c); left += P[c].to_numpy()
    ax.set_yticks(range(len(P))); ax.set_yticklabels(P.index, fontsize=8); ax.set_xlim(0, 1.02)
    ax.set_xlabel("fraction of between-sample variation (chance-corrected)", fontsize=9); ax.tick_params(axis="x", labelsize=8)
    ax.legend(fontsize=7.5, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5)); ax.set_title("Variance partition", loc="left", fontsize=10)
    if show:
        plt.tight_layout(); plt.show()
    return ax


def sample_map(D: pd.DataFrame, sample_meta: pd.DataFrame, color_by: str, shape_by: str | None = None, title: str = "", dist: str | None = None,
               test_covariates=None, adjusted=(), n_permutations: int = 199, seed: int = 1, levels=None, ax=None, show: bool = True):
    """The samples on a classical MDS of a sample distance, as R draws its sample maps (`plotSampleDistances()`),
    with the chance-corrected R2 and permutation p of each of `test_covariates` on the distances in the subtitle.

    Parameters
    ----------
    D : pandas.DataFrame (n_samples x n_samples), or a list of them
        Sample distances, from ``tl.sample_space()``. A list draws the maps side by side in one figure (three to a row);
        `color_by`, `shape_by`, `dist` and `title` then take one value per map (a single value is used for all).
    sample_meta : pandas.DataFrame (rows = samples)
        The sample table, covering the samples of `D`.
    color_by : str
        Column of `sample_meta` that colors the points: a factor (legend) or a number (color bar).
    shape_by : str, optional
        Column of `sample_meta` that sets the point shapes; None: all circles.
    title : str, default ""
        Panel title, top left.
    dist : {"l2", "cor"}, optional
        How `D` enters the MDS and the R2: "l2" Euclidean (squared; e.g. ``space="composition"``), "cor" as it is (the expression
        space's correlation distance). None (default) takes ``D.attrs["dist"]`` set by ``tl.sample_space()``, else "l2".
    test_covariates : sequence of str, optional
        Columns of `sample_meta` tested on `D` for the subtitle; None: `color_by` and `shape_by`.
    adjusted : sequence of str, default ()
        Variables already regressed out of `D` (``tl.sample_space(adjust_for=...)``): reported as removed instead of tested.
    n_permutations : int, default 199
        Permutations of the subtitle's tests.
    seed : int, default 1
        Seed of the permutations.
    levels : sequence of str, optional
        Order and set of `color_by`'s levels, colored by ``palette()`` (blue and red for two); None: its category order with
        ``palette()`` for a categorical column (viridis in level order for an ordered one), else alphabetical with distinct
        colors. The legend is left out above 12 levels.
    ax : matplotlib.axes.Axes, optional
        Axes to draw into; None: a new figure.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn into.
    """
    from .screen import screen_covariates as _screen
    if isinstance(D, (list, tuple)):
        return _chart_list(D, lambda d, **k: sample_map(d, sample_meta, **k), title, 3.0, show, ncols=3,
                           per_item=("color_by", "shape_by", "dist"), color_by=color_by, shape_by=shape_by,
                           dist=dist, test_covariates=test_covariates, adjusted=adjusted, n_permutations=n_permutations, seed=seed, levels=levels)
    if dist is None:
        dist = D.attrs.get("dist", "l2")
    check_choice("dist", dist, ("l2", "cor", "l1"))
    plt = _plt(); samples = list(D.index); m = sample_meta.loc[samples]
    n = len(samples); J = np.eye(n) - 1 / n; Bm = -0.5 * J @ (D.to_numpy() ** 2 if dist == "l2" else D.to_numpy()) @ J
    w, V = np.linalg.eigh(Bm); o = np.argsort(w)[::-1][:2]; X = V[:, o] * np.sqrt(np.maximum(w[o], 0))
    if ax is None:
        ax = _figure(4.8, 3.6)[1]
    c = m[color_by]; num = _variable_kind(c) == "continuous"
    if shape_by and _variable_kind(m[shape_by]) == "continuous":
        raise ValueError(f"shape_by '{shape_by}' is numeric, and shapes need categories: make it categorical "
                         f"(e.g. sample_meta['{shape_by}'].astype('category')) to use its values as shapes")
    markers = ["o", "^", "s", "D", "*", "x", "v", "P", "X", "<", ">", "h"]
    sh = m[shape_by] if shape_by else None
    sh_lv = ([str(l) for l in sh.cat.categories if (sh == l).any()] if hasattr(sh, "cat") else sorted(sh.dropna().astype(str).unique())) if shape_by else []
    shapes = {s: markers[i % len(markers)] for i, s in enumerate(sh_lv)}
    from matplotlib.lines import Line2D
    if num:
        sc = None
        for s in (shapes or {None: "o"}):
            k = (m[shape_by].astype(str) == s).to_numpy() if shape_by else np.ones(n, bool)
            sc = ax.scatter(X[k, 0], X[k, 1], c=c[k].to_numpy(dtype=float), cmap="Spectral_r", vmin=float(c.min()), vmax=float(c.max()), marker=shapes.get(s, "o"), s=70, **({} if shapes.get(s, "o") == "x" else {"edgecolors": "none"}))
        cb = plt.colorbar(sc, ax=ax, shrink=0.5, aspect=10); cb.set_label(color_by, fontsize=8); cb.ax.tick_params(labelsize=7)
    else:
        lv = levels or ([str(l) for l in c.cat.categories] if hasattr(c, "cat") else sorted(c.dropna().astype(str).unique()))
        if _variable_kind(c) == "ordinal" and levels is None:
            pal = _level_colors(lv, ordinal=True)   # ordinal: colors in the levels' order
        else:
            pal = palette(lv) if (levels is not None or hasattr(c, "cat")) else _level_colors(lv)   # blue and red for the tested variable only
        for i in range(n):
            mk = shapes.get(str(m[shape_by].iloc[i]), "o") if shape_by else "o"
            ax.scatter(X[i, 0], X[i, 1], color=pal.get(str(c.iloc[i]), "0.5"), marker=mk, s=70, **({} if mk == "x" else {"edgecolors": "none"}))
        h = [Line2D([], [], marker="o", ls="", color=pal[l], markersize=7) for l in lv]
        if len(lv) <= MAX_LEGEND_LEVELS:   # more levels: the colors alone
            leg = ax.legend(h, lv, title=color_by, fontsize=7.5, title_fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0)); ax.add_artist(leg)
    if shape_by:
        h = [Line2D([], [], marker=mk, ls="", color="0.2", markersize=7) for mk in shapes.values()]
        ax.legend(h, list(shapes), title=shape_by, fontsize=7.5, title_fontsize=8, frameon=False, loc="lower left", bbox_to_anchor=(1.0, 0.0))
    tc = list(dict.fromkeys(test_covariates if test_covariates is not None else [v for v in [color_by, shape_by] if v]))   # each once
    lab = []
    for v in tc:
        if v in adjusted:
            lab.append(f"{v}: removed by the adjustment"); continue
        try:
            s = _screen({"map": D}, m, covariates=[v], mode="marginal", dist=dist, n_permutations=n_permutations, min_samples_per_type=4, seed=seed)
            r = s.table.iloc[0]; lab.append(f"{v}: adj. R² {r['R2_adj']:.2f}, p {r['p']:.2g}" if np.isfinite(r["R2_adj"]) else f"{v}: not testable")
        except Exception:
            lab.append(f"{v}: not testable")
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(color="0.93")
    ax.set_title(title, loc="left", fontsize=10.5, fontweight="bold", pad=6 + 9.5 * len(lab))   # room for one line per tested covariate
    if lab:
        ax.text(0, 1.01, "\n".join(lab), transform=ax.transAxes, fontsize=7, color="0.35", va="bottom", linespacing=1.15)
    if show:
        plt.tight_layout(); plt.show()
    return ax


def _short_mag(v: str) -> str:
    if v.startswith("driven by sample"):
        return "driven by one sample"
    if v.startswith("estimate changes"):
        return re.sub(r"^estimate changes by ([0-9]+%).*$", r"changes by \1", v)
    if v.startswith("not testable"):
        return "not testable"
    return "near zero" if v.startswith("near zero") else v


def _short_sig(v: str) -> str:
    m = re.match(r"^significant in ([0-9]+) of ([0-9]+)", v)
    if m:
        return f"significant in {m.group(1)}/{m.group(2)}"
    m = re.match(r"^significant in all ([0-9]+) models$", v)
    if m:
        return f"significant in {m.group(1)}/{m.group(1)}"
    return "not significant" if v.startswith("not significant in any") else v


def sensitivity(sens, cell_types=None, ncols: int = 3, interval: bool = True, max_types: int | None = 12, show: bool = True):
    """The sensitivity analysis as R draws it (`plotSensitivity()`): one panel per cell type, titled with the
    magnitude and significance verdicts, the models on the y-axis (the current one in red), the estimate filled where
    significant, over the noise band of shuffled labels. Robust cell types come first, by decreasing estimate.

    Parameters
    ----------
    sens : Sensitivity
        Result of ``tl.check_sensitivity()`` (expression shifts) or ``tl.check_composition_sensitivity()`` (composition).
    cell_types : sequence of str, optional
        Cell types to draw (in the plot's order); None: the first `max_types` in the plot's order.
    ncols : int, default 3
        Panels per row.
    interval : bool, default True
        Draw the jackknife 95 % interval and the leave-one-sample-out range (light band) of each estimate.
    max_types : int or None, default 12
        With ``cell_types=None``, the number of cell types drawn (robust ones first, then by the size of the current estimate), so
        that the figure fits a screen; the subtitle says how many are left out. None: all.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes (rows, cols)
        The panels; unused ones are hidden.
    """
    plt = _plt(); t = sens.table; s = sens.summary.copy(); alpha = sens.settings.get("alpha", 0.05); coda = sens.analysis == "composition"
    s = s.assign(_r=s["verdict"] != "robust", _e=-s["estimate_current"].abs()).sort_values(["_r", "_e"], kind="stable")
    cts = [c for c in s["celltype"] if cell_types is None or c in cell_types]; models = list(dict.fromkeys(t["model"]))[::-1]
    n_all = len(cts)
    if cell_types is None and max_types is not None:
        cts = cts[:max_types]
    nr = int(np.ceil(len(cts) / ncols)); nc = min(ncols, len(cts))
    fig, axs = _figure(3.0 * nc + 1.2, (0.15 * len(models) + 0.95) * nr + 1.0, ncols=nc, nrows=nr, squeeze=False)
    sr = s.set_index("celltype")
    for a, ct in zip(axs.ravel(), cts):
        d = t[t["celltype"] == ct].set_index("model").reindex(models); y = np.arange(len(models)); r = sr.loc[ct]
        if np.isfinite(r["band_lo"]) and np.isfinite(r["band_hi"]):
            a.axvspan(r["band_lo"], r["band_hi"], color="0.9", zorder=0)
        a.axvline(0, color="0.6", ls="--", lw=0.8)
        sc = (d["estimate_norm"] / d["estimate"]).where(np.isfinite(d["estimate"]) & (d["estimate"] != 0)).abs().fillna(1)
        if interval and "loo_min" in d.columns:
            a.hlines(y, d["loo_min"] * sc, d["loo_max"] * sc, color="0.78", lw=5, zorder=1)
        if interval:
            lo, hi = d["estimate_norm"] - 1.96 * d["se_jk"] * sc, d["estimate_norm"] + 1.96 * d["se_jk"] * sc; ok = np.isfinite(lo).to_numpy()
            a.errorbar(d["estimate_norm"][ok], y[ok], xerr=[(d["estimate_norm"] - lo)[ok], (hi - d["estimate_norm"])[ok]], fmt="none", ecolor="0.4", elinewidth=0.9, capsize=2.5, zorder=2)
        for yi, (mname, row) in zip(y, d.iterrows()):
            if not np.isfinite(row["estimate_norm"]):
                continue
            col = "#d73027" if mname == "current" else "0.2"; sig = np.isfinite(row["padj"]) and row["padj"] < alpha
            a.scatter(row["estimate_norm"], yi, s=42, color=col if sig else "white", edgecolors=col, linewidths=1.3, zorder=3)
        a.set_yticks(y); a.set_yticklabels(models if a in axs[:, 0] else [""] * len(models), fontsize=7.5); a.tick_params(axis="x", labelsize=7)
        vm, vs = str(r["verdict_magnitude"]), str(r["verdict_significance"])
        a.set_title(f"{ct}\n{_short_sig(vs) if vm == 'one model' else _short_mag(vm) + '; ' + _short_sig(vs)}", fontsize=7.5, loc="left", pad=3)
        a.margins(y=0.2)   # room between the first row and the title
        a.grid(axis="x", color="0.93"); a.set_axisbelow(True); a.xaxis.set_major_locator(plt.MaxNLocator(3))
    for a in axs.ravel()[len(cts):]:
        a.set_visible(False)
    fig.supxlabel("loading (log2, relative to the geometric mean)" if coda else "normalized shift", fontsize=9)
    sub = ("position: loading" if coda else "position: distance-model magnitude") + "; gray band: shuffled labels (current model); " + \
          f"filled: {sens.settings.get('significance', 'distance test')} adjusted p < {alpha:g}\nerror bars: jackknife 95% intervals; light bands: range over the leave-one-sample-out refits"
    if len(cts) < n_all:
        sub += f"\n{len(cts)} of {n_all} cell types (robust first, then by the current estimate); cell_types= or max_types= for the others"
    st = fig.suptitle(f"Sensitivity of the {'composition loadings' if coda else 'shift'} to the covariate set", x=0.01, ha="left", fontsize=11)
    sb = fig.text(0.01, 1 - 0.42 / fig.get_figheight(), sub, fontsize=7, color="0.35", va="top")
    from matplotlib.lines import Line2D
    fig.legend([Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="0.2"), Line2D([], [], marker="o", ls="", color="0.2"),
                Line2D([], [], marker="o", ls="", color="#d73027")], ["not significant", "significant", "current model"], loc="lower right", fontsize=7.5, frameon=False, ncol=3)
    fig.tight_layout(rect=(0, 0.03, 1, 1 - (0.62 + 0.12 * (len(cts) < n_all)) / fig.get_figheight()), h_pad=0.4); _align_titles(fig, axs, st, sb)
    if show:
        plt.show()
    return axs


def _sample_heatmap(ax, m: pd.DataFrame, groups: pd.Series | None, title: str, legend: str, mark: float | None, pal: dict | None, show_samples: bool = True):
    """A samples x cell types heatmap (rows as given, bottom to top) with the samples' group in the first column, dots beyond `mark`."""
    from matplotlib.colors import TwoSlopeNorm
    plt = _plt(); M = m.to_numpy(dtype=float); lim = float(np.nanmax(np.abs(M))) if np.isfinite(M).any() else 1.0
    cm = _cmap(["#2166ac", "white", "#b2182b"], "diag").with_extremes(bad="0.8")
    im = ax.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cm, norm=TwoSlopeNorm(0, -lim, lim), origin="lower", extent=(0.5, m.shape[1] + 0.5, -0.5, m.shape[0] - 0.5))
    if mark is not None:
        ii, jj = np.where(np.abs(np.nan_to_num(M)) > mark); ax.scatter(jj + 1, ii, s=5, color="black", zorder=3)
    if groups is not None:
        g = groups.reindex(m.index)
        if pd.api.types.is_numeric_dtype(g):
            ax.scatter(np.zeros(len(m)), np.arange(len(m)), c=g.to_numpy(dtype=float), cmap="Spectral_r", marker="s", s=30)
        else:
            ax.scatter(np.zeros(len(m)), np.arange(len(m)), c=[(pal or {}).get(str(x), "0.5") for x in g], marker="s", s=30)
    ax.set_xlim(-0.6, m.shape[1] + 0.5); ax.set_xticks(np.arange(1, m.shape[1] + 1)); ax.set_xticklabels(m.columns, rotation=45, ha="right", fontsize=7.5)
    ax.set_yticks(np.arange(len(m))); ax.set_yticklabels(m.index if show_samples and len(m) <= 60 else [""] * len(m), fontsize=7)
    cb = plt.colorbar(im, ax=ax, orientation="horizontal", shrink=0.5, pad=0.18, aspect=25); cb.set_label(legend, fontsize=7.5); cb.ax.tick_params(labelsize=7)
    sub = (f"dots: beyond {mark:g}; " if mark is not None else "") + "grey: sample not in the cell type's estimate"
    ax.set_title(title, loc="left", fontsize=9.5, pad=14); ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=7, color="0.35", va="bottom")


def fit_diagnostics(res, sample_meta: pd.DataFrame, resid_thresh: float | None = None, influence_se: float = 1.0, variable: str | None = None, show: bool = True):
    """The fit diagnostics as R draws them (`plotFitDiagnostics()`): two samples x cell types heatmaps. Left,
    how far each sample lies from the model's fit (composition: the studentized residual of the cell type's log ratio;
    expression shifts: the distance of the sample's profile from its fitted position relative to a typical sample, log2);
    right, how much the cell type's effect changes when the sample is left out, in standard errors.

    Parameters
    ----------
    res : Composition or ExpressionShifts
        Result of ``tl.composition()``, or of ``tl.expression_shifts(..., statistic="distance")`` with the influence computed.
    sample_meta : pandas.DataFrame (rows = samples)
        The sample table (e.g. ``tl.sample_table()``), with the tested variable and `variable` as columns.
    resid_thresh : float, optional
        Left-panel tiles beyond this absolute value are marked with a dot; None: 3 for the composition, 1 for the shifts.
    influence_se : float, default 1.0
        Right-panel tiles beyond this many standard errors are marked with a dot.
    variable : str, optional
        Column of `sample_meta` that groups the samples; None: the model's tested variable, its two levels in the design's order
        (reference first).
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes (2,)
        The residual and the influence panel.
    """
    from .screen import shift_sample_residuals
    plt = _plt(); coda = hasattr(res, "loadings")
    if coda:
        d = res.sample_diagnostics(); rm = d.pivot(index="sample", columns="celltype", values="residual"); im = d.pivot(index="sample", columns="celltype", values="influence")
        rt = ("Composition: residual of the log ratio", "studentized residual", 3.0 if resid_thresh is None else resid_thresh); it = "Composition: influence on the loading"
    else:
        rm = shift_sample_residuals(res); se = res.wide.set_index("celltype")["se.shift"]; im = res.influence["shift"].div(se.reindex(res.influence["shift"].columns), axis=1)
        rt = ("Expression: distance from the fitted position", "log2 distance relative to a typical sample", 1.0 if resid_thresh is None else resid_thresh); it = "Expression: influence on the shift"
    cc = [c for c in rm.columns if c in im.columns]; ss = [s for s in rm.index if s in im.index]; rm, im = rm.loc[ss, cc], im.loc[ss, cc]
    g, var = _sample_groups(res, sample_meta, variable); g = g.reindex(ss)
    order = list(rm.abs().mean(axis=1).sort_values(ascending=False, kind="stable").index)
    if g.notna().any():
        order = sorted(order, key=(lambda x: float(g[x])) if pd.api.types.is_numeric_dtype(g) else (lambda x: str(g[x])))
    rm, im = rm.loc[order], im.loc[order]; pal = palette(list(g.cat.categories)) if hasattr(g, "cat") else None
    fig, ax = _figure(2 * (0.42 * len(cc) + 2.2), 0.22 * len(ss) + 2.6, ncols=2)
    _sample_heatmap(ax[0], rm, g, rt[0], rt[1], rt[2], pal); _sample_heatmap(ax[1], im, g, it, "change without the sample (standard errors)", influence_se, pal, show_samples=False)
    if pal:
        from matplotlib.lines import Line2D
        fig.legend([Line2D([], [], marker="s", ls="", color=c) for c in pal.values()], list(pal), title=var, fontsize=7.5, title_fontsize=8, frameon=False, loc="lower center", ncol=len(pal))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    if show:
        plt.show()
    return ax


def composition_samples(comp, cell_types=None, n_top: int = 12, ncols: int = 5, influence_se: float = 1.0, resid_thresh: float = 3.0,
                        shape_by: str | None = None, sample_meta: pd.DataFrame | None = None, alpha: float = 0.6, show: bool = True):
    """The samples behind the composition result as R draws them (`plotCodaSamples()`): one panel per
    cell type, the samples' proportions by condition on a logarithmic axis, the fitted proportion at the two endpoints with its
    95 % interval behind them, samples without cells of the type as open points, and the samples that carry the result named.

    Parameters
    ----------
    comp : Composition
        Result of ``tl.composition()`` with a two-level contrast, or with a numeric tested variable (then the proportions are
        drawn against its values, the panel title gives the fold change per unit, as R).
    cell_types : sequence of str, optional
        Cell types to draw, in order; None: the `n_top` with the smallest adjusted p-values.
    n_top : int, default 12
        Number of cell types drawn when `cell_types` is None.
    ncols : int, default 5
        Panels per row.
    influence_se : float, default 1.0
        Name a sample whose omission changes the loading by more than this many standard errors.
    resid_thresh : float, default 3.0
        Name a sample whose studentized residual is beyond this absolute value.
    shape_by : str, optional
        Column of `sample_meta` (at most 5 levels, e.g. sex): one symbol per level (R: ``shape.by``).
    sample_meta : pandas.DataFrame, optional
        The sample table holding `shape_by`.
    alpha : float, default 0.6
        Opacity of the points.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes (rows, cols)
        The panels; unused ones are hidden.
    """
    plt = _plt(); d = comp.sample_diagnostics(); des = comp.design
    shp = _shapes(shape_by, sample_meta)
    num = des.target is None and des.tested in des.F.columns   # a numeric tested variable: proportions against its values
    if des.target is None and not num:
        raise ValueError("the sample panels need a two-level contrast or a numeric tested variable")
    cts = list(cell_types) if cell_types is not None else list(comp.p_adjusted.sort_values(kind="stable").index[:n_top])
    if num:
        return _composition_samples_numeric(comp, d, des, cts, ncols, influence_se, resid_thresh, show, shp, alpha, shape_by)
    meta_g = des.F[[f"{des.tested}{des.reference}", f"{des.tested}{des.target}"]].idxmax(axis=1).str[len(des.tested):]
    levels = [des.reference, des.target]; pal = palette(levels); nr = int(np.ceil(len(cts) / ncols)); nc = min(ncols, len(cts))
    fig, axs = _figure(2.7 * nc, 2.5 * nr + 0.6, ncols=nc, nrows=nr, squeeze=False); rng = np.random.default_rng(1); pr = comp.predicted
    for a, ct in zip(axs.ravel(), cts):
        dd = d[d["celltype"] == ct].set_index("sample"); g = meta_g.reindex(dd.index)
        floor = dd.loc[dd["proportion"] > 0, "proportion"].min() / 2 if (dd["proportion"] > 0).any() else 1e-4
        for j, l in enumerate(levels):
            if pr is not None and f"{('baseline', 'target')[j]}_lo" in pr.columns:
                k = ("baseline", "target")[j]; a.add_patch(plt.Rectangle((j - 0.28, pr.loc[ct, f"{k}_lo"]), 0.56, pr.loc[ct, f"{k}_hi"] - pr.loc[ct, f"{k}_lo"], color="0.94", ec="0.4", lw=0.5, zorder=1))
                a.hlines(pr.loc[ct, k], j - 0.28, j + 0.28, color="0.5", lw=1.6, zorder=2)
            sel = dd[(g == l).to_numpy()]; x = j + rng.uniform(-0.15, 0.15, len(sel)); y = np.where(sel["count"] > 0, sel["proportion"], floor)
            _sample_points(a, x, y, sel, pal[l], shp, alpha)
            flag = (np.abs(sel["influence"]) > influence_se) | (np.abs(sel["residual"]) > resid_thresh)
            for xi, yi, nm in zip(x[flag.to_numpy()], y[flag.to_numpy()], sel.index[flag.to_numpy()]):
                a.annotate(nm, (xi, yi), xytext=(-3, 2), textcoords="offset points", fontsize=5.5, ha="right")
        a.set_yscale("log"); a.set_xticks([0, 1]); a.set_xticklabels(levels, fontsize=7); a.set_xlim(-0.6, 1.6); a.tick_params(axis="y", labelsize=7)
        from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
        a.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0))); a.yaxis.set_minor_formatter(NullFormatter())
        a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100 * v:.3g} %"))
        fc = np.exp(comp.loadings[ct]); pa = comp.p_adjusted[ct]
        a.set_title(f"{ct}\n{fc:.2g}-fold {'higher' if fc >= 1 else 'lower'}, padj {pa:.2g}" if fc >= 1 else f"{ct}\n{1 / fc:.2g}-fold lower, padj {pa:.2g}", loc="left", fontsize=7.5)
        a.grid(axis="y", color="0.93"); a.set_axisbelow(True)
    for a in axs.ravel()[len(cts):]:
        a.set_visible(False)
    fig.supylabel("proportion of the sample's cells", fontsize=9)
    from matplotlib.lines import Line2D
    h, lb = _sample_legend(shp, shape_by); h.append(plt.Rectangle((0, 0), 1, 1, fc="0.94", ec="0.4")); lb.append("fitted proportion and its 95 % interval")
    fig.legend(h, lb, loc="lower center", ncol=len(h), fontsize=7.5, frameon=False)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    if show:
        plt.show()
    return axs


_SHAPE_MARKERS = ["o", "^", "s", "D", "v"]


def _shapes(shape_by, sample_meta):
    """Sample -> marker for `shape_by` (None: circles for all)."""
    if shape_by is None:
        return None
    if sample_meta is None or shape_by not in sample_meta.columns:
        raise ValueError("shape_by needs sample_meta holding that column")
    v = sample_meta[shape_by].astype(str); lv = sorted(v.dropna().unique())
    if len(lv) > len(_SHAPE_MARKERS):
        raise ValueError(f"shape_by: at most {len(_SHAPE_MARKERS)} levels")
    return dict(markers={l: _SHAPE_MARKERS[i] for i, l in enumerate(lv)}, value=v)


def _sample_points(a, x, y, sel, color, shp, alpha):
    """The samples of one panel: filled when observed, open when the type has no cells (pseudocount); one marker per shape level."""
    obs = sel["count"].to_numpy() > 0
    groups = [(None, "o", np.ones(len(sel), bool))] if shp is None else \
        [(l, m, (shp["value"].reindex(sel.index).to_numpy() == l)) for l, m in shp["markers"].items()]
    for _, m, k in groups:
        a.scatter(x[k & obs], y[k & obs], s=16, marker=m, color=color, alpha=alpha, edgecolors="none", zorder=3)
        a.scatter(x[k & ~obs], y[k & ~obs], s=18, marker=m, facecolor="white", edgecolor=color, alpha=alpha, zorder=3)


def _sample_legend(shp, shape_by):
    from matplotlib.lines import Line2D
    if shp is None:
        return ([Line2D([], [], marker="o", ls="", color="0.25"), Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="0.25")],
                ["observed", "no cells (pseudocount)"])
    return ([Line2D([], [], marker=m, ls="", color="0.25") for m in shp["markers"].values()] + [Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor="0.25")],
            [f"{shape_by}: {l}" for l in shp["markers"]] + ["open: no cells (pseudocount)"])


def _composition_samples_numeric(comp, d, des, cts, ncols, influence_se, resid_thresh, show, shp=None, alpha=0.6, shape_by=None):
    """`composition_samples()` for a numeric tested variable (R: plotCodaSamples() with a numeric variable)."""
    plt = _plt(); xv = des.F[des.tested]; pr = comp.predicted
    nr = int(np.ceil(len(cts) / ncols)); nc = min(ncols, len(cts))
    fig, axs = _figure(2.7 * nc, 2.5 * nr + 0.6, ncols=nc, nrows=nr, squeeze=False)
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
    for a, ct in zip(axs.ravel(), cts):
        dd = d[d["celltype"] == ct].set_index("sample"); x = xv.reindex(dd.index).to_numpy(dtype=float); obs = dd["count"].to_numpy() > 0
        floor = dd.loc[obs, "proportion"].min() / 2 if obs.any() else 1e-4; y = np.where(obs, dd["proportion"], floor)
        _sample_points(a, x, y, dd, "0.2", shp, alpha)
        flag = ((np.abs(dd["influence"]) > influence_se) | (np.abs(dd["residual"]) > resid_thresh)).to_numpy()
        for xi, yi, nm in zip(x[flag], y[flag], dd.index[flag]):
            a.annotate(nm, (xi, yi), xytext=(-3, 2), textcoords="offset points", fontsize=5.5, ha="right")
        a.set_yscale("log"); a.tick_params(labelsize=7)
        a.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0))); a.yaxis.set_minor_formatter(NullFormatter())
        a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100 * v:.3g} %"))
        fc = pr.loc[ct, "target"] / pr.loc[ct, "baseline"] if pr is not None else float(np.exp(comp.loadings[ct]))
        f = fc if fc >= 1 else 1 / fc; fs = f"{f:.2f}" if f < 1.095 else f"{f:.2g}"   # small changes per unit keep two decimals, as R
        a.set_title(f"{ct}\n{fs}-fold {'higher' if fc >= 1 else 'lower'} per unit, padj {comp.p_adjusted[ct]:.2g}", loc="left", fontsize=7.5)
        a.grid(axis="y", color="0.93"); a.set_axisbelow(True)
    for a in axs.ravel()[len(cts):]:
        a.set_visible(False)
    from matplotlib.lines import Line2D
    for a in axs.ravel()[:len(cts)]:
        a.set_xlabel(des.tested, fontsize=7.5)
    fig.tight_layout(rect=(0.02, 0.06, 1, 1))   # room below for the legend
    fig.supylabel("proportion of the sample's cells", fontsize=9)
    h, lb = _sample_legend(shp, shape_by)
    fig.legend(h, lb, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=len(h), fontsize=7.5, frameon=False)
    if show:
        plt.show()
    return axs


def embeddings(adata, keys, titles=None, basis: str = "X_umap", ncols: int = 3, show: bool = True, **kw):
    """Several embedding panels side by side (R: cowplot of plotEmbedding()), one per column of `adata.obs` in
    `keys`, numeric columns on a sequential scale.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the embedding in ``obsm[basis]``.
    keys : sequence of str
        Columns of ``adata.obs`` to draw, one panel each.
    titles : sequence of str, optional
        Panel titles, one per key; None: the keys.
    basis : str, default "X_umap"
        Key of ``adata.obsm`` with the coordinates.
    ncols : int, default 3
        Panels per row.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.
    **kw
        Forwarded to ``embedding()`` for every panel (e.g. ``size``, ``font_size``).

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes (rows, cols)
        The panels; unused ones are hidden.
    """
    plt = _plt(); keys = list(keys); titles = titles or keys; nc = min(ncols, len(keys)); nr = int(np.ceil(len(keys) / nc))
    fig, axs = _figure(*_embed_size(np.asarray(adata.obsm[basis])[:, :2], nc, nr), ncols=nc, nrows=nr, squeeze=False)
    for a, k, t in zip(axs.ravel(), keys, titles):
        v = adata.obs[k]; num = pd.api.types.is_numeric_dtype(v) and not pd.api.types.is_bool_dtype(v)
        embedding(adata, k, t, basis=basis, ax=a, show=False, **({"symmetric": False, "cmap": "Spectral_r"} if num else {}), **kw)
    for a in axs.ravel()[len(keys):]:
        a.set_visible(False)
    fig.tight_layout()
    if show:
        plt.show()
    return axs


def program_scores(adata, programs, n: int | None = None, basis: str = "X_umap", ncols: int = 4, show: bool = True):
    """The gene programs' scores per cell on the embedding (the precision-weighted mean change of the program's genes),
    one panel each, as R's ``plotGeneProgramScores()``.

    Parameters
    ----------
    adata : anndata.AnnData
        The cells, with the embedding in ``obsm[basis]``.
    programs : GenePrograms
        The programs, the first element of ``tl.gene_programs()``; its scores are aligned to ``adata.obs_names``.
    n : int, optional
        Number of programs drawn, in the result's order (program 1 the most localized); None draws all.
    basis : str, default "X_umap"
        Key of ``adata.obsm`` with the coordinates.
    ncols : int, default 4
        Panels per row.
    show : bool, default True
        Call ``plt.show()`` at the end; False leaves the figure open for changes.

    Returns
    -------
    numpy.ndarray of matplotlib.axes.Axes (rows, columns)
        The panels.
    """
    plt = _plt(); names = list(programs.programs)[:n]
    nc = max(1, min(ncols, len(names))); nr = -(-len(names) // nc)
    fig, axs = _figure(*_embed_size(np.asarray(adata.obsm[basis])[:, :2], nc, nr), ncols=nc, nrows=nr, squeeze=False)
    for a in axs.ravel()[len(names):]:
        a.axis("off")
    # one color scale for all programs (the scores are on the same scale: the precision-weighted mean change of the program's
    # genes, log10), so one key serves the grid: in its first empty cell, or beside it
    vals = np.concatenate([programs.scores[p].to_numpy(dtype=float) for p in names]); vals = vals[np.isfinite(vals)]
    lim = float(np.nanpercentile(np.abs(vals), 99.5)) if len(vals) else 1.0
    for a, p in zip(axs.ravel(), names):
        embedding(adata, programs.scores[p].reindex(adata.obs_names), f"{p} ({len(programs.programs[p])} genes)", basis=basis, vmin=-lim, vmax=lim,
                  colorbar=False, ax=a, show=False)
    fig.tight_layout()
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    sm = ScalarMappable(norm=Normalize(-lim, lim), cmap=_cmap(DIVERGING, "cacoa")); free = axs.ravel()[len(names):]
    if len(free):
        cax = free[0].inset_axes([0.1, 0.2, 0.08, 0.6]); free[0].set_visible(True); free[0].axis("off")
        cb = fig.colorbar(sm, cax=cax)
    else:
        cb = fig.colorbar(sm, ax=list(axs.ravel()), shrink=0.4, aspect=15, pad=0.02)
    cb.set_label("mean change (log10)", fontsize=8); cb.ax.tick_params(labelsize=7)
    if show:
        plt.show()
    return axs


def figure(width: float, height: float, ncols: int = 1, nrows: int = 1, **kw):
    """A figure of `nrows` x `ncols` panels at the package's resolution (`DPI`), for combining plots with `ax=`; at most
    `PAGE_WIDTH` x `MAX_HEIGHT` inches (larger requests are cut to the limits). Results of one kind side by side need no figure:
    pass them as a list (e.g. ``composition([c1, c2], title=[...])``).

    Parameters
    ----------
    width : float
        Figure width in inches.
    height : float
        Figure height in inches.
    ncols : int, default 1
        Number of panels side by side.
    nrows : int, default 1
        Number of rows of panels.
    **kw
        Forwarded to ``matplotlib.pyplot.subplots()`` (e.g. ``sharey=True``, ``gridspec_kw``).

    Returns
    -------
    tuple of (matplotlib.figure.Figure, matplotlib.axes.Axes or numpy.ndarray of Axes)
        The figure and its axes (an array with more than one panel).
    """
    return _figure(width, height, ncols=ncols, nrows=nrows, **kw)
