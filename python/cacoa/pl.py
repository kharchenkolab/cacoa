"""Plots of the results (matplotlib): `embedding()` colors the cells of an AnnData object by a value or a label, `composition()`
and `expression_shifts()` draw the per-cell-type results as bars with their significance, `density_map()` and `shift_map()`
draw a map on the embedding next to its calls. Every function returns the matplotlib axes; `show=False` leaves the figure
open for changes."""
from __future__ import annotations

import numpy as np
import pandas as pd


def _plt():
    import matplotlib.pyplot as plt
    return plt


def embedding(adata, values=None, title: str = "", basis: str = "X_umap", categorical: bool | None = None, cmap: str = "RdBu_r", symmetric: bool = True,
              size: float = 2.0, label: bool = True, ax=None, show: bool = True):
    """The cells on `adata.obsm[basis]`, colored by `values` (a column name of `adata.obs`, or one value per cell; None: no color).
    Categorical values get one color per level with the level's name at its median position; numeric values a color scale,
    symmetric about 0 by default, with cells without a finite value in grey."""
    plt = _plt(); ax = ax or plt.gca(); xy = np.asarray(adata.obsm[basis])
    if values is None:
        ax.scatter(xy[:, 0], xy[:, 1], s=size, c="lightgrey", rasterized=True)
    else:
        v = adata.obs[values] if isinstance(values, str) else values
        v = v.reindex(adata.obs_names) if isinstance(v, pd.Series) and not v.index.equals(adata.obs_names) else v
        v = np.asarray(v)
        if categorical is None:
            categorical = not np.issubdtype(np.asarray(v).dtype, np.number)
        if categorical:
            cats = pd.Categorical(v)
            for i, c in enumerate(cats.categories):
                m = np.asarray(cats == c); ax.scatter(xy[m, 0], xy[m, 1], s=size, c=[plt.cm.tab20(i % 20)], label=str(c), rasterized=True)
                if label:
                    ax.text(np.median(xy[m, 0]), np.median(xy[m, 1]), str(c), fontsize=6, ha="center")
        else:
            v = v.astype(float); fin = np.isfinite(v)
            ax.scatter(xy[~fin, 0], xy[~fin, 1], s=size, c="lightgrey", rasterized=True)
            lim = np.nanpercentile(np.abs(v[fin]), 99) if symmetric and fin.any() else None
            sc = ax.scatter(xy[fin, 0], xy[fin, 1], s=size, c=v[fin], cmap=cmap, vmin=-lim if symmetric else None, vmax=lim, rasterized=True)
            plt.colorbar(sc, ax=ax, shrink=0.6)
    ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])
    if show:
        plt.show()
    return ax


def _bars(values: pd.Series, se: pd.Series | None, significant: pd.Series, xlabel: str, ax=None, show: bool = True, order: str = "loading"):
    plt = _plt()
    if order not in ("loading", "magnitude"):
        raise ValueError("order must be 'loading' or 'magnitude'")
    o = values.sort_values() if order == "loading" else values.reindex(values.abs().sort_values().index)   # the largest on top
    ax = ax or plt.subplots(figsize=(7, 0.28 * len(o) + 1))[1]
    ax.barh(o.index, o.to_numpy(), xerr=None if se is None else se.reindex(o.index).to_numpy(), color=np.where(significant.reindex(o.index).to_numpy(), "#d73027", "grey"))
    ax.axvline(0, color="black", lw=0.5); ax.set_xlabel(xlabel)
    if show:
        plt.show()
    return ax


def composition(comp, alpha: float = 0.05, order: str = "loading", ax=None, show: bool = True):
    """The clr loadings per cell type with their standard errors; red where the adjusted p-value is below `alpha`. `order`:
    by the loading (default) or by its magnitude, the largest on top."""
    return _bars(comp.loadings, comp.se, comp.p_adjusted < alpha, f"clr loading (red: padj < {alpha:g})", ax, show, order)


def expression_shifts(res, alpha: float = 0.05, order: str = "loading", ax=None, show: bool = True):
    """The per-cell-type statistic of an expression-shift result (gsd: the statistic; the distance model: the normalized shift),
    red where the adjusted p-value is below `alpha`."""
    if hasattr(res, "wide"):   # the distance model
        w = res.wide.set_index("celltype"); col = "shift.norm" if "shift.norm" in w.columns else "shift"
        padj = w["padj.shift"] if "padj.shift" in w.columns else w["p.shift"]
        return _bars(w[col], None, padj < alpha, f"{col} (red: {'padj' if 'padj.shift' in w.columns else 'p'} < {alpha:g})", ax, show, order)
    g = res.results.set_index("celltype")
    return _bars(g["statistic"], None, g["padj"] < alpha, f"gsd statistic (red: padj < {alpha:g})", ax, show, order)


def _map(adata, cells: pd.DataFrame, value_col: str, title: str, cmap: str, symmetric: bool, alpha: float, basis: str, show: bool):
    plt = _plt(); fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    v = cells[value_col].reindex(adata.obs_names); q = cells["q"].reindex(adata.obs_names).to_numpy()
    embedding(adata, v, title, basis=basis, cmap=cmap, symmetric=symmetric, ax=ax[0], show=False)
    embedding(adata, np.where(q < alpha, v.to_numpy(), np.nan), f"cells at q < {alpha:g}", basis=basis, cmap=cmap, symmetric=symmetric, ax=ax[1], show=False)
    if show:
        plt.show()
    return ax


def density_map(adata, dm, alpha: float = 0.1, basis: str = "X_umap", show: bool = True):
    """The density map on the embedding: the signed effect per cell, and the cells called at FDR `alpha`."""
    return _map(adata, dm.cells, "effect", "density shift (signed effect)", "RdBu_r", True, alpha, basis, show)


def shift_map(adata, sm, alpha: float = 0.1, basis: str = "X_umap", show: bool = True):
    """The expression-shift map on the embedding: the standardized statistic per cell, and the cells called at FDR `alpha`."""
    return _map(adata, sm.cells, "stat", "expression shift (z)", "Reds", False, alpha, basis, show)


def map_summary(adata, m, group_key: str = "cell_type", alpha: float = 0.1) -> pd.Series:
    """The share of cells called at FDR `alpha` per group (cell type), from a density or shift map."""
    q = m.cells["q"].reindex(adata.obs_names)
    return q.groupby(adata.obs[group_key].to_numpy()).apply(lambda x: float(np.mean(x < alpha))).sort_values(ascending=False)
