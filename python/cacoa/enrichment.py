"""Gene-set enrichment of the DE results per cell type (R: cao$estimateEnrichment()), in numpy, without dependencies.

Two methods, on the genes' signed z-scores of the DE test (``Z``, R: the same):

- over-representation (``method="ora"``, R: ``type = "GO"``): per cell type and direction (up, down, all), the `n_top_genes` genes
  of largest |Z| against all tested genes of the cell type, a hypergeometric test per gene set, Benjamini-Hochberg over the sets;
- preranked GSEA (``method="gsea"``, R: ``type = "GSEA"``): all tested genes ranked by Z, the weighted Kolmogorov-Smirnov
  enrichment score of each set (weights |Z|, as GSEA with p = 1), normalized by the mean of the same-sign scores of random sets
  of the same size (NES), a nominal p-value against those, and the false-discovery rate of GSEA (Subramanian et al. 2005) from
  the random NES pooled over all sets. R uses fgsea's multilevel p-values with BH: the ranking and the scores are the same, the
  significance is estimated differently.

Gene sets: a dict of set name -> genes, a GMT file (`read_gmt()`), or a collection name for `gene_sets()`, which downloads the
GO collections of MSigDB (C5 for human, M5 for mouse, gene symbols; GO annotations propagated to the parent terms, as
R's org.Hs.eg.db) once and caches them.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

MSIGDB_RELEASE = "2024.1"
_COLLECTIONS = {"GO:BP": "go.bp", "GO:CC": "go.cc", "GO:MF": "go.mf"}


def read_gmt(path) -> dict:
    """Gene sets of a GMT file (one set per line: name, description, genes, tab-separated; Enrichr's text libraries too).

    Parameters
    ----------
    path : str or pathlib.Path
        The file.

    Returns
    -------
    dict of str to list of str
        Set name -> genes.
    """
    out = {}
    for line in Path(path).read_text().splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            out[parts[0]] = [g for g in parts[2:] if g]
    return out


def gene_sets(collection: str = "GO:BP", organism: str = "human", cache_dir=None, url: str | None = None, force: bool = False) -> dict:
    """A GO collection of MSigDB (release 2024.1, gene symbols), downloaded once and cached.

    Parameters
    ----------
    collection : {"GO:BP", "GO:CC", "GO:MF"}, default "GO:BP"
        Biological process, cellular component or molecular function.
    organism : {"human", "mouse"}, default "human"
        MSigDB's human (C5) or mouse (M5) collection.
    cache_dir : str or pathlib.Path, optional
        Where the file is kept; None uses the package's cache folder (that of `cacoa.datasets`).
    url : str, optional
        Another GMT location (e.g. a newer release); then `collection` and `organism` only name the cached file.
    force : bool, default False
        Download again even when cached.

    Returns
    -------
    dict of str to list of str
        Set name (e.g. ``GOBP_T_CELL_ACTIVATION``) -> genes.
    """
    import urllib.request
    from .datasets import _cache_dir
    if collection not in _COLLECTIONS:
        raise ValueError(f"collection must be one of {', '.join(_COLLECTIONS)}")
    if organism not in ("human", "mouse"):
        raise ValueError("organism must be 'human' or 'mouse'")
    sp, pre = ("Hs", "c5") if organism == "human" else ("Mm", "m5")
    name = f"{pre}.{_COLLECTIONS[collection]}.v{MSIGDB_RELEASE}.{sp}.symbols.gmt"
    url = url or f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_RELEASE}.{sp}/{name}"
    path = (Path(cache_dir) if cache_dir else _cache_dir()) / "genesets"; path.mkdir(parents=True, exist_ok=True); path = path / name
    if force or not path.exists():
        print(f"downloading {url} to {path}")
        tmp = path.with_suffix(".part"); urllib.request.urlretrieve(url, tmp); tmp.replace(path)
    return read_gmt(path)


def _as_sets(sets, organism: str = "human") -> dict:
    if isinstance(sets, dict):
        return sets
    if isinstance(sets, str) and sets in _COLLECTIONS:
        return gene_sets(sets, organism)
    return read_gmt(sets)


def _bh(p: np.ndarray) -> np.ndarray:
    from .composition import bh_adjust
    out = np.full(len(p), np.nan); ok = np.isfinite(p)
    out[ok] = bh_adjust(p[ok])
    return out


def ora(genes, universe, sets: dict, min_size: int = 10, max_size: int = 500) -> pd.DataFrame:
    """Over-representation of gene sets among `genes` (hypergeometric test, R: clusterProfiler's enricher).

    Parameters
    ----------
    genes : sequence of str
        The selected genes.
    universe : sequence of str
        All genes that could have been selected (the tested genes); the sets are restricted to them.
    sets : dict of str to list of str
        Gene sets.
    min_size, max_size : int, default 10 and 500
        Sets with fewer or more genes in the universe are left out.

    Returns
    -------
    pandas.DataFrame
        One row per set, by p-value: ``term``, ``size`` (genes in the universe), ``overlap``, ``expected``, ``ratio`` (overlap /
        expected), ``pvalue``, ``padj`` (BH) and ``genes`` (the overlapping genes, "/"-separated).
    """
    U = pd.Index(pd.unique(np.asarray(universe, dtype=str))); sel = set(map(str, genes)) & set(U)
    N, n = len(U), len(sel); rows = []
    for term, gs in sets.items():
        g = set(gs) & set(U); K = len(g)
        if K < min_size or K > max_size:
            continue
        ov = g & sel; k = len(ov)
        rows.append((term, K, k, n * K / N if N else np.nan, stats.hypergeom.sf(k - 1, N, K, n) if k > 0 else 1.0, "/".join(sorted(ov))))
    d = pd.DataFrame(rows, columns=["term", "size", "overlap", "expected", "pvalue", "genes"])
    d["ratio"] = d["overlap"] / d["expected"]; d["padj"] = _bh(d["pvalue"].to_numpy())
    return d[["term", "size", "overlap", "expected", "ratio", "pvalue", "padj", "genes"]].sort_values("pvalue", kind="stable").reset_index(drop=True)


def _es(pos_sorted: np.ndarray, w: np.ndarray, N: int) -> np.ndarray:
    """Enrichment scores of many sets of one size: `pos_sorted` (sets x k) sorted 0-based ranks, `w` the |score| per rank."""
    k = pos_sorted.shape[1]
    hw = w[pos_sorted]; tot = hw.sum(axis=1, keepdims=True); tot[tot == 0] = 1
    p_hit = np.cumsum(hw, axis=1) / tot                                   # after each hit
    misses_before = pos_sorted - np.arange(k)[None, :]                     # genes not in the set before each hit
    p_miss = misses_before / (N - k)
    top = p_hit - p_miss                                                    # at each hit
    bot = np.concatenate([np.zeros((len(pos_sorted), 1)), p_hit[:, :-1]], axis=1) - p_miss   # just before each hit
    mx, mn = top.max(axis=1), bot.min(axis=1)
    return np.where(mx >= -mn, mx, mn)


def gsea(scores: pd.Series, sets: dict, min_size: int = 10, max_size: int = 500, n_perm: int = 1000, seed: int = 1) -> pd.DataFrame:
    """Preranked GSEA of `scores` (GSEA with weight 1; NES and the pooled FDR of Subramanian et al. 2005).

    Parameters
    ----------
    scores : pandas.Series
        Gene -> score (the DE test's signed z, ``Z``); genes are ranked by decreasing score.
    sets : dict of str to list of str
        Gene sets; restricted to the scored genes.
    min_size, max_size : int, default 10 and 500
        Sets with fewer or more scored genes are left out.
    n_perm : int, default 1000
        Random gene sets per set size for the null distribution.
    seed : int, default 1
        Seed of the random sets.

    Returns
    -------
    pandas.DataFrame
        One row per set, by p-value: ``term``, ``size``, ``ES``, ``NES``, ``pvalue`` (nominal, against random sets of the same
        size), ``padj`` (the GSEA false-discovery rate from the null NES pooled over all sets, at least one null draw's share) and ``leading_edge`` (the genes
        up to the score's extreme, "/"-separated).
    """
    s = pd.Series(scores, dtype=float).dropna(); s = s[~s.index.duplicated()].sort_values(ascending=False, kind="stable")
    genes = s.index.astype(str); N = len(s); w = np.abs(s.to_numpy()); rank = pd.Series(np.arange(N), index=genes)
    terms, pos = [], []
    for term, gs in sets.items():
        p = np.sort(rank.reindex(pd.unique(np.asarray(gs, dtype=str))).dropna().to_numpy().astype(int))
        if min_size <= len(p) <= max_size:
            terms.append(term); pos.append(p)
    if not terms:
        return pd.DataFrame(columns=["term", "size", "ES", "NES", "pvalue", "padj", "leading_edge"])
    sizes = np.array([len(p) for p in pos]); rng = np.random.default_rng(seed)
    # random gene sets: the first k genes of n_perm random orders (nested sets, as fgsea's simple method), drawn once
    R0 = np.argsort(rng.random((n_perm, N)), axis=1)[:, :sizes.max()]
    es = np.empty(len(terms)); null = {}
    for k in np.unique(sizes):
        idx = np.flatnonzero(sizes == k)
        es[idx] = _es(np.vstack([pos[i] for i in idx]), w, N)
        null[k] = _es(np.sort(R0[:, :k], axis=1), w, N)
    nes = np.empty(len(terms)); pv = np.empty(len(terms)); null_nes = []
    for k, nl in null.items():
        mpos, mneg = nl[nl >= 0].mean() if (nl >= 0).any() else np.nan, -nl[nl < 0].mean() if (nl < 0).any() else np.nan
        idx = np.flatnonzero(sizes == k)
        for i in idx:
            if es[i] >= 0:
                nes[i] = es[i] / mpos; pv[i] = (np.sum(nl >= es[i]) + 1) / (np.sum(nl >= 0) + 1)
            else:
                nes[i] = es[i] / mneg; pv[i] = (np.sum(nl <= es[i]) + 1) / (np.sum(nl < 0) + 1)
        nn = np.where(nl >= 0, nl / mpos, nl / mneg); null_nes.append(np.repeat(nn[None, :], len(idx), axis=0).ravel())
    pooled = np.concatenate(null_nes); pos_null, neg_null = np.sort(pooled[pooled >= 0]), np.sort(pooled[pooled < 0])
    obs_pos, obs_neg = np.sort(nes[nes >= 0]), np.sort(nes[nes < 0])
    fdr = np.empty(len(terms))
    for i, x in enumerate(nes):   # GSEA FDR: share of null NES at least as extreme over the share of observed NES at least as extreme
        if x >= 0:
            fn = max(len(pos_null) - np.searchsorted(pos_null, x), 1) / max(len(pos_null), 1); fo = (len(obs_pos) - np.searchsorted(obs_pos, x)) / max(len(obs_pos), 1)
        else:
            fn = max(np.searchsorted(neg_null, x, side="right"), 1) / max(len(neg_null), 1); fo = np.searchsorted(obs_neg, x, side="right") / max(len(obs_neg), 1)
        # (the null share is floored at one null draw: the permutation resolution, never an FDR of 0)
        fdr[i] = min(1.0, fn / fo) if fo > 0 else 1.0
    le = []
    for i, p in enumerate(pos):   # leading edge: the set's genes up to the maximum (positive ES) or from the minimum (negative) of the running sum
        hw = w[p]; tot = hw.sum() if hw.sum() > 0 else 1.0; cs = np.cumsum(hw) / tot; miss = (p - np.arange(len(p))) / (N - len(p))
        if es[i] >= 0:
            le.append("/".join(genes[p[:int(np.argmax(cs - miss)) + 1]]))
        else:
            le.append("/".join(genes[p[int(np.argmin(np.concatenate([[0.0], cs[:-1]]) - miss)):]]))
    d = pd.DataFrame({"term": terms, "size": sizes, "ES": es, "NES": nes, "pvalue": pv, "padj": fdr, "leading_edge": le})
    return d.sort_values(["pvalue", "padj"], kind="stable").reset_index(drop=True)


@dataclass
class Enrichment:
    """Gene-set enrichment per cell type (R: the results of cao$estimateEnrichment()).

    Attributes
    ----------
    results : dict of str to pandas.DataFrame
        Cell type -> the table of `gsea()` (method "gsea") or of `ora()` with a ``direction`` column (up, down, all; method "ora").
    method : str
        "gsea" or "ora".
    settings : dict
        The arguments of the run.
    """
    results: dict
    method: str
    settings: dict = field(default_factory=dict)

    def table(self, p_adj: float = 0.05) -> pd.DataFrame:
        """All cell types in one table (``celltype`` first), the sets at adjusted p below `p_adj`, by adjusted p."""
        parts = [d.assign(celltype=ct) for ct, d in self.results.items() if len(d)]
        if not parts:
            return pd.DataFrame()
        d = pd.concat(parts, ignore_index=True); d = d[d["padj"] < p_adj]
        return d[["celltype"] + [c for c in d.columns if c != "celltype"]].sort_values("padj", kind="stable").reset_index(drop=True)


def enrichment(de, sets="GO:BP", method: str = "gsea", organism: str = "human", n_top_genes: int = 500, min_size: int = 10, max_size: int = 500,
               n_perm: int = 1000, seed: int = 1) -> Enrichment:
    """Gene-set enrichment of DE results per cell type (R: cao$estimateEnrichment(type = "GSEA" or "GO")).

    Parameters
    ----------
    de : DEResults
        From ``tl.de_per_cell_type()``; its tables carry the signed z-scores ``Z``.
    sets : dict, str or pathlib.Path, default "GO:BP"
        Gene sets: a dict (name -> genes), a GMT file, or a collection of `gene_sets()` ("GO:BP", "GO:CC", "GO:MF").
    method : {"gsea", "ora"}, default "gsea"
        Preranked GSEA on all tested genes, or over-representation of the top genes.
    organism : {"human", "mouse"}, default "human"
        For a collection name in `sets`.
    n_top_genes : int, default 500
        ORA: the genes of largest |Z| per direction (R: ``n.top.genes``).
    min_size, max_size : int, default 10 and 500
        Gene-set sizes considered (genes among the tested ones; R: ``min.gs.size``, ``max.gs.size``).
    n_perm : int, default 1000
        GSEA: random gene sets per set size.
    seed : int, default 1
        GSEA: seed of the random sets.

    Returns
    -------
    Enrichment
        Per cell type the table of the method; ``table()`` merges them.
    """
    from ._checks import check_choice
    check_choice("method", method, ("gsea", "ora"))
    gs = _as_sets(sets, organism); out = {}
    for ct, res in de.results.items():
        d = res[res["Z"].notna()] if "Z" in res.columns else res
        z = pd.Series(d["Z"].to_numpy(dtype=float), index=d["Gene"].astype(str))
        if method == "gsea":
            out[ct] = gsea(z, gs, min_size, max_size, n_perm, seed)
        else:
            parts = []
            for direction, sel in [("up", z[z > 0]), ("down", z[z < 0]), ("all", z)]:
                top = sel.abs().sort_values(ascending=False, kind="stable").index[:n_top_genes]
                parts.append(ora(top, z.index, gs, min_size, max_size).assign(direction=direction))
            out[ct] = pd.concat(parts, ignore_index=True)
    return Enrichment(results=out, method=method, settings=dict(sets=sets if isinstance(sets, str) else "custom", organism=organism, n_top_genes=n_top_genes,
                                                               min_size=min_size, max_size=max_size, n_perm=n_perm, seed=seed))
