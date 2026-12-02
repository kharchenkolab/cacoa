"""Gene programs on the shift map's per-gene evidence (plan: GENE_PROGRAMS_PLAN.md, option 1): groups of genes whose condition
effect rises and falls together across the cells. The input is the map's per-cell gene evidence (`ShiftMap.genes`, from
`shift_map(..., keep_genes=True)`): per cell and gene the contrast estimate beta of the gsd statistic, scattered from the tested
neighborhoods, and its precision. Genes changed in at least `min_cell_frac` of the tested cells (``|z|`` above `z_min`) are
clustered by the precision-weighted correlation of their change profiles across the cells (k-medoids, the number of programs
given or chosen by the silhouette), each program scored per cell by the precision-weighted mean change of its genes, with
gene loadings (the correlation of the gene's profile with the program's score). Descriptive: programs found on the data are
not tested on it (see `split_test()` for a split-sample test).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _weighted_corr(B: np.ndarray, W: np.ndarray) -> np.ndarray:
    """Pairwise precision-weighted correlation of the columns of B (n_cells x n_genes) with weights sqrt(W_g W_h) per cell.

    For each pair the weighted means, covariance and variances are sums over the cells of products of S = sqrt(W), S*B and
    S*B^2, so all pairs come from five matrix products (BLAS) instead of a loop over the genes."""
    S = np.sqrt(W); SB = S * B; SB2 = SB * B
    ws = S.T @ S; sb = SB.T @ S                  # [g, h]: sum s_g s_h ; sum s_g s_h B_g
    with np.errstate(all="ignore"):
        ws = np.where(ws > 0, ws, np.nan)
        mg = sb / ws; mh = mg.T                  # the pair's weighted means of gene g and of gene h
        cov = SB.T @ SB - mg * mh * ws
        m2 = SB2.T @ S; vg = m2 - mg ** 2 * ws; vh = vg.T
        vg[~(vg > 1e-10 * np.abs(m2))] = np.nan; vh = vg.T   # a variance at rounding level (a constant gene over the pair's cells): undefined, 0 below
        C = cov / np.sqrt(vg * vh)
    C = np.nan_to_num((C + C.T) / 2, nan=0.0); np.fill_diagonal(C, 1.0)
    return C


def _weighted_corr_loop(B: np.ndarray, W: np.ndarray) -> np.ndarray:
    """The gene-by-gene form of `_weighted_corr()` (reference for the tests)."""
    G = B.shape[1]; C = np.eye(G)
    sw = np.sqrt(W)
    for g in range(G):
        w = sw[:, g:g + 1] * sw                 # cells x genes: sqrt(W_g W_h)
        ws = w.sum(axis=0); ws[ws == 0] = np.nan
        mg = (w * B[:, g:g + 1]).sum(axis=0) / ws; mh = (w * B).sum(axis=0) / ws
        dg = B[:, g:g + 1] - mg; dh = B - mh
        cov = (w * dg * dh).sum(axis=0); vg = (w * dg * dg).sum(axis=0); vh = (w * dh * dh).sum(axis=0)
        with np.errstate(all="ignore"):
            C[g] = cov / np.sqrt(vg * vh)
    C[~np.isfinite(C)] = np.nan
    C = np.nan_to_num((C + C.T) / 2, nan=0.0); np.fill_diagonal(C, 1.0)
    return C


def pam(D: np.ndarray, k: int) -> np.ndarray:
    """Partitioning around medoids on a distance matrix, as R's cluster::pam(): the BUILD phase (the medoid minimizing the total
    distance first, then each next one with the largest decrease of it), then SWAP (the medoid / non-medoid exchange with the
    largest decrease, until none decreases it). Deterministic. Labels 0..k-1, numbered by medoid order.

    Parameters
    ----------
    D : numpy.ndarray of float (items x items)
        Symmetric distance matrix.
    k : int
        Number of clusters.

    Returns
    -------
    numpy.ndarray of int (items,)
        Cluster label per item.
    """
    D = np.asarray(D, dtype=float); n = D.shape[0]
    if not 1 <= k <= n:
        raise ValueError("k must be between 1 and the number of items")
    med = [int(np.argmin(D.sum(axis=0)))]; d1 = D[:, med[0]].copy()
    while len(med) < k:   # BUILD
        gain = np.maximum(d1[:, None] - D, 0).sum(axis=0); gain[med] = -np.inf
        j = int(np.argmax(gain)); med.append(j); d1 = np.minimum(d1, D[:, j])
    med = np.array(med)
    while True:   # SWAP: the best exchange of a medoid m with a non-medoid h
        Dm = D[:, med]; order = np.argsort(Dm, axis=1, kind="stable"); near = order[:, 0]
        d1 = Dm[np.arange(n), near]; d2 = Dm[np.arange(n), order[:, 1]] if k > 1 else np.full(n, np.inf)
        best, bm, bh = -1e-12, -1, -1
        nonmed = np.setdiff1d(np.arange(n), med)
        for mi in range(k):
            own = near == mi   # the items whose nearest medoid is m: without m they go to h or their second nearest
            Dh = D[:, nonmed]
            new = np.where(own[:, None], np.minimum(Dh, d2[:, None]), np.minimum(Dh, d1[:, None]))
            delta = (new - d1[:, None]).sum(axis=0); j = int(np.argmin(delta))
            if delta[j] < best:
                best, bm, bh = delta[j], mi, int(nonmed[j])
        if bm < 0:
            break
        med[bm] = bh
    return np.argmin(D[:, med], axis=1)


def k_medoids(D: np.ndarray, k: int, seed: int = 1, max_iter: int = 50, n_init: int = 5) -> np.ndarray:
    """k-medoids on a distance matrix (the alternating assignment / medoid update, several seeded starts): labels 0..k-1.

    Parameters
    ----------
    D : numpy.ndarray of float (items x items)
        Symmetric distance matrix.
    k : int
        Number of clusters (at most the number of items).
    seed : int, default 1
        Seed of the random initial medoids.
    max_iter : int, default 50
        Most assignment / update rounds per start.
    n_init : int, default 5
        Number of random starts; the one with the smallest total distance to the medoids is kept.

    Returns
    -------
    numpy.ndarray of int (items,)
        Cluster label per item, in 0..k-1.
    """
    n = D.shape[0]; rng = np.random.default_rng(seed); best = None; best_cost = np.inf
    for _ in range(n_init):
        med = rng.choice(n, k, replace=False)
        for _ in range(max_iter):
            lab = np.argmin(D[:, med], axis=1)
            new = np.array([np.flatnonzero(lab == c)[np.argmin(D[np.ix_(lab == c, lab == c)].sum(axis=1))] if np.any(lab == c) else med[c] for c in range(k)])
            if np.array_equal(np.sort(new), np.sort(med)):
                break
            med = new
        lab = np.argmin(D[:, med], axis=1); cost = D[np.arange(n), med[lab]].sum()
        if cost < best_cost:
            best_cost, best = cost, lab.copy()
    return best


def silhouette(D: np.ndarray, lab: np.ndarray) -> float:
    """Mean silhouette width of a clustering on a distance matrix.

    Parameters
    ----------
    D : numpy.ndarray of float (items x items)
        Symmetric distance matrix.
    lab : numpy.ndarray of int (items,)
        Cluster label per item, in 0..k-1.

    Returns
    -------
    float
        The mean silhouette over the items; -1 when there is a single cluster.
    """
    n = D.shape[0]; k = lab.max() + 1
    if k < 2:
        return -1.0
    s = np.zeros(n)
    for i in range(n):
        own = lab == i * 0 + lab[i]; own[i] = False
        a = D[i, own].mean() if own.any() else 0.0
        b = min(D[i, lab == c].mean() for c in range(k) if c != lab[i] and np.any(lab == c))
        s[i] = (b - a) / max(a, b) if max(a, b) > 0 else 0.0
    return float(s.mean())


@dataclass
class GenePrograms:
    """Gene programs found on the shift map's gene evidence (the output of `gene_programs()`).

    Attributes
    ----------
    programs : dict of str -> list of str
        Per program ("P1", "P2", ...) its genes.
    scores : pandas.DataFrame (n_cells x programs)
        Per cell the precision-weighted mean change of the program's genes (NaN where no gene carries evidence).
    loadings : pandas.DataFrame (n_genes x programs)
        Correlation of each clustered gene's z profile with the program's score over the tested cells.
    genes : pandas.DataFrame
        Per clustered gene: ``gene``, ``program``, ``cell_frac`` (share of tested cells changed) and ``mean_abs_z``.
    similarity : pandas.DataFrame (n_genes x n_genes)
        Precision-weighted correlation of the clustered genes' change profiles.
    settings : dict
        ``n_programs``, ``silhouette`` (of the chosen number), ``silhouettes`` (per candidate), the filters, gene and cell
        counts, and the seed.
    """
    programs: dict                  # program -> list of genes
    scores: pd.DataFrame            # cells x programs: the precision-weighted mean change of the program's genes
    loadings: pd.DataFrame          # genes x programs: the correlation of the gene's z profile with the program's score
    genes: pd.DataFrame             # per clustered gene: program, share of cells changed, mean |z|
    similarity: pd.DataFrame        # genes x genes weighted correlation (the clustered genes)
    settings: dict

    def top_genes(self, n: int = 6) -> pd.DataFrame:
        """One row per program: its number of genes, its localization and its `n` genes most correlated with the program's
        score (as R's ``sim.scores``, the order of ``plotGeneProgramGenes()``)."""
        loc = self.settings.get("localization", {}); rows = []
        for p, genes in self.programs.items():
            top = self.loadings.loc[genes, p].sort_values(ascending=False).index[:n]
            rows.append(dict(program=p, n_genes=len(genes), localization=loc.get(p, np.nan), top_genes=", ".join(top)))
        return pd.DataFrame(rows).set_index("program")

    def __repr__(self):
        return f"GenePrograms({len(self.programs)} programs over {sum(len(g) for g in self.programs.values())} genes; silhouette {self.settings.get('silhouette', float('nan')):.3f})"


def gene_programs(evidence, gene_names=None, cell_names=None, n_programs: int | None = 10, candidates=range(2, 11), min_cell_frac: float = 0.01, z_min: float = 2.0,
                  z_clip: float = 5.0, max_genes: int = 1000, seed: int = 1, method: str = "pam") -> GenePrograms:
    """Programs from a `GeneEvidence` (see the module docstring): genes changed in enough tested cells, clustered by the
    precision-weighted correlation of their change profiles (k-medoids; the number given or chosen by the silhouette).

    Parameters
    ----------
    evidence : GeneEvidence
        Per-cell gene evidence (``ShiftMap.genes`` from ``shift_map(..., keep_genes=True)``); at least 10 cells carry evidence.
    gene_names : sequence of str (n_genes,), optional
        Names of the columns of the evidence; None takes them from ``evidence.genes`` (set by ``shift_map``).
    cell_names : array-like (n_cells,), optional
        Index of ``scores``; None uses 0..cells-1.
    n_programs : int or None, default 10
        Number of programs (R: ``n.programs = 10``); None chooses among `candidates` by the largest mean silhouette.
    candidates : iterable of int, default range(2, 11)
        Numbers of programs tried when `n_programs` is None (those below the number of kept genes).
    min_cell_frac : float, default 0.01
        Keep genes with abs(z) >= `z_min` in at least this share of the tested cells (at least 4 genes must remain).
    z_min : float, default 2.0
        abs(z) at which a gene counts as changed in a cell.
    z_clip : float, default 5.0
        The z-scores are clipped to +-`z_clip` for the program loadings and the mean |z| per gene (R: `max.z`), so that a few
        extreme cells do not carry a correlation; the clustering uses the precision-weighted estimates and is not affected.
    max_genes : int, default 1000
        At most this many genes are clustered (those changed in the largest share of cells).
    seed : int, default 1
        Seed of the k-medoids starts.
    method : {"pam", "ward"}, default "pam"
        Clustering of the genes' effects on their precision-weighted correlation: partitioning around medoids (as R's
        cluster::pam) or Ward's hierarchical clustering (R: ``method``). The programs are numbered from the most to the least
        localized (``settings["localization"]``).

    Returns
    -------
    GenePrograms
        ``programs`` (genes per program), ``scores`` (n_cells x programs), ``loadings``, ``genes``, ``similarity`` and ``settings``.
    """
    if gene_names is None:
        gene_names = getattr(evidence, "genes", None)
        if gene_names is None:
            raise ValueError("gene_names is needed: the evidence carries no gene names")
    beta = sp.csr_matrix(evidence.beta); prec = sp.csr_matrix(evidence.prec); n_cells, n_genes = beta.shape
    if len(gene_names) != n_genes:
        raise ValueError(f"{len(gene_names)} gene names for {n_genes} columns of evidence")
    tested = np.flatnonzero(np.asarray((prec > 0).sum(axis=1)).ravel() > 0)
    if len(tested) < 10:
        raise ValueError("fewer than 10 cells carry gene evidence")
    z = evidence.z()
    changed = np.asarray((abs(z) >= z_min).sum(axis=0)).ravel() / len(tested)
    keep = np.flatnonzero(changed >= min_cell_frac)
    if len(keep) > max_genes:
        keep = keep[np.argsort(-changed[keep], kind="stable")[:max_genes]]
    if len(keep) < 4:
        raise ValueError("fewer than 4 genes changed in the required share of the cells")
    from ._checks import check_choice
    check_choice("method", method, ("pam", "ward"))
    W = prec[tested][:, keep].toarray(); B = np.where(W > 0, beta[tested][:, keep].toarray(), 0.0)
    cap = float(np.quantile(np.abs(B[W > 0]), 0.995)) if (W > 0).any() else 0.0   # (R: as estimateGenePrograms(source = "shift.map"))
    if cap > 0:
        B = np.clip(B, -cap, cap)
    C = _weighted_corr(B, W); D = 1 - C

    def cluster(k):
        if method == "pam":
            return pam(D, k)
        from scipy.cluster.hierarchy import fcluster, linkage
        from scipy.spatial.distance import squareform
        Dd = D.copy(); np.fill_diagonal(Dd, 0); Dd = (Dd + Dd.T) / 2
        return fcluster(linkage(squareform(np.maximum(Dd, 0), checks=False), method="ward"), k, criterion="maxclust") - 1

    labs = {}; sil = {}
    ks = [n_programs] if n_programs is not None else [k for k in candidates if k < len(keep)]
    for k in ks:
        labs[k] = cluster(k); sil[k] = silhouette(D, labs[k])
    k = max(ks, key=lambda kk: sil[kk]); lab = labs[k]; uniq = np.unique(lab)
    # scores: the precision-weighted mean effect of the program's genes per cell (NaN without an estimate)
    Bc = np.where(prec[:, keep].toarray() > 0, np.clip(beta[:, keep].toarray(), -cap, cap) if cap > 0 else beta[:, keep].toarray(), 0.0); Wc = prec[:, keep].toarray()
    raw = np.full((n_cells, len(uniq)), np.nan)
    with np.errstate(all="ignore"):
        for j, c in enumerate(uniq):
            cols = lab == c; raw[:, j] = (Bc[:, cols] * Wc[:, cols]).sum(axis=1) / Wc[:, cols].sum(axis=1)
    raw[~np.isfinite(raw)] = np.nan
    # localization: the share of a score's mean square over the cells that is variation rather than a uniform level; program 1 the most localized
    loc = np.array([1 - np.nanmean(raw[:, j]) ** 2 / np.nanmean(raw[:, j] ** 2) if np.nanmean(raw[:, j] ** 2) > 0 else 0.0 for j in range(len(uniq))])
    order = np.argsort(-loc, kind="stable"); newlab = {int(uniq[j]): r for r, j in enumerate(order)}
    lab = np.array([newlab[int(c)] for c in lab]); raw = raw[:, order]; loc = loc[order]
    names = np.asarray(list(gene_names))[keep]
    programs = {f"P{c + 1}": [str(g) for g in names[lab == c]] for c in range(k)}
    idx = cell_names if cell_names is not None else np.arange(n_cells)
    scores_df = pd.DataFrame(raw, index=idx, columns=list(programs))
    B0 = np.where(Wc > 0, Bc, np.nan); load = np.zeros((len(keep), k))   # the gene's correlation with each program's score, over the cells with an estimate
    for c in range(k):
        sc = raw[:, c]
        for i in range(len(keep)):
            ok = np.isfinite(B0[:, i]) & np.isfinite(sc)
            load[i, c] = np.corrcoef(B0[ok, i], sc[ok])[0, 1] if ok.sum() > 2 and B0[ok, i].std() > 0 and sc[ok].std() > 0 else 0.0
    loadings = pd.DataFrame(load, index=names, columns=list(programs))
    Zq = np.clip(z[tested][:, keep].toarray(), -z_clip, z_clip)
    genes_df = pd.DataFrame(dict(gene=names, program=[f"P{c + 1}" for c in lab], cell_frac=changed[keep], mean_abs_z=np.abs(Zq).mean(axis=0)))
    return GenePrograms(programs=programs, scores=scores_df, loadings=loadings, genes=genes_df, similarity=pd.DataFrame(C, index=names, columns=names),
                        settings=dict(n_programs=k, method=method, localization=dict(zip(programs, np.round(loc, 4))), silhouette=sil[k], silhouettes=sil,
                                      min_cell_frac=min_cell_frac, z_min=z_min, n_genes=len(keep), n_cells=len(tested), seed=seed))


@dataclass
class SplitTest:
    """The split-sample test of gene programs (the output of `split_test()`).

    Attributes
    ----------
    discovery_samples : list of str
        Samples of the discovery half.
    test_samples : list of str
        Samples of the test half.
    programs : GenePrograms
        Programs found on the discovery half.
    discovery : ShiftMap
        The shift map of the discovery half (with its gene evidence).
    test_all : ShiftMap
        The shift map of the test half on all genes (its noise curves serve the program maps).
    tests : dict of str -> ShiftMap
        Per program the shift map of the test half on the program's genes.
    summary : pandas.DataFrame
        Per program: ``n_genes``, ``n_cells_tested``, ``called`` (share of tested cells with q < alpha), ``median_z`` and
        ``group_p_min`` (smallest group-test p, NaN without groups).
    settings : dict
        ``scale`` (of the discovery map), ``n_permutations``, ``alpha``, ``split_seed`` and ``seed``.
    """
    discovery_samples: list
    test_samples: list
    programs: GenePrograms          # found on the discovery half
    discovery: object               # the ShiftMap of the discovery half (with its gene evidence)
    test_all: object                # the ShiftMap of the test half on all genes (its noise curves serve the program maps)
    tests: dict                     # program -> ShiftMap of the test half on the program's genes (exact relabeling p-values)
    summary: pd.DataFrame           # per program: genes, cells called on the test half, median z, the group test when groups are given
    settings: dict

    def __repr__(self):
        return f"SplitTest({len(self.discovery_samples)} discovery / {len(self.test_samples)} test samples)\n" + repr(self.summary)


def split_samples(meta: pd.DataFrame, test: str, seed: int = 1, samples=None):
    """A random half of the samples per level of the tested variable (the discovery half) and the rest (the test half).

    Parameters
    ----------
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    test : str
        The test as in `build_design()` (``"var"`` or ``"var: target vs reference"``); only the variable name is used.
    seed : int, default 1
        Seed of the split, drawn from the core's generator: the same seed gives the same split as R's ``splitSamples()``.
    samples : sequence of str, optional
        Samples to split (those absent from `meta` are dropped); None uses every row of `meta`.

    Returns
    -------
    discovery : list of str
        Per level half of its samples (an odd count gives the extra sample to either half at random), sorted.
    test : list of str
        The other samples, sorted.
    """
    from .graph import random_order
    var = test.split(":")[0].strip()
    samples = sorted(map(str, meta.index)) if samples is None else sorted(str(s) for s in samples if s in meta.index)   # byte order, as R, whatever the table's order
    meta = meta.set_axis(meta.index.astype(str)); lev = meta.loc[samples, var].astype(str).to_numpy(); disc = []
    for k, level in enumerate(sorted(set(lev))):   # per level a random half from the core's generator (as R's splitSamples())
        ids = [s for s, l in zip(samples, lev) if l == level]; ids = [ids[i] for i in random_order(len(ids), seed + k)]
        extra = len(ids) % 2 == 1 and int(random_order(2, seed + 7919 * (k + 1))[0]) == 1
        disc += ids[: len(ids) // 2 + int(extra)]
    disc = sorted(disc); return disc, [s for s in samples if s not in set(disc)]


def split_test(counts, gene_names, sample_of_cell, meta: pd.DataFrame, formula: str, test: str, A, cell_names=None, groups=None, discovery=None, split_seed: int = 1,
               scale=0.05, n_permutations: int = 199, seed: int = 1, n_programs: int | None = 10, alpha: float = 0.1, min_cell_frac: float = 0.01, z_min: float = 2.0,
               max_genes: int = 1000, n_cores: int = 1, method: str = "pam", **map_options) -> SplitTest:
    """The split-sample test of gene programs (GENE_PROGRAMS_PLAN.md, D): programs are found on a random half of the samples
    (the shift map with its gene evidence, then `gene_programs()`), and each program is tested on the other half by the shift
    map on the program's genes alone, at the discovery's scale, under relabelings of the test half only. The test half never
    took part in choosing the genes, so its p-values are exact.

    Parameters
    ----------
    counts : scipy.sparse matrix (n_genes x n_cells)
        Raw counts of the tested genes.
    gene_names : sequence of str (n_genes,)
        Names of the rows of `counts`.
    sample_of_cell : array-like of str (n_cells,)
        The sample of each cell.
    meta : pandas.DataFrame
        Sample table, indexed by sample.
    formula : str
        Model formula on the sample table (as in `build_design()`), built separately on each half.
    test : str
        The test (``"var"`` or ``"var: target vs reference"``).
    A : scipy.sparse matrix (n_cells x n_cells), symmetric
        The cell graph.
    cell_names : array-like (n_cells,), optional
        Cell names of the result tables; None uses "0".."cells-1".
    groups : array-like (n_cells,), optional
        Group label per cell for the group-level test of each program map; None skips it.
    discovery : sequence of str, optional
        The discovery samples; None draws them with ``split_samples(meta, test, split_seed)`` among the samples with cells.
    split_seed : int, default 1
        Seed of the split.
    scale : float, "auto" or sequence of float, default 0.05
        Scale of the discovery map; the test maps use the discovery's scale (or `scale` itself when the discovery ran a scan).
    n_permutations : int, default 199
        Relabelings of every map.
    seed : int, default 1
        Seed of the maps and of the k-medoids.
    n_programs : int, optional
        Number of programs; None chooses it by the silhouette.
    alpha : float, default 0.1
        q-value level of the ``called`` share in the summary.
    min_cell_frac : float, default 0.01
        Gene filter of `gene_programs()`.
    z_min : float, default 2.0
        abs(z) at which a gene counts as changed in a cell (`gene_programs()`).
    max_genes : int, default 1000
        Most genes clustered (`gene_programs()`).
    n_cores : int, default 1
        Threads of the core.
    **map_options
        ``lib`` (library size per cell of `counts`; default: its column sums, also used for the program maps), then forwarded to
        every `shift_map()` call.

    Returns
    -------
    SplitTest
        The two sample halves, the discovery programs and maps, the per-program test maps and the ``summary`` table.
    """
    from .model import build_design
    from .shiftmap import shift_map
    spc = pd.Series(np.asarray(sample_of_cell, dtype=object)).astype(str).to_numpy(); present = sorted(set(spc) & set(map(str, meta.index)))
    meta = meta.copy(); meta.index = meta.index.astype(str)
    if discovery is None:
        disc, held = split_samples(meta, test, split_seed, present)
    else:
        disc = sorted(str(s) for s in discovery); held = [s for s in present if s not in set(disc)]
    cm = sp.csc_matrix(counts); A = sp.csr_matrix(A); names = np.asarray(cell_names) if cell_names is not None else np.arange(cm.shape[1]).astype(str)
    groups = None if groups is None else np.asarray(groups, dtype=object)
    lib = np.asarray(cm.sum(axis=0)).ravel() if "lib" not in map_options else np.asarray(map_options.pop("lib"), dtype=float)   # the library sizes of all genes, also for the program maps

    def half(samples):
        idx = np.flatnonzero(np.isin(spc, samples)); d = build_design(meta.loc[samples], formula, test)
        return idx, d, dict(sample_of_cell=spc[idx], meta=meta.loc[samples], A=A[idx][:, idx], cell_names=names[idx], groups=None if groups is None else groups[idx], lib=lib[idx])
    id_d, des_d, kw_d = half(disc); id_t, des_t, kw_t = half(held)
    sm_d = shift_map(cm[:, id_d], gene_names, design=des_d, scale=scale, n_permutations=n_permutations, seed=seed, n_cores=n_cores, keep_genes=True, **kw_d, **map_options)
    pr = gene_programs(sm_d.genes, gene_names, cell_names=kw_d["cell_names"], n_programs=n_programs, min_cell_frac=min_cell_frac, z_min=z_min, max_genes=max_genes,
                       seed=seed, method=method)
    used = sm_d.scale if sm_d.scale is not None else scale
    sm_all = shift_map(cm[:, id_t], gene_names, design=des_t, scale=used, n_permutations=n_permutations, seed=seed, n_cores=n_cores, **kw_t, **map_options)
    nc = sm_all.scan.noise_curves[0]   # the test half on all genes: its noise curves serve the per-program maps (a program's genes alone are too few to fit them)
    gidx = {g: i for i, g in enumerate(gene_names)}; tests = {}; rows = []
    for p, genes in pr.programs.items():
        gi = np.array([gidx[g] for g in genes])
        sm = shift_map(cm[gi][:, id_t], list(genes), design=des_t, scale=used, n_permutations=n_permutations, seed=seed, n_cores=n_cores, noise_curves=nc, **kw_t, **map_options)
        tests[p] = sm; q = sm.cells["q"].to_numpy(); fin = np.isfinite(q)
        gts = sm.scan.group_test; gt = gts[0] if isinstance(gts, list) and gts else (gts if isinstance(gts, pd.DataFrame) else None)
        rows.append(dict(program=p, n_genes=len(genes), n_cells_tested=int(fin.sum()), called=float(np.mean(q[fin] < alpha)) if fin.any() else np.nan,
                         median_z=float(np.nanmedian(sm.cells["stat"].to_numpy())), group_p_min=float(np.nanmin(gt["p.perm"])) if gt is not None and np.isfinite(gt["p.perm"]).any() else np.nan))
    summary = pd.DataFrame(rows).set_index("program")
    return SplitTest(discovery_samples=disc, test_samples=held, programs=pr, discovery=sm_d, test_all=sm_all, tests=tests, summary=summary,
                     settings=dict(scale=sm_d.scale, n_permutations=n_permutations, alpha=alpha, split_seed=split_seed, seed=seed))
