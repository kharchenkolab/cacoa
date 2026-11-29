"""Gene programs on the shift map's per-gene evidence (plan: GENE_PROGRAMS_PLAN.md, option 1): groups of genes whose condition
effect rises and falls together across the cells. The input is the map's per-cell gene evidence (`ShiftMap.genes`, from
`shift_map(..., keep_genes=True)`): per cell and gene the contrast estimate beta of the gsd statistic, scattered from the tested
neighborhoods, and its precision. Genes changed in at least `min_cell_frac` of the tested cells (|z| above `z_min`) are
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
    """Pairwise precision-weighted correlation of the columns of B (cells x genes) with weights sqrt(W_g W_h) per cell."""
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
    C = np.nan_to_num((C + C.T) / 2, nan=0.0); np.fill_diagonal(C, 1.0)
    return C


def k_medoids(D: np.ndarray, k: int, seed: int = 1, max_iter: int = 50, n_init: int = 5) -> np.ndarray:
    """k-medoids on a distance matrix (the alternating assignment / medoid update, several seeded starts): labels 0..k-1."""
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
    programs: dict                  # program -> list of genes
    scores: pd.DataFrame            # cells x programs: the precision-weighted mean change of the program's genes
    loadings: pd.DataFrame          # genes x programs: the correlation of the gene's z profile with the program's score
    genes: pd.DataFrame             # per clustered gene: program, share of cells changed, mean |z|
    similarity: pd.DataFrame        # genes x genes weighted correlation (the clustered genes)
    settings: dict

    def __repr__(self):
        return f"GenePrograms({len(self.programs)} programs over {sum(len(g) for g in self.programs.values())} genes; silhouette {self.settings.get('silhouette', float('nan')):.3f})"


def gene_programs(evidence, gene_names, cell_names=None, n_programs: int | None = None, candidates=range(2, 11), min_cell_frac: float = 0.01, z_min: float = 2.0,
                  z_clip: float = 5.0, max_genes: int = 2000, seed: int = 1) -> GenePrograms:
    """Programs from a `GeneEvidence` (see the module docstring)."""
    beta = sp.csr_matrix(evidence.beta); prec = sp.csr_matrix(evidence.prec); n_cells, n_genes = beta.shape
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
    B = beta[tested][:, keep].toarray(); W = prec[tested][:, keep].toarray()
    C = _weighted_corr(B, W); D = 1 - C
    labs = {}; sil = {}
    ks = [n_programs] if n_programs is not None else [k for k in candidates if k < len(keep)]
    for k in ks:
        labs[k] = k_medoids(D, k, seed=seed); sil[k] = silhouette(D, labs[k])
    k = max(ks, key=lambda kk: sil[kk]); lab = labs[k]
    names = np.asarray(list(gene_names))[keep]
    programs = {f"P{c + 1}": [str(g) for g in names[lab == c]] for c in range(k)}
    scores = np.zeros((n_cells, k)); Zt = z[:, keep].toarray()
    for c in range(k):
        cols = np.flatnonzero(lab == c)
        w = prec[:, keep[cols]]; bw = beta[:, keep[cols]].multiply(w)
        with np.errstate(all="ignore"):
            scores[:, c] = np.asarray(bw.sum(axis=1)).ravel() / np.asarray(w.sum(axis=1)).ravel()
    scores[~np.isfinite(scores)] = np.nan
    idx = cell_names if cell_names is not None else np.arange(n_cells)
    scores_df = pd.DataFrame(scores, index=idx, columns=list(programs))
    load = np.zeros((len(keep), k))
    for c in range(k):
        sc = scores[tested, c]; fin = np.isfinite(sc)
        for i in range(len(keep)):
            zi = Zt[fin, i]
            load[i, c] = np.corrcoef(zi, sc[fin])[0, 1] if zi.std() > 0 and sc[fin].std() > 0 else 0.0
    loadings = pd.DataFrame(load, index=names, columns=list(programs))
    genes_df = pd.DataFrame(dict(gene=names, program=[f"P{c + 1}" for c in lab], cell_frac=changed[keep], mean_abs_z=np.abs(Zt).mean(axis=0)))
    return GenePrograms(programs=programs, scores=scores_df, loadings=loadings, genes=genes_df, similarity=pd.DataFrame(C, index=names, columns=names),
                        settings=dict(n_programs=k, silhouette=sil[k], silhouettes=sil, min_cell_frac=min_cell_frac, z_min=z_min, n_genes=len(keep), n_cells=len(tested), seed=seed))
