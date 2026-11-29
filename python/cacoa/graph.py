"""Cell-graph neighborhoods (R: cell_neighbourhoods.R): the kNN units, the 1-hop lists, the heat kernel of the graph Laplacian
(Chebyshev polynomial, computed in the core), its effective neighborhood size, the kernel strength of a scale and the
diffusion neighborhoods of the shift map. The random choices (probe vectors, the order of the candidate centers) come from the
core's generator, as in R, so the neighborhoods built here from the same seed are the ones R builds.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

from . import _core


def _csc_parts(A):
    A = sp.csc_matrix(A)
    return (np.ascontiguousarray(A.data, dtype=np.float64), np.ascontiguousarray(A.indices, dtype=np.int32), np.ascontiguousarray(A.indptr, dtype=np.int32), A.shape[0])


def default_neighbourhood_size(n_cells: int, n_samples: int, per_sample: int = 10, min_k: int = 100, max_frac: float = 0.01, min_per_sample: int = 5) -> int:
    """The kNN unit size: 10 cells per sample, at least 100, capped at 1 % of the cells (at least 5 per sample and 20)."""
    k_power = max(min_k, per_sample * n_samples)
    k_cap = max(int(np.floor(max_frac * n_cells)), min_per_sample * n_samples, 20)
    return int(min(k_power, k_cap))


def check_auto_scales(auto_scales) -> np.ndarray:
    sc = np.array(sorted(set(float(s) for s in auto_scales)))
    if not np.all(np.isfinite(sc)) or np.any((sc <= 0) | (sc >= 1)):
        raise ValueError("auto_scales must be shares of the cells in (0, 1)")
    if len(sc) < 2:
        raise ValueError("auto_scales needs at least two distinct scales to choose from")
    return sc


def resolve_scales(scale, n_cells: int, floor_cells: int) -> np.ndarray:
    """Scales (shares of the cells) raised to the floor of `floor_cells` cells; sorted and unique."""
    scale = np.atleast_1d(np.asarray(scale, dtype=float))
    if not np.all(np.isfinite(scale)) or np.any((scale <= 0) | (scale >= 1)):
        raise ValueError("scale must be shares of the cells in (0, 1), or 'auto'")
    fl = min(0.5, floor_cells / n_cells)
    return np.array(sorted(set(np.maximum(scale, fl).tolist())))


def binarized(A) -> sp.csc_matrix:
    A = sp.csc_matrix(A, dtype=np.float64).copy(); A.data[:] = 1.0; A.eliminate_zeros()
    return A


def knn_neighbourhood_lists(A, k: int, n_cores: int = 1) -> list:
    """Per cell its unit of at least k cells: itself, its graph neighbors, then two-hop cells by shared neighbors (core)."""
    if k < 2:
        raise ValueError("k must be at least 2")
    data, indices, indptr, n = _csc_parts(binarized(A))
    return [np.asarray(u, dtype=np.int32) for u in _core.knn_neighbourhoods(data, indices, indptr, n, int(k), int(n_cores))]


def graph_neighbour_lists0(A) -> list:
    """Per cell the 0-based list of itself (first) and its graph neighbors (by index)."""
    B = sp.csr_matrix(binarized(A)); B.setdiag(1); B = sp.csr_matrix(B); B.sort_indices()
    out = []
    for i in range(B.shape[0]):
        nb = B.indices[B.indptr[i]:B.indptr[i + 1]]
        out.append(np.concatenate([[i], nb[nb != i]]).astype(np.int32))
    return out


@dataclass
class GraphLaplacian:
    lap: sp.csc_matrix
    l_max: float
    n: int


def laplacian(A) -> GraphLaplacian:
    """The (weighted) Laplacian D - A of a symmetric adjacency and its largest eigenvalue (R: igraph::laplacian_matrix(), irlba)."""
    A = sp.csc_matrix(A, dtype=np.float64)
    if (A != A.T).nnz:
        raise ValueError("the adjacency must be symmetric (an undirected graph)")
    A = A.copy(); A.setdiag(0); A.eliminate_zeros()
    d = np.asarray(A.sum(axis=1)).ravel()
    L = sp.csc_matrix(sp.diags(d) - A)
    l_max = float(eigsh(L, k=1, which="LA", return_eigenvectors=False)[0])
    return GraphLaplacian(lap=L, l_max=l_max, n=A.shape[0])


def chebyshev_coefficients(filt, l_max: float, m: int = 50) -> np.ndarray:
    n = m + 1; a = l_max / 2; tn = np.arange(n); num = np.cos(np.pi * (tn + 0.5) / n)
    f = filt(a * (num + 1))
    return np.array([2 / n * np.sum(f * np.cos(np.pi * i * (tn + 0.5) / n)) for i in range(m + 1)])


def heat_smooth(X, beta: float, gl: GraphLaplacian, m: int = 50, n_cores: int = 1, step_max: float = 120) -> np.ndarray:
    """exp(-beta L / l_max) applied to the columns of X by the Chebyshev recurrence of the core, in steps of at most `step_max`."""
    X = np.asarray(X, dtype=np.float64); vec = X.ndim == 1
    Xm = np.asfortranarray(X[:, None] if vec else X)
    n_steps = max(1, int(np.ceil(beta / step_max))); b1 = beta / n_steps
    co = chebyshev_coefficients(lambda x: np.exp(-b1 * x / gl.l_max), gl.l_max, m)
    data, indices, indptr, n = _csc_parts(gl.lap)
    Y = np.asarray(_core.chebyshev_smooth(data, indices, indptr, n, Xm, float(gl.l_max), np.ascontiguousarray(co), int(n_steps), int(n_cores)))
    return Y[:, 0] if vec else Y


def probe_summaries(R, KR) -> dict:
    """From the smoothed probes KR = K R (R: a column of ones and random +-1 columns): row sums, effective size, kernel diagonal
    and the effective size of the heat arriving from other cells."""
    r = KR[:, 0]; P = KR[:, 1:]; Rp = R[:, 1:]
    size = r ** 2 / np.mean(P ** 2, axis=1)
    self_ = np.minimum(np.maximum(np.mean(Rp * P, axis=1), 0), np.maximum(r, 0))
    off2 = np.maximum(np.mean((P - self_[:, None] * Rp) ** 2, axis=1), 1e-12)
    self_ = np.minimum(np.maximum(self_ - 2 * np.sqrt(off2 / Rp.shape[1]), np.maximum(r, 0) / np.maximum(size, 1)), np.maximum(r, 0))
    return dict(size=size, row_sum=r, self=self_, off_size=np.maximum(r - self_, 1e-8) ** 2 / off2)


def probe_signs(n: int, n_vec: int, seed: int = 7) -> np.ndarray:
    """The n x n_vec probe matrix of random signs from the core's generator (the same as R's probeSigns(); filled by column)."""
    return np.asarray(_core.random_signs(int(n * n_vec), int(seed)), dtype=float).reshape(n, n_vec, order="F")


def random_order(n: int, seed: int) -> np.ndarray:
    """A random order of 0..n-1 from the core's generator (R's randomOrder(), 1-based there)."""
    return np.asarray(_core.random_order(int(n), int(seed)), dtype=int)


def kernel_effective_size(gl: GraphLaplacian, beta: float, n_vec: int = 24, m: int = 50, n_cores: int = 1, seed: int = 7) -> dict:
    R = np.column_stack([np.ones(gl.n), probe_signs(gl.n, n_vec, seed)])
    KR = heat_smooth(R, beta, gl, m=m, n_cores=n_cores)
    out = probe_summaries(R, KR); out["beta"] = beta
    return out


def solve_kernel_beta(gl: GraphLaplacian, target_size: float, rng_range=(0.5, 5000), tol: float = 0.1, max_iter: int = 12, n_vec: int = 24, m: int = 50,
                      n_cores: int = 1, start: float = 30) -> dict:
    """The kernel strength whose median effective size matches `target_size` cells: bracketing from `start` in steps of 4x, then
    bisection on log(beta) (R: solveKernelBeta())."""
    trace = []; L = np.log(rng_range)

    def f(lb):
        e = kernel_effective_size(gl, float(np.exp(lb)), n_vec=n_vec, m=m, n_cores=n_cores); e["median"] = float(np.median(e["size"]))
        trace.append((float(np.exp(lb)), e["median"])); return e
    lb = min(max(np.log(start), L[0]), L[1]); e = f(lb)
    if e["median"] < target_size:
        lo, e_lo = lb, e
        while True:
            hi = min(lo + np.log(4), L[1]); e_hi = f(hi)
            if e_hi["median"] >= target_size or hi >= L[1]:
                break
            lo, e_lo = hi, e_hi
    else:
        hi, e_hi = lb, e
        while True:
            lo = max(hi - np.log(4), L[0]); e_lo = f(lo)
            if e_lo["median"] <= target_size or lo <= L[0]:
                break
            hi, e_hi = lo, e_lo
    if target_size <= e_lo["median"]:
        return dict(beta=float(np.exp(lo)), size=e_lo["size"], self=e_lo["self"], off_size=e_lo["off_size"], trace=trace)
    if target_size >= e_hi["median"]:
        return dict(beta=float(np.exp(hi)), size=e_hi["size"], self=e_hi["self"], off_size=e_hi["off_size"], trace=trace)
    best = None
    for _ in range(max_iter):
        mid = (lo + hi) / 2; e = f(mid)
        best = dict(beta=float(np.exp(mid)), size=e["size"], self=e["self"], off_size=e["off_size"])
        if abs(np.log(e["median"] / target_size)) <= np.log1p(tol):
            break
        if e["median"] < target_size:
            lo = mid
        else:
            hi = mid
    best["trace"] = trace
    return best


@dataclass
class Neighbourhoods:
    units: dict                  # center (0-based) -> sorted 0-based cell indices, the center included
    centres: np.ndarray          # 0-based, in the order the centers were taken
    beta: float
    size: np.ndarray             # own neighborhood size per center, before the joins
    cover: np.ndarray            # neighborhoods per cell
    n_smooth: int = 0
    scale: float | None = None

    def per_cell_lists(self, n: int) -> list:
        """One list per cell: the unit at a center, empty elsewhere (the kernel's input)."""
        nn = [np.zeros(0, dtype=np.int32)] * n
        for c, u in self.units.items():
            nn[c] = np.asarray(u, dtype=np.int32)
        return nn


def diffusion_neighbourhood_lists(gl: GraphLaplacian, scale: float, cover: int = 2, seed: int = 1, beta: float | None = None, pool: int = 100, min_size: int = 10,
                                  min_reach: float = 1 / 3, m: int = 50, n_cores: int = 1) -> Neighbourhoods:
    """Diffusion neighborhoods at a scale (R: diffusionNeighbourhoodLists()): centers taken in a random order among the cells
    not yet covered whose kernel reaches enough cells, each taking the cells its heat reaches most; then every cell joins up to
    `cover` of the centers whose kernel weight at the cell is at least half the neighborhood's boundary weight."""
    N = gl.n; target = int(round(scale * N))
    if beta is None:
        sb = solve_kernel_beta(gl, target, n_vec=16, m=m, n_cores=n_cores); beta = sb["beta"]; reach = sb["size"]
    else:
        reach = kernel_effective_size(gl, beta, n_vec=16, m=m, n_cores=n_cores)["size"]
    wide = reach >= min_reach * target
    cov = np.zeros(N, dtype=int); units = {}; centres = []; sizes = []; thr = np.zeros(N)
    todo = list(random_order(N, seed))
    best_w = np.zeros((N, 2)); best_c = np.zeros((N, 2), dtype=int); n_smooth = 0
    while todo:
        # the pool holds up to `pool` cells still uncovered, in the random order (as R): the centre choice is sequential, so the
        # pool only batches the smoothing, whose cost is the Laplacian traversal per call, not the number of columns
        todo = [c for c in todo if cov[c] < 1 and wide[c]]
        if not todo:
            break
        cand = todo[:pool]; todo = todo[len(cand):]
        I = np.zeros((N, len(cand))); I[cand, np.arange(len(cand))] = 1
        K = heat_smooth(I, beta, gl, m=m, n_cores=n_cores); K[K < 0] = 0; n_smooth += 1
        for j, c0 in enumerate(cand):
            if cov[c0] >= 1:
                continue
            w0 = K[:, j].copy(); w0[c0] = 0; s0 = w0.sum(); ne = int(round(s0 ** 2 / np.sum(w0 ** 2))) if s0 > 0 else 0
            if ne == 0:
                continue
            k_take = min(max(min_size, min(ne, target)), N - 1)
            top = np.argsort(-w0, kind="stable")[:k_take]; thr[c0] = w0[top[-1]] / 2
            u = np.unique(np.concatenate([[c0], top])); units[c0] = u; centres.append(c0); sizes.append(len(top)); cov[u] += 1
            b1 = w0 > best_w[:, 0]; b2 = ~b1 & (w0 > best_w[:, 1])
            best_w[b1, 1] = best_w[b1, 0]; best_c[b1, 1] = best_c[b1, 0]; best_w[b1, 0] = w0[b1]; best_c[b1, 0] = c0
            best_w[b2, 1] = w0[b2]; best_c[b2, 1] = c0
    room = {c: s for c, s in zip(centres, sizes)}
    for col in range(min(2, cover)):
        cc = best_c[:, col]; ww = best_w[:, col]
        left = np.flatnonzero((cov < cover) & (ww > 0) & ((ww >= thr[cc]) | (cov == 0)))
        for c0 in dict.fromkeys(cc[left].tolist()):
            i = left[cc[left] == c0]; i = i[~np.isin(i, units[c0])]; i = i[np.argsort(-ww[i], kind="stable")]
            take = i[(cov[i] == 0) | (np.arange(len(i)) < room[c0])]; room[c0] -= len(take)
            if len(take):
                units[c0] = np.unique(np.concatenate([units[c0], take])); cov[take] += 1
    return Neighbourhoods(units={c: np.asarray(u, dtype=np.int32) for c, u in units.items()}, centres=np.array(centres, dtype=int), beta=float(beta), size=np.array(sizes, dtype=float),
                          cover=cov, n_smooth=n_smooth, scale=scale)
