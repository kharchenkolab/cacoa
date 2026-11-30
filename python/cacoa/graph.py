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
    """The kNN unit size: 10 cells per sample, at least 100, capped at 1 % of the cells (at least 5 per sample and 20)
    (R: defaultNeighbourhoodSize()). The shift map also uses it as the floor of its diffusion scales.

    Parameters
    ----------
    n_cells : int
        Number of cells in the graph.
    n_samples : int
        Number of samples.
    per_sample : int, default 10
        Cells per sample in the uncapped size.
    min_k : int, default 100
        Smallest uncapped size.
    max_frac : float, default 0.01
        The cap as a share of the cells.
    min_per_sample : int, default 5
        The cap is at least this many cells per sample (and at least 20 cells).

    Returns
    -------
    int
        ``min(max(min_k, per_sample * n_samples), max(floor(max_frac * n_cells), min_per_sample * n_samples, 20))``.
    """
    k_power = max(min_k, per_sample * n_samples)
    k_cap = max(int(np.floor(max_frac * n_cells)), min_per_sample * n_samples, 20)
    return int(min(k_power, k_cap))


def check_auto_scales(auto_scales) -> np.ndarray:
    """Validate the candidate scales of ``scale = "auto"``.

    Parameters
    ----------
    auto_scales : sequence of float
        Shares of the cells, each in (0, 1); at least two distinct values.

    Returns
    -------
    numpy.ndarray of float
        The distinct scales, sorted increasingly.

    Raises
    ------
    ValueError
        When a scale is outside (0, 1) or not finite, or fewer than two distinct scales are given.
    """
    sc = np.array(sorted(set(float(s) for s in auto_scales)))
    if not np.all(np.isfinite(sc)) or np.any((sc <= 0) | (sc >= 1)):
        raise ValueError("auto_scales must be shares of the cells in (0, 1)")
    if len(sc) < 2:
        raise ValueError("auto_scales needs at least two distinct scales to choose from")
    return sc


def resolve_scales(scale, n_cells: int, floor_cells: int) -> np.ndarray:
    """Scales (shares of the cells) raised to the floor of `floor_cells` cells; sorted and unique.

    Parameters
    ----------
    scale : float or sequence of float
        Shares of the cells, each in (0, 1).
    n_cells : int
        Number of cells in the graph.
    floor_cells : int
        Smallest neighborhood in cells; a scale below ``floor_cells / n_cells`` is raised to it (the floor itself capped at 0.5).

    Returns
    -------
    numpy.ndarray of float
        The raised scales, distinct and sorted increasingly.
    """
    scale = np.atleast_1d(np.asarray(scale, dtype=float))
    if not np.all(np.isfinite(scale)) or np.any((scale <= 0) | (scale >= 1)):
        raise ValueError("scale must be shares of the cells in (0, 1), or 'auto'")
    fl = min(0.5, floor_cells / n_cells)
    return np.array(sorted(set(np.maximum(scale, fl).tolist())))


def binarized(A) -> sp.csc_matrix:
    """The graph with every stored edge weight set to 1 (explicit zeros removed); the input is not modified.

    Parameters
    ----------
    A : scipy.sparse matrix or numpy.ndarray (n_cells x n_cells)
        Adjacency (weighted or not) of the cell graph.

    Returns
    -------
    scipy.sparse.csc_matrix of float (n_cells x n_cells)
        The 0/1 adjacency.
    """
    A = sp.csc_matrix(A, dtype=np.float64).copy(); A.data[:] = 1.0; A.eliminate_zeros()
    return A


def knn_neighbourhood_lists(A, k: int, n_cores: int = 1) -> list:
    """Per cell its unit of at least k cells: itself, its graph neighbors, then two-hop cells by shared neighbors (core).

    Parameters
    ----------
    A : scipy.sparse matrix (n_cells x n_cells)
        Adjacency of the cell graph; edge weights are ignored (binarized).
    k : int
        Smallest unit size, at least 2.
    n_cores : int, default 1
        Threads of the core.

    Returns
    -------
    list of numpy.ndarray of int32
        One array per cell: the 0-based indices of its unit.
    """
    if k < 2:
        raise ValueError("k must be at least 2")
    data, indices, indptr, n = _csc_parts(binarized(A))
    return [np.asarray(u, dtype=np.int32) for u in _core.knn_neighbourhoods(data, indices, indptr, n, int(k), int(n_cores))]


def graph_neighbour_lists0(A) -> list:
    """Per cell the 0-based list of itself (first) and its graph neighbors (by index).

    Parameters
    ----------
    A : scipy.sparse matrix (n_cells x n_cells)
        Adjacency of the cell graph; edge weights are ignored.

    Returns
    -------
    list of numpy.ndarray of int32
        One array per cell: the cell itself, then its neighbors in increasing index order.
    """
    B = sp.csr_matrix(binarized(A)); B.setdiag(1); B = sp.csr_matrix(B); B.sort_indices()
    out = []
    for i in range(B.shape[0]):
        nb = B.indices[B.indptr[i]:B.indptr[i + 1]]
        out.append(np.concatenate([[i], nb[nb != i]]).astype(np.int32))
    return out


@dataclass
class GraphLaplacian:
    """The Laplacian of a cell graph and its largest eigenvalue (the output of `laplacian()`).

    Attributes
    ----------
    lap : scipy.sparse.csc_matrix (n_cells x n_cells)
        The weighted Laplacian D - A.
    l_max : float
        Its largest eigenvalue (the scale of the heat kernel and of the Chebyshev expansion).
    n : int
        Number of cells.
    """
    lap: sp.csc_matrix
    l_max: float
    n: int


def laplacian(A) -> GraphLaplacian:
    """The (weighted) Laplacian D - A of a symmetric adjacency and its largest eigenvalue (R: igraph::laplacian_matrix(), irlba).

    Parameters
    ----------
    A : scipy.sparse matrix or numpy.ndarray (n_cells x n_cells), symmetric
        Weighted adjacency of the cell graph (e.g. ``adata.obsp["connectivities"]``); the diagonal is ignored.

    Returns
    -------
    GraphLaplacian
        ``lap`` (the Laplacian), ``l_max`` (its largest eigenvalue) and ``n`` (number of cells).

    Raises
    ------
    ValueError
        When `A` is not symmetric.
    """
    A = sp.csc_matrix(A, dtype=np.float64)
    if (A != A.T).nnz:
        raise ValueError("the adjacency must be symmetric (an undirected graph)")
    A = A.copy(); A.setdiag(0); A.eliminate_zeros()
    d = np.asarray(A.sum(axis=1)).ravel()
    L = sp.csc_matrix(sp.diags(d) - A)
    l_max = float(eigsh(L, k=1, which="LA", return_eigenvectors=False)[0])
    return GraphLaplacian(lap=L, l_max=l_max, n=A.shape[0])


def chebyshev_coefficients(filt, l_max: float, m: int = 50) -> np.ndarray:
    """Chebyshev coefficients of a spectral filter on the eigenvalue range [0, l_max] of the Laplacian.

    Parameters
    ----------
    filt : callable
        Vectorized function of the eigenvalue (numpy array in, array out), e.g. ``lambda x: np.exp(-beta * x / l_max)``.
    l_max : float
        Largest eigenvalue of the Laplacian.
    m : int, default 50
        Order of the expansion.

    Returns
    -------
    numpy.ndarray of float (m + 1,)
        The coefficients, lowest order first.
    """
    n = m + 1; a = l_max / 2; tn = np.arange(n); num = np.cos(np.pi * (tn + 0.5) / n)
    f = filt(a * (num + 1))
    return np.array([2 / n * np.sum(f * np.cos(np.pi * i * (tn + 0.5) / n)) for i in range(m + 1)])


def heat_smooth(X, beta: float, gl: GraphLaplacian, m: int = 50, n_cores: int = 1, step_max: float = 120) -> np.ndarray:
    """exp(-beta L / l_max) applied to the columns of X by the Chebyshev recurrence of the core, in steps of at most `step_max`.

    Parameters
    ----------
    X : numpy.ndarray of float (n_cells,) or (n_cells x k)
        Values on the cells; each column is smoothed.
    beta : float
        Kernel strength (diffusion time in units of 1 / l_max); larger values smooth further.
    gl : GraphLaplacian
        The graph's Laplacian (from `laplacian()`).
    m : int, default 50
        Order of the Chebyshev expansion per step.
    n_cores : int, default 1
        Threads of the core.
    step_max : float, default 120
        Largest strength applied in one step; a larger `beta` is split into ``ceil(beta / step_max)`` equal steps.

    Returns
    -------
    numpy.ndarray of float
        The smoothed values, of the shape of `X`.
    """
    X = np.asarray(X, dtype=np.float64); vec = X.ndim == 1
    Xm = np.asfortranarray(X[:, None] if vec else X)
    n_steps = max(1, int(np.ceil(beta / step_max))); b1 = beta / n_steps
    co = chebyshev_coefficients(lambda x: np.exp(-b1 * x / gl.l_max), gl.l_max, m)
    data, indices, indptr, n = _csc_parts(gl.lap)
    Y = np.asarray(_core.chebyshev_smooth(data, indices, indptr, n, Xm, float(gl.l_max), np.ascontiguousarray(co), int(n_steps), int(n_cores)))
    return Y[:, 0] if vec else Y


def probe_summaries(R, KR) -> dict:
    """From the smoothed probes KR = K R (R: a column of ones and random +-1 columns): row sums, effective size, kernel diagonal
    and the effective size of the heat arriving from other cells.

    Parameters
    ----------
    R : numpy.ndarray of float (cells x (1 + n_vec))
        The probes: a column of ones, then random +-1 columns (`probe_signs()`).
    KR : numpy.ndarray of float (cells x (1 + n_vec))
        The probes smoothed by the kernel (`heat_smooth()`).

    Returns
    -------
    dict
        Per cell: ``size`` (effective neighborhood size), ``row_sum`` (kernel row sum), ``self`` (estimated kernel diagonal, the
        heat staying on the cell) and ``off_size`` (effective number of other cells the arriving heat comes from).
    """
    r = KR[:, 0]; P = KR[:, 1:]; Rp = R[:, 1:]
    size = r ** 2 / np.mean(P ** 2, axis=1)
    self_ = np.minimum(np.maximum(np.mean(Rp * P, axis=1), 0), np.maximum(r, 0))
    off2 = np.maximum(np.mean((P - self_[:, None] * Rp) ** 2, axis=1), 1e-12)
    self_ = np.minimum(np.maximum(self_ - 2 * np.sqrt(off2 / Rp.shape[1]), np.maximum(r, 0) / np.maximum(size, 1)), np.maximum(r, 0))
    return dict(size=size, row_sum=r, self=self_, off_size=np.maximum(r - self_, 1e-8) ** 2 / off2)


def probe_signs(n: int, n_vec: int, seed: int = 7) -> np.ndarray:
    """The n x n_vec probe matrix of random signs from the core's generator (the same as R's probeSigns(); filled by column).

    Parameters
    ----------
    n : int
        Number of rows (cells).
    n_vec : int
        Number of probe vectors (columns).
    seed : int, default 7
        Seed of the core's generator.

    Returns
    -------
    numpy.ndarray of float (n x n_vec)
        Entries -1 or +1.
    """
    return np.asarray(_core.random_signs(int(n * n_vec), int(seed)), dtype=float).reshape(n, n_vec, order="F")


def random_order(n: int, seed: int) -> np.ndarray:
    """A random order of 0..n-1 from the core's generator (R's randomOrder(), 1-based there).

    Parameters
    ----------
    n : int
        Number of items.
    seed : int
        Seed of the core's generator.

    Returns
    -------
    numpy.ndarray of int (n,)
        A permutation of 0..n-1.
    """
    return np.asarray(_core.random_order(int(n), int(seed)), dtype=int)


def kernel_effective_size(gl: GraphLaplacian, beta: float, n_vec: int = 24, m: int = 50, n_cores: int = 1, seed: int = 7) -> dict:
    """Per cell the effective neighborhood size of the heat kernel at strength `beta`, estimated with random probes
    (R: kernelEffectiveSize()).

    Parameters
    ----------
    gl : GraphLaplacian
        The graph's Laplacian.
    beta : float
        Kernel strength.
    n_vec : int, default 24
        Number of random +-1 probe vectors.
    m : int, default 50
        Order of the Chebyshev expansion.
    n_cores : int, default 1
        Threads of the core.
    seed : int, default 7
        Seed of the probes.

    Returns
    -------
    dict
        The `probe_summaries()` fields (``size``, ``row_sum``, ``self``, ``off_size``, per cell) and ``beta``.
    """
    R = np.column_stack([np.ones(gl.n), probe_signs(gl.n, n_vec, seed)])
    KR = heat_smooth(R, beta, gl, m=m, n_cores=n_cores)
    out = probe_summaries(R, KR); out["beta"] = beta
    return out


def solve_kernel_beta(gl: GraphLaplacian, target_size: float, rng_range=(0.5, 5000), tol: float = 0.1, max_iter: int = 12, n_vec: int = 24, m: int = 50,
                      n_cores: int = 1, start: float = 30) -> dict:
    """The kernel strength whose median effective size matches `target_size` cells: bracketing from `start` in steps of 4x, then
    bisection on log(beta) (R: solveKernelBeta()).

    Parameters
    ----------
    gl : GraphLaplacian
        The graph's Laplacian.
    target_size : float
        Target median effective neighborhood size, in cells.
    rng_range : tuple of (float, float), default (0.5, 5000)
        Search interval for beta; the result is clamped to it.
    tol : float, default 0.1
        Relative tolerance on the median size.
    max_iter : int, default 12
        Bisection steps.
    n_vec : int, default 24
        Probe vectors per size estimate (`kernel_effective_size()`).
    m : int, default 50
        Order of the Chebyshev expansion.
    n_cores : int, default 1
        Threads of the core.
    start : float, default 30
        First strength evaluated.

    Returns
    -------
    dict
        ``beta`` (the strength), per cell at that strength ``size``, ``self`` and ``off_size`` (see `probe_summaries()`), and
        ``trace`` (list of (beta, median size) evaluated).
    """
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
    """Diffusion neighborhoods at one scale (the output of `diffusion_neighbourhood_lists()`).

    Attributes
    ----------
    units : dict of int -> numpy.ndarray of int32
        Per center (0-based cell index) the sorted 0-based indices of its neighborhood's cells, the center included.
    centres : numpy.ndarray of int
        The centers (0-based) in the order they were taken.
    beta : float
        Kernel strength used.
    size : numpy.ndarray of float
        Per center (in the order of `centres`) its own neighborhood size before the joins.
    cover : numpy.ndarray of int (n_cells,)
        Number of neighborhoods holding each cell.
    n_smooth : int, default 0
        Number of kernel smoothings performed.
    scale : float, optional
        The scale (share of the cells) asked for; None when not recorded.
    """
    units: dict                  # center (0-based) -> sorted 0-based cell indices, the center included
    centres: np.ndarray          # 0-based, in the order the centers were taken
    beta: float
    size: np.ndarray             # own neighborhood size per center, before the joins
    cover: np.ndarray            # neighborhoods per cell
    n_smooth: int = 0
    scale: float | None = None

    def per_cell_lists(self, n: int) -> list:
        """One list per cell: the unit at a center, empty elsewhere (the kernel's input).

        Parameters
        ----------
        n : int
            Number of cells.

        Returns
        -------
        list of numpy.ndarray of int32
            Length `n`; the neighborhood's 0-based cell indices at a center, an empty array at every other cell.
        """
        nn = [np.zeros(0, dtype=np.int32)] * n
        for c, u in self.units.items():
            nn[c] = np.asarray(u, dtype=np.int32)
        return nn


def diffusion_neighbourhood_lists(gl: GraphLaplacian, scale: float, cover: int = 2, seed: int = 1, beta: float | None = None, pool: int = 100, min_size: int = 10,
                                  min_reach: float = 1 / 3, m: int = 50, n_cores: int = 1) -> Neighbourhoods:
    """Diffusion neighborhoods at a scale (R: diffusionNeighbourhoodLists()): centers taken in a random order among the cells
    not yet covered whose kernel reaches enough cells, each taking the cells its heat reaches most; then every cell joins up to
    `cover` of the centers whose kernel weight at the cell is at least half the neighborhood's boundary weight.

    Parameters
    ----------
    gl : GraphLaplacian
        The graph's Laplacian.
    scale : float
        Share of the cells a neighborhood holds, in (0, 1); the target size is ``round(scale * cells)``.
    cover : int, default 2
        Neighborhoods per cell the joins aim at (at most the two best centers of a cell are considered).
    seed : int, default 1
        Seed of the random order of the candidate centers (core's generator).
    beta : float, optional
        Kernel strength; None solves it so that the median effective size matches the target (`solve_kernel_beta()`).
    pool : int, default 100
        Candidate centers smoothed per batch (affects speed only).
    min_size : int, default 10
        Smallest number of cells a center takes.
    min_reach : float, default 1/3
        A cell can be a center only if its kernel's effective size is at least this share of the target size.
    m : int, default 50
        Order of the Chebyshev expansion.
    n_cores : int, default 1
        Threads of the core.

    Returns
    -------
    Neighbourhoods
        ``units`` (cells per center), ``centres``, ``beta``, ``size``, ``cover`` and ``scale``.
    """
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
