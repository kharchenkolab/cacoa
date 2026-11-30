"""cacoa: single-cell case-control analysis. Python interface to the C++ core (phase 3 of lm2, in progress).

The core receives numbers only: design matrices, contrasts, integer codes and permutations are prepared here (the model
layer with formulaic follows); sparse count matrices are passed as scipy CSC arrays without copying.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from . import _core
from .model import Design, build_design
from .plan import Plan, build_plan
from .composition import Composition, composition
from . import anndata, tl
from .pseudobulk import Pseudobulk, pseudobulk, sample_distances, type_gene_sets
from .shifts import ExpressionShifts, expression_shifts, test_pairwise_effects
from .gsd import GsdShifts, gsd_shifts_per_cell_type
from .noise import NoiseCurves, fit_noise_curves
from . import graph
from .shiftmap import ShiftMap, shift_map, scan_shift_scales, cluster_free_shifts
from .density import DensityMap, density_map, scan_density_scales
from .de import DEResults, de_per_cell_type
from . import datasets, pl, design, screen, sensitivity
from .programs import GenePrograms, SplitTest, gene_programs, split_samples, split_test

__all__ = ["qnorm", "pseudobulk_sums", "fit_and_randomize", "random_intercept_contrast", "build_design", "Design", "build_plan", "Plan", "composition", "Composition", "anndata", "tl", "pseudobulk", "Pseudobulk", "sample_distances", "type_gene_sets", "expression_shifts", "ExpressionShifts", "test_pairwise_effects", "gsd_shifts_per_cell_type", "GsdShifts", "fit_noise_curves", "NoiseCurves", "graph", "shift_map", "ShiftMap", "scan_shift_scales", "cluster_free_shifts", "density_map", "DensityMap", "scan_density_scales", "de_per_cell_type", "DEResults", "gene_programs", "split_test", "split_samples", "SplitTest", "GenePrograms"]


def qnorm(p):
    """Quantiles of the standard normal distribution (the algorithm of R's qnorm).

    Parameters
    ----------
    p : float or array-like of float
        Lower-tail probabilities in [0, 1].

    Returns
    -------
    numpy.ndarray of float
        The quantiles, flattened to one dimension.
    """
    return _core.qnorm(np.ascontiguousarray(np.asarray(p, dtype=np.float64).ravel()))


def _fortran(a):
    return np.asfortranarray(np.asarray(a, dtype=np.float64))


def _codes(x):
    return np.ascontiguousarray(np.asarray(x, dtype=np.int32))


def pseudobulk_sums(counts, sample_of_cell, type_of_cell, n_samples, n_types, cells_are_rows=None):
    """Sums per (cell type, sample, gene), detection counts, library sizes and cell counts from a sparse count matrix
    (the core's pseudobulk kernel). Converted to CSC without copying when it already is one.

    Parameters
    ----------
    counts : scipy.sparse matrix (genes x cells, or cells x genes)
        Raw counts.
    sample_of_cell : array-like of int (n_cells,)
        0-based sample code per cell; -1 skips the cell.
    type_of_cell : array-like of int (n_cells,)
        0-based cell-type code per cell; -1 keeps the cell for the per-sample quantities only.
    n_samples : int
        Number of sample codes.
    n_types : int
        Number of cell-type codes.
    cells_are_rows : bool, optional
        True when `counts` is cells x genes; None guesses it from the shape (rows matching ``len(sample_of_cell)``, columns
        not).

    Returns
    -------
    dict
        ``sums`` (genes x types x samples), ``det_sample`` (n_genes x n_samples) and ``det_type`` (n_genes x types) detection counts,
        ``lib`` (library size per cell), ``ncells`` and ``N`` (types x samples: cells and summed library sizes) and ``n_sample``
        (cells per sample).
    """
    cm = sp.csc_matrix(counts) if not sp.isspmatrix_csc(counts) else counts
    if cells_are_rows is None:
        cells_are_rows = cm.shape[0] == len(sample_of_cell) and cm.shape[1] != len(sample_of_cell)
    data = np.ascontiguousarray(cm.data, dtype=np.float64)
    r = _core.pseudobulk_sums(data, _codes(cm.indices), _codes(cm.indptr), cm.shape[0], cm.shape[1], bool(cells_are_rows),
                              _codes(sample_of_cell), _codes(type_of_cell), int(n_samples), int(n_types))
    r["sums"] = r["sums"].reshape(r["sums"].shape[0], n_types, n_samples, order="F")   # genes x types x samples
    return r


def fit_and_randomize(X, Y, contrast, Z=None, perm_matrix=None, **options):
    """Per-column linear-model fit with a contrast and relabeling inference (the engine of the composition and density tests).

    Fits Y[:, j] ~ X for every column j, estimates the contrast and tests it against the relabelings in `perm_matrix`.

    Parameters
    ----------
    X : numpy.ndarray of float (n_samples x p)
        Design matrix.
    Y : numpy.ndarray of float (n_samples x columns)
        Responses, one model per column.
    contrast : numpy.ndarray of float (p,)
        Contrast vector on the columns of `X`.
    Z : numpy.ndarray of float (n_samples x q), optional
        Nuisance covariates: X and Y are residualized on Z and the relabelings act on the residualized response (Freedman-Lane);
        None fits without nuisance part.
    perm_matrix : numpy.ndarray of int (n_samples x B), optional
        0-based row permutations, one relabeling per column (drawn by the caller); None: no relabeling.
    **options
        Forwarded to the core's ``fit_and_randomize`` (e.g. ``n_randomizations`` (default: the columns of `perm_matrix`),
        ``alternative``, ``statistic``, ``return_sampled_stats``, ``prior_var``, ``prior_df``, ``n_cores``).

    Returns
    -------
    dict
        Per column ``coef``, ``effect``, ``se``, ``df``, ``stat``, ``p_value`` and ``effect_perm_mean``; ``closed_form``; and when
        asked ``residuals``, ``sampled_stats`` (relabelings x columns), ``sampled_effects`` and ``pooled``.
    """
    Zf = None if Z is None else _fortran(Z)
    P = None if perm_matrix is None else np.asfortranarray(np.asarray(perm_matrix, dtype=np.int32))
    if P is not None:
        options.setdefault("n_randomizations", P.shape[1])
    return _core.fit_and_randomize(_fortran(X), _fortran(Y), np.ascontiguousarray(np.asarray(contrast, dtype=np.float64)), Zf, P, **options)


def random_intercept_contrast(Y, F, cvec, group, P, grid=None, n_cores=1):
    """Contrast test with a random intercept per group by relabeling (REML over `grid`), per column of Y.

    Per column the generalized least-squares estimate of the contrast under y = F beta + u[group] + e, u ~ N(0, theta sigma^2),
    and the same on every relabeled data set (theta re-estimated).

    Parameters
    ----------
    Y : numpy.ndarray of float (n_samples x columns)
        Responses.
    F : numpy.ndarray of float (n_samples x p)
        Fixed-effect design.
    cvec : numpy.ndarray of float (p,)
        Contrast on the columns of `F`.
    group : array-like of int (n_samples,)
        0-based group (random-intercept level) per sample.
    P : numpy.ndarray of int (n_samples x B)
        0-based sample permutations, one relabeling per column.
    grid : numpy.ndarray of float, optional
        Candidate variance ratios theta for the REML search; None uses 0 and 25 values from 0.01 to 100 (log-spaced).
    n_cores : int, default 1
        Threads of the core.

    Returns
    -------
    dict
        Per column ``est``, ``se`` and ``theta``; ``est_perm`` and ``t_perm`` (columns x B); ``df``.
    """
    if grid is None:
        grid = np.concatenate([[0.0], 10 ** np.linspace(-2, 2, 25)])
    return _core.random_intercept_contrast(_fortran(Y), _fortran(F), np.ascontiguousarray(np.asarray(cvec, dtype=np.float64)), _codes(group),
                                           np.asfortranarray(np.asarray(P, dtype=np.int32)), np.ascontiguousarray(np.asarray(grid, dtype=np.float64)), int(n_cores))
