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
    """Quantiles of the standard normal distribution (the algorithm of R's qnorm)."""
    return _core.qnorm(np.ascontiguousarray(np.asarray(p, dtype=np.float64).ravel()))


def _fortran(a):
    return np.asfortranarray(np.asarray(a, dtype=np.float64))


def _codes(x):
    return np.ascontiguousarray(np.asarray(x, dtype=np.int32))


def pseudobulk_sums(counts, sample_of_cell, type_of_cell, n_samples, n_types, cells_are_rows=None):
    """Sums per (cell type, sample, gene), detection counts, library sizes and cell counts from a sparse count matrix.

    counts: scipy sparse matrix, genes x cells (default) or cells x genes (cells_are_rows=True); converted to CSC without
    copying when it already is one. Codes are 0-based; -1 skips a cell (sample) or keeps it for the per-sample quantities only (type).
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

    perm_matrix: samples x B integer matrix of 0-based row permutations (drawn by the caller).
    """
    Zf = None if Z is None else _fortran(Z)
    P = None if perm_matrix is None else np.asfortranarray(np.asarray(perm_matrix, dtype=np.int32))
    if P is not None:
        options.setdefault("n_randomizations", P.shape[1])
    return _core.fit_and_randomize(_fortran(X), _fortran(Y), np.ascontiguousarray(np.asarray(contrast, dtype=np.float64)), Zf, P, **options)


def random_intercept_contrast(Y, F, cvec, group, P, grid=None, n_cores=1):
    """Contrast test with a random intercept per group by relabeling (REML over `grid`), per column of Y."""
    if grid is None:
        grid = np.concatenate([[0.0], 10 ** np.linspace(-2, 2, 25)])
    return _core.random_intercept_contrast(_fortran(Y), _fortran(F), np.ascontiguousarray(np.asarray(cvec, dtype=np.float64)), _codes(group),
                                           np.asfortranarray(np.asarray(P, dtype=np.int32)), np.ascontiguousarray(np.asarray(grid, dtype=np.float64)), int(n_cores))
