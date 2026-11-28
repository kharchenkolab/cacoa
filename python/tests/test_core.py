import numpy as np
import pytest
import scipy.sparse as sp
from scipy.stats import norm

import cacoa


def test_qnorm_matches_scipy():
    p = np.array([0.5, 0.075, 0.925, 1e-3, 1e-6, 1e-10, 0.999999, 0.3])
    assert np.allclose(cacoa.qnorm(p), norm.ppf(p), rtol=1e-12, atol=1e-12)
    assert np.isneginf(cacoa.qnorm([0.0])[0]) and np.isposinf(cacoa.qnorm([1.0])[0])


def test_pseudobulk_sums_match_dense():
    rng = np.random.default_rng(1)
    n_cells, n_genes, n_samples, n_types = 200, 40, 5, 3
    dense = rng.poisson(0.3, size=(n_genes, n_cells)).astype(float)
    sample = rng.integers(0, n_samples, n_cells).astype(np.int32)
    ctype = rng.integers(0, n_types, n_cells).astype(np.int32)
    ctype[:5] = -1
    r = cacoa.pseudobulk_sums(sp.csc_matrix(dense), sample, ctype, n_samples, n_types)
    for t in range(n_types):
        for s in range(n_samples):
            keep = (sample == s) & (ctype == t)
            assert np.array_equal(r["sums"][:, t, s], dense[:, keep].sum(axis=1))
            assert r["ncells"][t, s] == keep.sum()
    assert np.array_equal(r["lib"], dense.sum(axis=0))
    # cells x genes layout gives the same
    r2 = cacoa.pseudobulk_sums(sp.csc_matrix(dense.T), sample, ctype, n_samples, n_types, cells_are_rows=True)
    assert np.array_equal(r2["sums"], r["sums"]) and np.array_equal(r2["det_sample"], r["det_sample"])


def test_fit_and_randomize_least_squares_and_permutations():
    rng = np.random.default_rng(2)
    n, m, B = 24, 6, 99
    X = np.column_stack([np.ones(n), np.arange(n) >= n // 2, rng.normal(size=n)]).astype(float)
    Y = rng.normal(size=(n, m))
    c = np.array([0.0, 1.0, 0.0])
    r = cacoa.fit_and_randomize(X, Y, c)
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    assert np.allclose(r["coef"], beta, atol=1e-10) and np.allclose(r["effect"], c @ beta, atol=1e-10)
    assert np.all(r["df"] == n - 3)
    P = np.column_stack([rng.permutation(n) for _ in range(B)]).astype(np.int32)
    r1 = cacoa.fit_and_randomize(X, Y, c, perm_matrix=P, return_sampled_stats=True, n_cores=1)
    r4 = cacoa.fit_and_randomize(X, Y, c, perm_matrix=P, return_sampled_stats=True, n_cores=4)
    assert np.all((r1["p_value"] > 0) & (r1["p_value"] <= 1))
    assert np.array_equal(r1["p_value"], r4["p_value"]) and np.array_equal(r1["stat"], r4["stat"])
    assert r1["sampled_stats"].shape == (B, m)
    with pytest.raises(Exception):
        cacoa.fit_and_randomize(X, Y, c, robust="other", perm_matrix=P)


def test_random_intercept_contrast_reduces_to_ols_with_theta_zero():
    rng = np.random.default_rng(3)
    n, m = 15, 3
    F = np.column_stack([np.ones(n), np.arange(n) >= n // 2, rng.normal(size=n)]).astype(float)
    Y = rng.normal(size=(n, m)); c = np.array([0.0, 1.0, 0.0]); group = (np.arange(n) % 5).astype(np.int32)
    P = np.tile(np.arange(n, dtype=np.int32)[:, None], (1, 3))
    r = cacoa.random_intercept_contrast(Y, F, c, group, P, grid=[0.0])
    XtXi = np.linalg.inv(F.T @ F)
    for j in range(m):
        beta = XtXi @ F.T @ Y[:, j]; res = Y[:, j] - F @ beta
        est = c @ beta; se = np.sqrt(c @ XtXi @ c * (res @ res) / (n - 3))
        assert abs(r["est"][j] - est) < 1e-10 and abs(r["se"][j] - se) < 1e-10
        assert np.allclose(r["est_perm"][j], est, atol=1e-10)
    assert r["df"] == n - 3
