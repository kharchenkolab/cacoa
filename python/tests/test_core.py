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


def test_perm_stats_identity_relabeling_and_pooled_counts():
    rng = np.random.default_rng(5); n = 16
    X = np.asfortranarray(np.column_stack([np.ones(n), np.arange(n) >= n // 2, rng.normal(size=n)]).astype(float))
    D = rng.normal(size=(n, 6)); S = D @ D.T; C = np.eye(n) - np.ones((n, n)) / n; G = np.asfortranarray(C @ S @ C)
    XtXi = np.linalg.pinv(X.T @ X); A = np.asfortranarray(XtXi @ X.T); H = np.asfortranarray(X @ A); c = np.array([0.0, 1.0, 0.0]); a = X @ XtXi @ c; cXc = float(c @ XtXi @ c)
    P = np.asfortranarray(np.tile(np.arange(1, n + 1, dtype=np.int32)[:, None], (1, 3)))
    F = cacoa._core.permuted_contrast_F(G, a, H, cXc, 3, P)
    num = a @ G @ a / cXc; den = (np.trace(G) - np.sum(H * G)) / (n - 3)
    assert np.allclose(F, num / den, rtol=1e-10)
    Z = np.asfortranarray(np.column_stack([np.ones(n), np.arange(n) >= n // 2]).astype(float))
    st = cacoa._core.permuted_contrast_stats(G, X, Z, A, H, a, c, cXc, 3, np.array([1.0, 1.0]), np.array([1.0, 0.0]), P, np.zeros(0, dtype=np.int32))
    assert st.shape[0] == 3 and np.allclose(st[:, 0], F, rtol=1e-10)
    # pooled counts: ten planted values above everything are called
    S = np.asfortranarray(np.round(rng.normal(size=(21, 300)) * 4) / 4); S[0, :10] += 8
    calls = cacoa._core.scan_call_counts(S, 0.1, 2)
    assert calls.shape == (21,) and calls[0] >= 10


def test_knn_units_smoothing_and_transpose():
    import scipy.sparse as sp
    n = 12; rows = np.concatenate([np.arange(n), np.arange(n)]); cols = np.concatenate([(np.arange(n) + 1) % n, (np.arange(n) - 1) % n])
    adj = sp.csc_matrix((np.ones(2 * n), (rows, cols)), shape=(n, n))
    units = cacoa._core.knn_neighbourhoods(adj.data, adj.indices.astype(np.int32), adj.indptr.astype(np.int32), n, 5, 2)
    assert len(units) == n and all(len(u) == 5 and u[0] == i for i, u in enumerate(units))
    cnt = cacoa._core.neighbourhood_counts(units, (np.arange(n) % 3).astype(np.int32), 3)
    assert cnt.shape == (n, 3) and np.all(cnt.sum(axis=1) == 5)
    lap = sp.csc_matrix(sp.diags(np.full(n, 2.0)) - adj)
    X = np.asfortranarray(np.random.default_rng(1).normal(size=(n, 2)))
    Y = cacoa._core.chebyshev_smooth(lap.data, lap.indices.astype(np.int32), lap.indptr.astype(np.int32), n, X, 4.0, np.array([2.0, 0.0]), 1, 2)
    assert np.allclose(Y, X)   # 0.5 c0 T0 with c0 = 2 is the signal itself
    cm = sp.csc_matrix(np.array([[2, 0, 1], [0, 3, 0], [1, 1, 0], [4, 0, 0]], dtype=float))   # cells x genes
    t = cacoa._core.transpose_subset(cm.data, cm.indices.astype(np.int32), cm.indptr.astype(np.int32), 4, 3, np.array([2, 0], dtype=np.int32), np.array([1, -1, 0], dtype=np.int32))
    out = sp.csc_matrix((t["data"], t["indices"], t["indptr"]), shape=t["shape"]).toarray()
    assert np.array_equal(out, np.array([[1, 0], [0, 0], [1, 2]])) and np.array_equal(t["lib"], [2, 3])


def test_shift_kernel_batch_runs_deterministically():
    rng = np.random.default_rng(21); n, B, m = 10, 49, 30
    pairs = np.asfortranarray(np.array([(a, b) for a in range(n) for b in range(a + 1, n)], dtype=np.int32))
    Y = np.asfortranarray(np.abs(rng.normal(size=(len(pairs), m))) + 0.1)
    X = np.asfortranarray(np.column_stack([np.ones(n), np.arange(n) >= n // 2]).astype(float)); c = np.array([0.0, 1.0])
    level = np.full(n, -1, dtype=np.int32); stratum = np.zeros(n, dtype=np.int32); inset = np.ones(n, dtype=np.int32)
    P = np.asfortranarray(np.column_stack([rng.permutation(n) + 1 for _ in range(B)]).astype(np.int32))
    r1 = cacoa._core.cluster_free_shift_batch(Y, pairs, n, X, c, level, 2, stratum, inset, P, {"freedman_lane": False, "n_cores": 1})
    r4 = cacoa._core.cluster_free_shift_batch(Y, pairs, n, X, c, level, 2, stratum, inset, P, {"freedman_lane": False, "n_cores": 4})
    assert np.all((r1["p"] > 0) & (r1["p"] <= 1)) and np.all(r1["n_perm"] == B) and np.array_equal(r1["stat"], r4["stat"]) and np.array_equal(r1["p"], r4["p"])


def test_core_permutations():
    in_set = np.array([1, 1, 1, 1, 1, 0], dtype=np.int32); stratum = np.array([0, 0, 0, 1, 1, 0], dtype=np.int32); label = np.array([0, 1, 1, 0, 1, 0], dtype=np.int32)
    P = cacoa._core.draw_permutations(in_set, stratum, label, B=30, seed=7)
    assert P.shape == (6, 30) and np.all(P[5] == 5)
    for b in range(30):
        assert set(P[:3, b]) == {0, 1, 2} and set(P[3:5, b]) == {3, 4}
    assert np.array_equal(P, cacoa._core.draw_permutations(in_set, stratum, label, B=30, seed=7))
    E = cacoa._core.enumerate_permutations(in_set, stratum, label)
    assert E.shape == (6, 6)   # 3 arrangements of (0,1,1) x 2 of (0,1)
    assert abs(cacoa._core.log_distinct_permutations(in_set, stratum, label) - np.log(6)) < 1e-12
