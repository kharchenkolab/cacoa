"""limma-voom on pseudobulk counts, in numpy (R: cacoa's estimateDEForTypeLimma(), which calls edgeR::calcNormFactors(),
limma::voom(), limma::duplicateCorrelation(), limma::lmFit() and limma::eBayes()). No dependency beyond numpy and scipy.

The steps, as limma 3.66 / edgeR 4.8 / statmod 1.5 do them:

- TMM normalization factors (edgeR's `calcNormFactors(method = "TMM")`), the effective library sizes `lib.size * factor`;
- voom: log-CPM ``log2((count + 0.5) / (lib + 1) * 1e6)``, a first fit, the lowess trend of the square-root residual standard
  deviation against the mean log count (span chosen from the number of genes, `chooseLowessSpan()`), and precision weights
  ``1 / trend(fitted log count)^4``;
- with a grouping variable (`block`): the within-group correlation shared by the genes (`duplicateCorrelation()`: per gene the
  REML variance components of a random intercept by `statmod::mixedModel2Fit()`, their correlation clipped and averaged on the
  atanh scale with 15 % trimming), voom repeated with it and the correlation estimated once more;
- per gene the weighted (generalized) least-squares fit of a design whose first coefficient is the contrast (exact standard
  errors, R: `limmaContrastDesign()`), then the empirical-Bayes moderation of the variances (`eBayes()` with `fitFDist()`), the
  moderated t statistic, its p-value and the Benjamini-Hochberg adjustment.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from . import _core


def _rank_average(x: np.ndarray) -> np.ndarray:
    return stats.rankdata(x, method="average")


def tmm_factors(counts: np.ndarray, lib_size: np.ndarray | None = None, logratio_trim: float = 0.3, sum_trim: float = 0.05,
                a_cutoff: float = -1e10) -> np.ndarray:
    """TMM normalization factors of the samples (edgeR's `calcNormFactors(method = "TMM")`, weighted trimmed mean of M values).

    Parameters
    ----------
    counts : numpy.ndarray (n_genes x n_samples)
        Counts.
    lib_size : numpy.ndarray (n_samples,), optional
        Library sizes; None uses the column sums.
    logratio_trim, sum_trim : float, default 0.3 and 0.05
        Shares trimmed from both ends of the log ratios (M) and of the mean log expressions (A).
    a_cutoff : float, default -1e10
        Genes with a mean log expression at or below this value are left out.

    Returns
    -------
    numpy.ndarray (n_samples,)
        The factors, scaled to a geometric mean of 1.
    """
    x = np.asarray(counts, dtype=float)
    lib = x.sum(axis=0) if lib_size is None else np.asarray(lib_size, dtype=float)
    x = x[(x > 0).any(axis=1)]
    f75 = np.quantile(x, 0.75, axis=0) / lib   # R quantile(type = 7)
    ref = int(np.argmax(np.sqrt(x).sum(axis=0))) if np.median(f75) < 1e-20 else int(np.argmin(np.abs(f75 - f75.mean())))
    f = np.ones(x.shape[1])
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(x.shape[1]):
            obs, rf, nO, nR = x[:, i], x[:, ref], lib[i], lib[ref]
            logR = np.log2((obs / nO) / (rf / nR)); absE = (np.log2(obs / nO) + np.log2(rf / nR)) / 2
            v = (nO - obs) / nO / obs + (nR - rf) / nR / rf
            fin = np.isfinite(logR) & np.isfinite(absE) & (absE > a_cutoff)
            logR, absE, v = logR[fin], absE[fin], v[fin]
            if len(logR) == 0 or np.max(np.abs(logR)) < 1e-6:
                f[i] = 1.0; continue
            n = len(logR); loL = np.floor(n * logratio_trim) + 1; hiL = n + 1 - loL; loS = np.floor(n * sum_trim) + 1; hiS = n + 1 - loS
            rL, rS = _rank_average(logR), _rank_average(absE)
            keep = (rL >= loL) & (rL <= hiL) & (rS >= loS) & (rS <= hiS)
            num, den = np.nansum(logR[keep] / v[keep]), np.nansum(1 / v[keep])
            fv = num / den if den > 0 else np.nan
            f[i] = 2 ** (fv if np.isfinite(fv) else 0.0)
    return f / np.exp(np.mean(np.log(f)))


def choose_lowess_span(n: int, small_n: int = 50, min_span: float = 0.3, power: float = 1 / 3) -> float:
    """limma's `chooseLowessSpan()`: the voom trend's span from the number of genes."""
    return float(min(min_span + (1 - min_span) * (small_n / n) ** power, 1.0))


def _cor_matrix(block, correlation: float, n: int) -> np.ndarray:
    C = np.eye(n)
    if block is not None and correlation:
        b = np.asarray(block); same = b[:, None] == b[None, :]
        C = np.where(same, correlation, 0.0); np.fill_diagonal(C, 1.0)
    return C


def estimable_columns(X: np.ndarray, tol: float = 1e-7) -> np.ndarray:
    """The columns of `X` kept by R's `lm.fit()` (LINPACK dqrdc2 with limited pivoting): in order, a column is dropped when its
    residual on the kept columns is below `tol` times its norm (an aliased column)."""
    X = np.asarray(X, dtype=float); keep = []; Q = np.zeros((X.shape[0], 0))
    for j in range(X.shape[1]):
        x = X[:, j]; nx = np.linalg.norm(x)
        if nx == 0:
            continue
        r = x - Q @ (Q.T @ x); nr = np.linalg.norm(r)
        if nr > tol * nx:
            keep.append(j); Q = np.column_stack([Q, r / nr])
    return np.array(keep, dtype=int)


def lm_fit(E: np.ndarray, X: np.ndarray, weights: np.ndarray | None = None, block=None, correlation: float = 0.0) -> dict:
    """Per gene the (generalized) least-squares fit of `E` (n_genes x n_samples) on the design `X` (limma's `lmFit()`): with
    precision `weights` (n_genes x n_samples) and, with `block`, an intra-block `correlation`.

    Returns
    -------
    dict
        ``coefficients``, ``stdev_unscaled`` (n_genes x n_coef), ``sigma``, ``df_residual``, ``Amean`` (n_genes,).
    """
    E = np.asarray(E, dtype=float); X = np.asarray(X, dtype=float); G, n = E.shape; p = X.shape[1]
    C = _cor_matrix(block, correlation, n)
    coef = np.full((G, p), np.nan); su = np.full((G, p), np.nan); sigma = np.full(G, np.nan); dfr = np.zeros(G)
    keep = estimable_columns(X); Xk = X[:, keep]; rank = len(keep)   # aliased columns: NA coefficients, as R's lm.fit()
    if weights is None and block is None:   # one fit for all genes
        Q, R = np.linalg.qr(Xk)
        B = np.linalg.solve(R, Q.T @ E.T); res = E.T - Xk @ B
        coef[:, keep] = B.T; su[:, keep] = np.sqrt(np.diag(np.linalg.inv(R.T @ R)))
        dfr[:] = n - rank; sigma[:] = np.sqrt((res ** 2).sum(axis=0) / (n - rank)) if n > rank else np.nan
    else:
        W = np.ones((G, n)) if weights is None else np.asarray(weights, dtype=float)
        for g in range(G):
            wrs = 1 / np.sqrt(W[g]); V = wrs[:, None] * C * wrs[None, :]
            L = np.linalg.cholesky(V)
            y = np.linalg.solve(L, E[g]); Xw = np.linalg.solve(L, Xk)
            Q, R = np.linalg.qr(Xw)
            b = np.linalg.solve(R, Q.T @ y); r = y - Xw @ b
            coef[g, keep] = b; su[g, keep] = np.sqrt(np.diag(np.linalg.inv(R.T @ R))); dfr[g] = n - rank
            sigma[g] = np.sqrt((r @ r) / (n - rank)) if n > rank else np.nan
    return dict(coefficients=coef, stdev_unscaled=su, sigma=sigma, df_residual=dfr, Amean=E.mean(axis=1), keep=keep)


def voom(counts: np.ndarray, X: np.ndarray, lib_size: np.ndarray, block=None, correlation: float = 0.0, span: float | None = None) -> dict:
    """limma's `voom()`: log-CPM values and their precision weights (n_genes x n_samples).

    Parameters
    ----------
    counts : numpy.ndarray (n_genes x n_samples)
        Counts.
    X : numpy.ndarray (n_samples x n_coef)
        Design.
    lib_size : numpy.ndarray (n_samples,)
        Effective library sizes (column sums times the TMM factors).
    block, correlation : optional
        Grouping of the samples and the intra-block correlation of the first fit.
    span : float, optional
        Lowess span; None chooses it from the number of genes (limma's adaptive span).

    Returns
    -------
    dict
        ``E`` (log-CPM) and ``weights``.
    """
    counts = np.asarray(counts, dtype=float); lib = np.asarray(lib_size, dtype=float); G = counts.shape[0]
    E = np.log2((counts + 0.5) / (lib + 1)[None, :] * 1e6)
    fit = lm_fit(E, X, block=block, correlation=correlation)
    sx = fit["Amean"] + np.mean(np.log2(lib + 1)) - np.log2(1e6); sy = np.sqrt(fit["sigma"])
    keep = counts.sum(axis=1) > 0
    span = choose_lowess_span(G) if span is None else span
    lx, ly = sx[keep], sy[keep]; o = np.argsort(lx, kind="stable")
    ly_fit = np.asarray(_core.lowess(np.ascontiguousarray(lx), np.ascontiguousarray(ly), span, 3, -1.0))   # R's lowess(), fitted values in input order
    xs = lx[o]; ys = ly_fit[o]
    ux, inv = np.unique(xs, return_inverse=True); uy = np.bincount(inv, weights=ys) / np.bincount(inv)   # approxfun(ties = mean), rule = 2
    k = fit["keep"]; fitted = fit["coefficients"][:, k] @ np.asarray(X, dtype=float)[:, k].T   # R: the estimable columns (fit$pivot[1:rank])
    logcount = np.log2(1e-6 * (2 ** fitted) * (lib + 1)[None, :])
    w = 1 / np.interp(logcount, ux, uy) ** 4
    return dict(E=E, weights=w)


def _glmgam_fit(X: np.ndarray, y: np.ndarray, start: np.ndarray, tol: float = 1e-6, maxit: int = 20) -> np.ndarray:
    """statmod's `glmgam.fit()` (gamma GLM with identity link, Levenberg-damped scoring) from `start`."""
    p = X.shape[1]
    def dev(mu):
        if np.any(mu < 0):
            return np.inf
        o = (y < 1e-15) & (mu < 1e-15)
        if np.all(o):
            return 0.0
        y1, m1 = y[~o], mu[~o]
        return 2 * np.sum((y1 - m1) / m1 - np.log(y1 / m1))
    beta = start.astype(float); mu = X @ beta
    if np.any(mu < 0):
        raise ValueError("negative starting values")
    d = dev(mu); it = 0; lam = None
    while True:
        it += 1
        v = mu ** 2; v = np.maximum(v, v.max() / 1e3)
        XVX = X.T @ (X / v[:, None]); maxinfo = np.max(np.diag(XVX))
        if it == 1:
            lam = abs(np.mean(np.diag(XVX))) / p
        dl = X.T @ ((y - mu) / v); bold, dold = beta.copy(), d; lev = 0
        while True:
            lev += 1
            R = np.linalg.cholesky(XVX + lam * np.eye(p))
            db = np.linalg.solve(R.T, np.linalg.solve(R, dl))
            beta = bold + db; mu = X @ beta; d = dev(mu)
            if d <= dold or d / np.max(mu) < 1e-15:
                break
            if lam / maxinfo > 1e15:
                beta = bold; break
            lam *= 2
        if lam / maxinfo > 1e15:
            break
        if lev == 1:
            lam /= 10
        if dl @ db < tol or d / np.max(mu) < 1e-15 or it > maxit:
            break
    return beta


def mixed_model2_varcomp(y: np.ndarray, X: np.ndarray, Z: np.ndarray, w: np.ndarray | None = None, maxit: int = 20) -> np.ndarray:
    """statmod's `mixedModel2Fit(only.varcomp = TRUE)`: the REML variance components (residual, block) of a random intercept."""
    if w is not None:
        sw = np.sqrt(w); y = sw * y; X = sw[:, None] * X
    m = X.shape[0]; r = np.linalg.matrix_rank(X)
    Q, _ = np.linalg.qr(X, mode="complete")
    eff = Q.T @ np.column_stack([Z, y])                 # lm.fit's effects: Q' (Z, y)
    mq = m - r
    if mq == 0:
        return np.array([np.nan, np.nan])
    QtZ = eff[r:, :Z.shape[1]]
    U, s, _ = np.linalg.svd(QtZ, full_matrices=True)
    uqy = U[:, :mq].T @ eff[r:, Z.shape[1]]
    d = np.zeros(mq); d[:len(s)] = s ** 2
    dx = np.column_stack([np.ones(mq), d]); dy = uqy ** 2
    vc, *_ = np.linalg.lstsq(dx, dy, rcond=None); fitted = dx @ vc
    if mq > 2 and np.sum(np.abs(d) > 1e-15) > 1 and np.var(d, ddof=1) > 1e-15:
        start = vc if np.all(fitted >= 0) else np.array([np.mean(dy), 0.0])
        vc = _glmgam_fit(dx, dy, start, maxit=maxit)
    return vc


def duplicate_correlation(E: np.ndarray, X: np.ndarray, block, weights: np.ndarray | None = None, trim: float = 0.15) -> float:
    """limma's `duplicateCorrelation(block = )`: the consensus intra-block correlation of the genes.

    Returns
    -------
    float
        The correlation (0 when no block holds two samples), NaN when no gene gives an estimate.
    """
    E = np.asarray(E, dtype=float); X = np.asarray(X, dtype=float); X = X[:, estimable_columns(X)]; b = np.asarray(block)
    levels, codes = np.unique(b, return_inverse=True); max_size = np.bincount(codes).max()
    if max_size < 2:
        return 0.0
    G, n = E.shape; p = X.shape[1]; rho = np.full(G, np.nan)
    for g in range(G):
        y = E[g]; o = np.isfinite(y)
        if weights is not None:
            o &= np.isfinite(weights[g]) & (weights[g] > 0)
        nobs = int(o.sum()); lv = np.unique(codes[o]); nb = len(lv)
        if not (nobs > p + 2 and 1 < nb < nobs - 1):
            continue
        Z = (codes[o][:, None] == lv[None, :]).astype(float)
        try:
            s = mixed_model2_varcomp(y[o], X[o], Z, None if weights is None else weights[g][o])
        except (ValueError, np.linalg.LinAlgError):
            continue
        if np.isfinite(s[0]):
            rho[g] = s[1] / s.sum()
    rhomin = 1 / (1 - max_size) + 0.01; rhomax = 0.99
    rho = np.where(np.isfinite(rho), np.clip(rho, rhomin, rhomax), np.nan)
    a = np.arctanh(rho[np.isfinite(rho)])
    if len(a) == 0:
        return np.nan
    a = np.sort(a); k = int(np.floor(len(a) * trim))   # R mean(trim = ): floor(n * trim) values off each end
    return float(np.tanh(a[k:len(a) - k].mean() if len(a) - 2 * k > 0 else np.median(a)))


def contrast_design(X: np.ndarray, c: np.ndarray) -> np.ndarray:
    """The design reparameterized so that its first coefficient is the contrast `c` (R: `limmaContrastDesign()`)."""
    X = np.asarray(X, dtype=float); c = np.asarray(c, dtype=float).reshape(-1, 1); p = X.shape[1]
    if p > 1:
        Qc, _ = np.linalg.qr(c, mode="complete"); T = np.vstack([c.T, Qc[:, 1:].T])
    else:
        T = c.T
    return X @ np.linalg.inv(T)


def ebayes(fit: dict) -> dict:
    """limma's `eBayes()` for the first coefficient: the prior variance and df (`fitFDist()`), the moderated t, its p-value."""
    from .density import fit_f_prior
    s2 = fit["sigma"] ** 2; df = fit["df_residual"]
    pr = fit_f_prior(s2, df)
    d0, s20 = pr["df"], pr["var"]
    s2_post = s20 if not np.isfinite(d0) else (df * s2 + d0 * s20) / (df + d0)
    t = fit["coefficients"][:, 0] / fit["stdev_unscaled"][:, 0] / np.sqrt(s2_post)
    df_total = np.minimum(df + d0, np.nansum(df[np.isfinite(s2)]))   # limma: capped at the pooled df
    p = 2 * stats.t.sf(np.abs(t), df_total)
    return dict(t=t, p=p, df_total=df_total, s2_prior=s20, df_prior=d0, s2_post=s2_post)


def limma_voom(cm: pd.DataFrame, X: pd.DataFrame, cvec: np.ndarray, block=None) -> pd.DataFrame:
    """limma-voom for one cell type (R: cacoa's `estimateDEForTypeLimma()`).

    Parameters
    ----------
    cm : pandas.DataFrame (n_genes x n_samples)
        Pseudobulk counts.
    X : pandas.DataFrame (n_samples x n_coef)
        The design rows of the samples (the columns of `cm`).
    cvec : numpy.ndarray (n_coef,)
        The contrast over the columns of `X`.
    block : array-like (n_samples,), optional
        Level of the grouping variable per sample (a grouping term ``(1 | g)``): a random intercept per level through the
        intra-block correlation; ignored when no level holds two samples or the correlation cannot be estimated.

    Returns
    -------
    pandas.DataFrame
        Indexed by gene: ``log2FoldChange`` (the contrast on the log2 scale), ``AveExpr`` (mean log-CPM), ``stat`` (moderated t),
        ``pvalue``, ``padj`` (Benjamini-Hochberg), sorted by p-value; the attribute ``block_correlation`` (NaN when not used).
    """
    from .composition import bh_adjust
    counts = cm.to_numpy(dtype=float); Xm = X.loc[cm.columns].to_numpy(dtype=float)
    lib = counts.sum(axis=0) * tmm_factors(counts)
    if block is not None and len(np.atleast_1d(np.asarray(block, dtype=object))) == 0:
        block = None
    if block is not None:
        b = np.asarray(block)
        if pd.isna(pd.Series(b)).any() or len(b) != counts.shape[1] or np.bincount(np.unique(b, return_inverse=True)[1]).max() < 2:
            block = None
    rho = np.nan
    v = voom(counts, Xm, lib)
    if block is not None:
        rho = duplicate_correlation(v["E"], Xm, block, v["weights"])
        if np.isfinite(rho):
            v = voom(counts, Xm, lib, block=block, correlation=rho)
            rho = duplicate_correlation(v["E"], Xm, block, v["weights"])
    Xc = contrast_design(Xm, cvec)
    fit = lm_fit(v["E"], Xc, v["weights"], block=block if np.isfinite(rho) else None, correlation=rho if np.isfinite(rho) else 0.0)
    eb = ebayes(fit)
    res = pd.DataFrame({"log2FoldChange": fit["coefficients"][:, 0], "AveExpr": fit["Amean"], "stat": eb["t"], "pvalue": eb["p"]}, index=cm.index)
    res["padj"] = bh_adjust(res["pvalue"].to_numpy())
    res = res.sort_values("pvalue", kind="stable")
    res.attrs["block_correlation"] = rho
    return res
