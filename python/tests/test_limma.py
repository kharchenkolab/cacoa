"""The native limma-voom (cacoa.limma) against R's limma on the same pseudobulk counts (tests/data/limma, written by
env/dump_limma_fixture.R with cacoa's estimateDEForTypeLimma()): TMM, voom, the intra-block correlation of a grouping term,
the fit on the contrast design and the empirical Bayes moderation, to rounding."""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cacoa.limma import choose_lowess_span, contrast_design, limma_voom, tmm_factors

DATA = Path(__file__).parent / "data" / "limma"
CASES = sorted(p.name[:-8] for p in DATA.glob("*.json.gz"))


def load(case):
    js = json.loads(gzip.open(DATA / f"{case}.json.gz", "rt").read())
    cm = pd.DataFrame(np.asarray(js["counts"], dtype=float), index=js["genes"], columns=js["samples"])
    X = pd.DataFrame(np.asarray(js["design"], dtype=float), index=js["samples"], columns=js["design_columns"])
    return js, cm, X


@pytest.mark.parametrize("case", CASES)
def test_limma_voom_matches_r(case):
    js, cm, X = load(case); e = pd.DataFrame(js["expected"]).set_index("gene")
    res = limma_voom(cm, X, np.asarray(js["contrast"], dtype=float), block=js.get("block") or None)
    rho = js.get("block_correlation")
    if rho is None:
        assert np.isnan(res.attrs["block_correlation"])
    else:
        assert abs(res.attrs["block_correlation"] - rho) < 1e-9
    g = e.index
    for col in ["log2FoldChange", "AveExpr", "stat"]:
        assert np.allclose(res.loc[g, col], e[col], rtol=1e-8, atol=1e-10), col
    assert np.allclose(np.log10(res.loc[g, "pvalue"]), np.log10(e["pvalue"]), atol=1e-8)
    assert np.allclose(res.loc[g, "padj"], e["padj"], rtol=1e-8, atol=1e-12)


def test_helpers():
    assert choose_lowess_span(50) == 1.0 and abs(choose_lowess_span(1000) - (0.3 + 0.7 * 0.05 ** (1 / 3))) < 1e-12
    x = np.random.default_rng(1).poisson(5, size=(200, 6)).astype(float)
    f = tmm_factors(x); assert np.isclose(np.exp(np.mean(np.log(f))), 1.0)
    X = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1], [0, 1, 0, 1, 0, 1]]); c = np.array([0.0, 1.0, 0.0])
    Xc = contrast_design(X, c)
    b = np.linalg.lstsq(X, x[0], rcond=None)[0]; bc = np.linalg.lstsq(Xc, x[0], rcond=None)[0]
    assert np.isclose(bc[0], c @ b)   # the first coefficient of the reparameterized design is the contrast


def test_aliased_design_columns():
    """An aliased column (as a patient with one sample gives a fixed patient factor) leaves the contrast's results unchanged."""
    js, cm, X = load(CASES[0]); c = np.asarray(js["contrast"], dtype=float)
    Xa = X.copy(); Xa["dup"] = Xa.iloc[:, -1]                   # aliased with the last column
    r0 = limma_voom(cm, X, c); r1 = limma_voom(cm, Xa, np.append(c, 0.0))
    assert np.allclose(r0["stat"], r1.loc[r0.index, "stat"], rtol=1e-8) and np.allclose(r0["pvalue"], r1.loc[r0.index, "pvalue"], rtol=1e-7)
