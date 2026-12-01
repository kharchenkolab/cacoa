"""Gene-set enrichment (cacoa.enrichment): the enrichment score against a brute-force running sum (fgsea's ES, checked to equal
fgsea's on the ms tutorial data), the hypergeometric test, a planted set found by both methods, and the heatmap."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from cacoa.enrichment import Enrichment, _es, gsea, ora, read_gmt


def brute_es(pos, w, N):
    """GSEA's running sum over all ranks (weight |score|), the extreme deviation."""
    inset = np.zeros(N, bool); inset[pos] = True
    hit = np.cumsum(np.where(inset, w, 0)) / w[inset].sum(); miss = np.cumsum(~inset) / (N - inset.sum())
    run = hit - miss
    return run.max() if run.max() >= -run.min() else run.min()


def test_es_equals_running_sum():
    rng = np.random.default_rng(3); N = 300; w = np.sort(np.abs(rng.normal(size=N)))[::-1]
    for k in (5, 20, 80):
        P = np.sort(np.vstack([rng.choice(N, k, replace=False) for _ in range(30)]), axis=1)
        assert np.allclose(_es(P, w, N), [brute_es(p, w, N) for p in P], atol=1e-12)


def test_ora_hypergeometric():
    U = [f"g{i}" for i in range(200)]; sets = {"A": U[:30], "B": U[100:140], "tiny": U[:3]}
    sel = U[:20] + U[150:160]
    d = ora(sel, U, sets, min_size=5).set_index("term")
    assert "tiny" not in d.index and d.loc["A", "overlap"] == 20
    assert np.isclose(d.loc["A", "pvalue"], stats.hypergeom.sf(19, 200, 30, 30))
    assert d.loc["B", "overlap"] == 0 and d.loc["B", "pvalue"] == 1.0


def test_planted_set_found():
    rng = np.random.default_rng(5); genes = [f"g{i}" for i in range(2000)]
    z = pd.Series(rng.normal(size=2000), index=genes); planted = genes[:40]; z[planted] += 2.5
    sets = {"planted": planted, **{f"rand{j}": list(rng.choice(genes, 40, replace=False)) for j in range(60)}}
    g = gsea(z, sets, n_perm=500, seed=1).set_index("term")
    assert g.loc["planted", "NES"] > 1.5 and g.loc["planted", "padj"] < 0.05 and (g.drop("planted")["padj"] > 0.05).mean() > 0.9
    assert set(g.loc["planted", "leading_edge"].split("/")) <= set(planted)
    assert (g["padj"] > 0).all()   # floored at the permutation resolution: no FDR of 0 for the planted set
    top = z.sort_values(ascending=False).index[:100]
    o = ora(top, genes, sets).set_index("term"); assert o.loc["planted", "padj"] < 1e-6


def test_gmt_and_plot(tmp_path):
    pytest.importorskip("anndata")
    import matplotlib
    matplotlib.use("Agg")
    from cacoa import pl, tl
    from cacoa.datasets import sim_cohort
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    de = tl.de_per_cell_type(ad, "~ treatment", "treatment", sample_meta=meta, method="limma-voom", min_cell_count=3)
    genes = list(ad.var_names); rng = np.random.default_rng(2)
    top = de.results[next(iter(de.results))]; up = list(top.sort_values("Z", ascending=False)["Gene"][:30])
    sets = {"up_genes": up, **{f"s{j}": list(rng.choice(genes, 30, replace=False)) for j in range(40)}}
    gmt = tmp_path / "s.gmt"; gmt.write_text("\n".join(f"{k}\tna\t" + "\t".join(v) for k, v in sets.items()))
    assert read_gmt(gmt)["up_genes"] == up
    enr = tl.enrichment(de, gmt, method="gsea", n_perm=200)
    assert isinstance(enr, Enrichment) and set(enr.results) == set(de.results)
    assert "up_genes" in set(enr.table(p_adj=0.25)["term"])
    pl.enrichment(enr, p_adj=0.25, show=False)
    enr2 = tl.enrichment(de, sets, method="ora", n_top_genes=50)
    assert set(enr2.results[next(iter(enr2.results))]["direction"]) == {"up", "down", "all"}
