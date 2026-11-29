"""Differential expression per cell type: the pseudobulk inputs equal R's (the per-type count tables of the sim reference,
integers, same genes and samples), and pydeseq2's Wald test on R's own inputs agrees with DESeq2's results (the reference
`de.deseq2__<type>__res` tables) up to the differences of the two implementations: log fold changes and their errors close,
p-values rank-correlated, the same calls at padj < 0.05 for nearly every gene."""
import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

from cacoa import build_design

PHASE0 = os.environ.get("CACOA_PHASE0")
pydeseq2 = pytest.importorskip("pydeseq2")


def read(path, index_col=0):
    with gzip.open(path, "rt") as f:
        return pd.read_csv(f, index_col=index_col)


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_pseudobulk_inputs_equal_r():
    from cacoa.de import pseudobulk_counts_per_type
    root = Path(PHASE0); fx = root / "fixtures" / "sim"; ref = root / "reference" / "cbe" / "sim__base"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = sp.csc_matrix(scipy.io.mmread(f))
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv"); meta = pd.read_csv(fx / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    pb = pseudobulk_counts_per_type(counts, genes, cells["sample"].astype(str), cells["cell_type"].astype(str), list(meta.index))
    pb = {re.sub("[^A-Za-z0-9._-]", "_", ct): v for ct, v in pb.items()}   # the reference files sanitize the cell-type names
    n = 0
    for p in sorted(ref.glob("de.deseq2__*__cm.csv.gz")):
        ct = re.sub(r"^de\.deseq2__|__cm\.csv\.gz$", "", p.name)
        r = read(p); cm, _ = pb[ct]
        assert list(cm.columns) == list(r.columns), ct
        assert set(cm.index) == set(r.index), (ct, len(cm), len(r))
        assert np.array_equal(cm.loc[r.index].to_numpy(), r.to_numpy()), ct
        n += 1
    assert n >= 5


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_pydeseq2_agrees_with_deseq2_on_r_inputs():
    from cacoa.de import add_z_scores, deseq2_wald
    root = Path(PHASE0); ref = root / "reference" / "cbe" / "sim__base"
    meta = pd.read_csv(root / "fixtures" / "sim" / "samples.csv", index_col=0); meta.index = meta.index.astype(str)
    d = build_design(meta, "~ treatment + age", "treatment")
    worst = dict(lfc=0.0, se=0.0, rho=1.0, calls=1.0, stat=1.0)
    for p in sorted(ref.glob("de.deseq2__*__res.csv.gz"))[:4]:
        ct = re.sub(r"^de\.deseq2__|__res\.csv\.gz$", "", p.name)
        cm = read(ref / f"de.deseq2__{ct}__cm.csv.gz"); rr = read(p)
        F = d.F.loc[cm.columns]; keep = np.abs(F.to_numpy()).sum(axis=0) > 1e-12; X = F.loc[:, keep]; cvec = d.contrast.reindex(F.columns).fillna(0.0).to_numpy()[keep]
        res = add_z_scores(deseq2_wald(cm, meta.loc[cm.columns], X, cvec))
        common = [g for g in rr.index if g in res.index]
        a = res.loc[common]; b = rr.loc[common]
        lfc = np.quantile(np.abs(a["log2FoldChange"] - b["log2FoldChange"]), 0.95); se = np.median(np.abs(a["lfcSE"] - b["lfcSE"]) / b["lfcSE"])
        rho = pd.Series(a["pvalue"].to_numpy()).corr(pd.Series(b["pvalue"].to_numpy()), method="spearman")
        calls = np.mean((a["padj"] < 0.05).to_numpy() == (b["padj"] < 0.05).to_numpy())
        stat = np.corrcoef(a["stat"], b["stat"])[0, 1]
        worst = dict(lfc=max(worst["lfc"], lfc), se=max(worst["se"], se), rho=min(worst["rho"], rho), calls=min(worst["calls"], calls), stat=min(worst["stat"], stat))
        assert np.allclose(a["baseMean"], b["baseMean"], rtol=1e-6), ct
        assert np.mean(np.sign(a["Z"]) == np.sign(b["Z"])) > 0.99, ct
    # measured on the sim fixture (pydeseq2 0.7 against DESeq2): LFC within 0.01 for 95 % of the genes, errors 7-10 % larger in
    # pydeseq2 (its dispersion fit), Wald statistics correlated 0.993-0.998, the same call at padj < 0.05 for 99.5 % of the genes
    assert worst["lfc"] < 0.02 and worst["se"] < 0.15 and worst["rho"] > 0.99 and worst["calls"] > 0.98 and worst["stat"] > 0.99, worst
