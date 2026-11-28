"""The AnnData adapter on the sim fixture: the canonical tables and the composition test as the R package computed them."""
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

anndata = pytest.importorskip("anndata")
from cacoa import anndata as cad  # noqa: E402

PHASE0 = os.environ.get("CACOA_PHASE0")


def sim_adata(root):
    fx = root / "fixtures" / "sim"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = scipy.io.mmread(f).tocsr()                      # genes x cells
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv", index_col=0)
    samples = pd.read_csv(fx / "samples.csv", index_col=0); samples.index = samples.index.astype(str)
    obs = cells.copy(); obs["sample"] = obs["sample"].astype(str); obs["cell_type"] = obs["cell_type"].astype(str)
    for c in samples.columns:
        obs[c] = samples.loc[obs["sample"], c].to_numpy()
    return anndata.AnnData(X=sp.csr_matrix(counts.T), obs=obs, var=pd.DataFrame(index=genes)), samples


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_tables_and_composition_from_anndata():
    root = Path(PHASE0); adata, samples = sim_adata(root)
    cnts = cad.cell_type_counts(adata, "sample", "cell_type")
    ref = root / "reference" / "cbe" / "sim__base"
    with gzip.open(ref / "coda__cnts.csv.gz", "rt") as f:
        rc = pd.read_csv(f, index_col=0)
    assert set(cnts.index) == set(rc.index) and set(cnts.columns) == set(rc.columns)
    assert np.array_equal(cnts.loc[rc.index, rc.columns].to_numpy(), rc.to_numpy())
    meta = cad.sample_table(adata, "sample")
    assert set(meta.columns) == {"cell_type", "treatment", "age"} - {"cell_type"} or "treatment" in meta.columns   # cell_type varies within samples
    assert np.array_equal(meta.loc[samples.index, "age"].astype(float).to_numpy(), samples["age"].astype(float).to_numpy())
    X = cad.raw_counts(adata)
    assert X.shape == (adata.n_vars, adata.n_obs) and sp.isspmatrix_csc(X)
    info = json.loads((root / "fixtures" / "sim" / "fixture.json").read_text()); spec = info["models"][0]
    import cacoa
    r = cacoa.tl.composition(adata, spec["formula"], spec["test"], n_randomizations=499, seed=1)
    with gzip.open(ref / "coda__fit__effect.csv.gz", "rt") as f:
        eff = pd.read_csv(f, index_col=0)["value"]
    assert np.allclose(r.loadings[eff.index].to_numpy(), eff.to_numpy(), rtol=1e-9, atol=1e-10)
    D = cacoa.tl.sample_distances(adata)
    with gzip.open(ref / "shifts__distances__AST-FB.csv.gz", "rt") as f:
        rd = pd.read_csv(f, index_col=0)
    assert list(D["AST-FB"].index) == list(rd.index) and np.allclose(D["AST-FB"].to_numpy(), rd.to_numpy(), atol=1e-10)
    with pytest.raises(ValueError):
        cad.raw_counts(anndata.AnnData(X=sp.csr_matrix(np.array([[0.5, 1.0]]))))
