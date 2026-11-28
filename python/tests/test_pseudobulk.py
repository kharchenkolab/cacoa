"""The pseudobulk profiles against R's pseudobulkFromCounts() on the sim fixture (tests/data/sim_pseudobulk, written by R)."""
import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.io

from cacoa.pseudobulk import pseudobulk

PHASE0 = os.environ.get("CACOA_PHASE0")
DATA = Path(__file__).parent / "data" / "sim_pseudobulk"


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_pseudobulk_equals_r():
    fx = Path(PHASE0) / "fixtures" / "sim"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = scipy.io.mmread(f)
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv")
    pb = pseudobulk(counts, genes, cells["cell_type"], cells["sample"])
    settings = dict(l.split(" ", 1) for l in (DATA / "settings.txt").read_text().strip().split("\n"))
    assert abs(pb.scale - float(settings["scale"])) < 1e-9
    assert pb.genes == (DATA / "genes.txt").read_text().split("\n")[:len(pb.genes)]
    types = settings["types"].split(";")
    assert list(pb.profiles) == types
    for ct in types:
        with gzip.open(DATA / f"cm_{re.sub('[^A-Za-z0-9]', '_', ct)}.csv.gz", "rt") as f:
            ref = pd.read_csv(f, index_col=0)
        got = pb.profiles[ct].loc[ref.index, ref.columns]
        assert np.array_equal(np.isnan(got.to_numpy()), np.isnan(ref.to_numpy()))
        assert np.allclose(got.to_numpy(), ref.to_numpy(), rtol=1e-12, atol=1e-12, equal_nan=True)
    with gzip.open(DATA / "n_cells.csv.gz", "rt") as f:
        nc = pd.read_csv(f, index_col=0)
    assert np.array_equal(pb.n_cells.loc[nc.index, nc.columns].to_numpy(), nc.to_numpy())
    with gzip.open(DATA / "det_frac.csv.gz", "rt") as f:
        df = pd.read_csv(f, index_col=0)
    assert np.allclose(pb.det_frac.loc[df.index, df.columns].to_numpy(), df.to_numpy(), atol=1e-12)


@pytest.mark.skipif(PHASE0 is None, reason="CACOA_PHASE0 not set")
def test_sample_distances_equal_r():
    from cacoa.pseudobulk import sample_distances
    root = Path(PHASE0); fx = root / "fixtures" / "sim"
    with gzip.open(fx / "counts.mtx.gz", "rb") as f:
        counts = scipy.io.mmread(f)
    genes = (fx / "genes.txt").read_text().split("\n")[:counts.shape[0]]
    cells = pd.read_csv(fx / "cells.csv")
    pb = pseudobulk(counts, genes, cells["cell_type"], cells["sample"], min_cells_per_sample=10)   # the distance model: min.cells.magnitude
    D = sample_distances(pb)
    ref = root / "reference" / "cbe" / "sim__base"
    for ct in pb.profiles:
        with gzip.open(ref / f"shifts__distances__{re.sub('[^A-Za-z0-9._-]', '_', ct)}.csv.gz", "rt") as f:
            r = pd.read_csv(f, index_col=0)
        got = D[ct]
        assert list(got.index) == list(r.index), ct
        assert np.allclose(got.to_numpy(), r.to_numpy(), rtol=1e-10, atol=1e-10), ct
