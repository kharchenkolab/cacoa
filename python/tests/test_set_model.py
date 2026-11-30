"""set_model: the printed model (as R's cao$setModel()) and the analyses taking it in place of formula and test."""
import numpy as np
import pandas as pd
import pytest

from cacoa.model import set_model


def _batched_meta():
    # five batches, two of them holding both conditions (the shape of the ms tutorial's Seqbatch)
    rows = [("A", "MS")] * 3 + [("A", "Control")] * 2 + [("B", "MS")] * 2 + [("B", "Control")] * 3 + [("C", "MS")] * 4 + [("D", "Control")] * 3 + [("E", "MS")] * 4
    return pd.DataFrame(rows, columns=["batch", "diagnosis"], index=[f"s{i}" for i in range(len(rows))])


def test_set_model_grouping_term():
    m = set_model(_batched_meta(), "~ diagnosis + (1 | batch)", "diagnosis")
    assert m.design.target == "MS" and m.design.reference == "Control" and m.design.block_vars == ["batch"]
    assert round(m.plan.n_distinct) == 100 and m.n_exchangeable() == 10
    s = repr(m)
    assert "grouping term (1 | batch)" in s and "Test: diagnosis: MS vs Control" in s and "matched a control-like name" in s
    assert "10 of 21 samples can change their value" in s and "3 of 5 levels hold one value" in s


def test_set_model_unblocked_and_explicit_levels():
    m = set_model(_batched_meta(), "~ diagnosis", "diagnosis: Control vs MS")
    assert m.design.target == "Control" and m.n_exchangeable() == 21 and "to change" not in repr(m) and "unadjusted" in repr(m)


def test_analyses_take_the_model():
    pytest.importorskip("anndata")
    from cacoa import tl
    from cacoa.datasets import sim_cohort
    ad = sim_cohort(); meta = ad.uns["sample_meta"]
    model = tl.set_model(ad, "~ treatment", "treatment", sample_meta=meta)
    a = tl.composition(ad, model, n_randomizations=99, seed=1)
    b = tl.composition(ad, "~ treatment", "treatment", sample_meta=meta, n_randomizations=99, seed=1)
    pd.testing.assert_frame_equal(a.table(), b.table())
    with pytest.raises(ValueError):
        tl.composition(ad, "~ treatment", sample_meta=meta)
