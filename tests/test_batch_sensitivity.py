import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "run_gse145356_batch_sensitivity.py"


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("batch_sens", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_projection_of_scaled_signature(mod):
    rng = np.random.default_rng(0)
    bt = pd.Series(rng.normal(size=500), index=[f"g{i}" for i in range(500)])
    s = mod.projection_stats(bt, 0.3 * bt)
    assert s["projection"] == pytest.approx(0.3)
    assert s["cosine"] == pytest.approx(1.0)
    assert s["n_genes"] == 500


def test_projection_uses_shared_genes_only(mod):
    bt = pd.Series([1.0, 2.0, 3.0], index=["a", "b", "c"])
    bw = pd.Series([1.0, np.nan, 0.0, 5.0], index=["a", "b", "c", "d"])
    s = mod.projection_stats(bt, bw)
    assert s["n_genes"] == 2
    assert s["projection"] == pytest.approx(1.0 / 10.0)


def test_attenuation_bounds(mod):
    b = mod.attenuation_bounds(0.1, 0.4)
    assert b["tipping_point_k"] == pytest.approx(5.0)
    assert b["max_k_from_positive_control"] == pytest.approx(2.5)
    assert b["max_corrected_projection"] == pytest.approx(0.25)
    assert not b["tipping_point_reachable"]
    assert mod.attenuation_bounds(0.3, 0.5)["tipping_point_reachable"]


def test_thin_to_depth_hits_target_and_leaves_others():
    spec = importlib.util.spec_from_file_location(
        "depth_matched", SCRIPT.parent / "run_gse145356_depth_matched_batch.py"
    )
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    rng = np.random.default_rng(1)
    counts = pd.DataFrame(rng.poisson(200, size=(3, 2000)), index=["a", "b", "c"])
    out = m.thin_to_depth(counts, ["a", "b"], target=100_000, rng=np.random.default_rng(2))
    assert out.loc[["a", "b"]].sum(axis=1).between(98_000, 102_000).all()
    assert out.loc["c"].equals(counts.loc["c"])
    assert (out <= counts).all().all()
