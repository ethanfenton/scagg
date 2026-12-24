"""Tests for the optional metacell size check."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scagg import estimate_cell_size, make_metacells_by_size
from scagg._size_check import _moderated_t, run_size_check


@pytest.fixture
def donor_adata():
    """6 donors x 120 cells x 300 genes, two cell states, donor effects."""
    rng = np.random.default_rng(3)
    n_donors, per, G = 6, 120, 300
    base = rng.lognormal(0, 1.2, G)
    base = base / base.sum() * 2000
    state_eff = np.exp(rng.normal(0, 0.8, (2, G)) * (rng.random((2, G)) < 0.1))
    X, sample, state = [], [], []
    for d in range(n_donors):
        donor_eff = np.exp(rng.normal(0, 0.2, G))
        st = rng.integers(0, 2, per)
        mu = base * donor_eff * state_eff[st]
        X.append(rng.poisson(rng.gamma(5, mu / 5)))
        sample += [f"d{d}"] * per
        state += list(st)
    obs = pd.DataFrame({"sample": sample, "cell_type": "T",
                        "condition": np.where(np.arange(n_donors * per) < 3 * per, "ctrl", "trt"),
                        "state": state},
                       index=[f"c{i}" for i in range(n_donors * per)])
    a = ad.AnnData(X=sparse.csr_matrix(np.vstack(X).astype(np.float32)), obs=obs)
    a.var_names = [f"g{i}" for i in range(G)]
    a.obsm["X_pca"] = rng.normal(size=(a.n_obs, 5))
    return a


def test_default_cell_size_is_10(donor_adata):
    r = make_metacells_by_size(donor_adata, ["cell_type", "sample"])
    assert r.uns["scagg_cell_size"] == 10
    assert r.n_obs == 6 * 12
    assert "scagg_size_check" not in r.uns


def test_estimate_cell_size_returns_candidate(donor_adata):
    out = estimate_cell_size(donor_adata, "sample", n_reps=2, sizes=(3, 5, 10, 20))
    assert out["cell_size"] in (3, 5, 10, 20)
    assert set(out["results"]["cell_size"]) == {3, 5, 10, 20}
    assert out["results"]["power"].between(0, 1).all()
    assert out["per_cluster"].shape[0] == 1


def test_sizes_leaving_few_metacells_are_skipped(donor_adata):
    res = run_size_check(donor_adata.X, donor_adata.obs["sample"], n_reps=1,
                         sizes=(5, 24, 25, 50))
    # 120 cells per donor: 24 gives 5 metacells, 25 and 50 give fewer
    assert set(res["cell_size"]) == {5, 24}


def test_optimize_size_in_make_metacells(donor_adata):
    r = make_metacells_by_size(donor_adata, ["cell_type", "sample"], optimize_size=True,
                               response_frac=0.5, method="similarity",
                               size_check_kwargs=dict(n_reps=2, sizes=(5, 10, 20)))
    chosen = r.uns["scagg_cell_size"]
    assert chosen in (5, 10, 20)
    assert r.uns["scagg_size_check"]["response_frac"] == 0.5
    assert r.n_obs == 6 * (120 // chosen)


def test_control_only(donor_adata):
    with pytest.raises(ValueError, match="could not run"):
        estimate_cell_size(donor_adata, "sample", condition_col="condition",
                           control="ctrl", n_reps=1, sizes=(10,))
    # all donors are fine
    estimate_cell_size(donor_adata, "sample", n_reps=1, sizes=(10,))


def test_bad_arguments(donor_adata):
    with pytest.raises(ValueError, match="response_frac"):
        run_size_check(donor_adata.X, donor_adata.obs["sample"], response_frac=0)
    with pytest.raises(ValueError, match="must be one of group_vars"):
        make_metacells_by_size(donor_adata, ["sample"], optimize_size=True,
                               sample_col="cell_type")
    with pytest.raises(ValueError, match="directly"):
        make_metacells_by_size(donor_adata, ["sample"], optimize_size=True,
                               size_check_kwargs={"response_frac": 0.2})


def test_moderated_t_null_is_calibrated():
    rng = np.random.default_rng(0)
    y = rng.normal(size=(4000, 8)) * rng.lognormal(0, 0.3, (4000, 1))
    p, _ = _moderated_t(y, np.array([0, 0, 0, 0, 1, 1, 1, 1]))
    assert abs((p < 0.05).mean() - 0.05) < 0.015


def test_planted_signal_is_found():
    """With a strong, broad response the check should find most planted genes."""
    rng = np.random.default_rng(5)
    G, per = 400, 150
    base = rng.lognormal(0, 1, G)
    base = base / base.sum() * 4000
    X = np.vstack([rng.poisson(base * np.exp(rng.normal(0, 0.1, G)), (per, G))
                   for _ in range(8)])
    donor = np.repeat([f"d{i}" for i in range(8)], per)
    res = run_size_check(X, donor, response_frac=1.0, n_reps=2, sizes=(10, 20))
    assert res["power"].mean() > 0.5
