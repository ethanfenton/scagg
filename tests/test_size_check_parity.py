"""The R port of the size check is tested against these fixture files
(R/scagg/tests/testthat/test-size-check.R). Check that Python still
reproduces them, so the two implementations stay in step."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scagg import _size_check as sc

FIX = Path(__file__).resolve().parents[1] / "R/scagg/tests/testthat/fixtures"


@pytest.mark.skipif(not FIX.exists(), reason="R fixtures not present")
def test_python_reproduces_r_fixture():
    f = lambda n: FIX / f"size_check_{n}.csv"
    X = np.loadtxt(f("counts"), delimiter=",", dtype=np.int64)
    emb = np.loadtxt(f("emb"), delimiter=",")
    donor = pd.read_csv(f("cells"))["donor"].to_numpy().astype(str)
    dtab = pd.read_csv(f("donors"))
    sign = np.loadtxt(f("sign"))
    want = pd.read_csv(f("expected_power"))
    donors = np.unique(donor)
    assert list(donors) == list(dtab["donor"])
    is_b = dtab["is_b"].to_numpy() == 1
    got = sc._score_sizes(X, donor, donors, is_b, sign, emb, want["cell_size"].tolist())
    np.testing.assert_allclose(got["power"], want["power"], atol=1e-12)
    U, ud = sc._metacell_counts(X, donor, donors, emb, 5)
    p, _ = sc._tail_test(U, ud, donors, is_b)
    np.testing.assert_allclose(p, np.loadtxt(f("expected_p5")), rtol=1e-8, atol=1e-12)
