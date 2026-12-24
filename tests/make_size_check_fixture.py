"""Regenerate the fixture files shared by the Python and R size-check tests:
    python tests/make_size_check_fixture.py
"""
from pathlib import Path

import numpy as np
from scagg import _size_check as sc
rng = np.random.default_rng(11)
G, per, D = 120, 60, 6
base = rng.lognormal(0, 1, G); base = base / base.sum() * 1500
st = rng.integers(0, 2, D * per)
state_eff = np.exp(rng.normal(0, 1, (2, G)) * (rng.random((2, G)) < 0.15))
counts = rng.poisson(base * state_eff[st] * np.exp(rng.normal(0, 0.2, (D, G)))[np.repeat(np.arange(D), per)])
donor = np.repeat([f"d{i}" for i in range(D)], per)
donors = np.unique(donor)
X, is_b, sign = sc._plant(counts.astype(np.int64), donor, donors, rng, 0.5)
emb = sc._pca(X)
sizes = [3, 5, 8, 12]
res = sc._score_sizes(X, donor, donors, is_b, sign, emb, sizes)
U, ud = sc._metacell_counts(X, donor, donors, emb, 5)
p, d = sc._tail_test(U, ud, donors, is_b)
F = str(Path(__file__).resolve().parents[1] / "R/scagg/tests/testthat/fixtures/size_check_")
np.savetxt(F + "counts.csv", X, fmt="%d", delimiter=",")
np.savetxt(F + "emb.csv", emb, fmt="%.10g", delimiter=",")
np.savetxt(F + "sign.csv", sign, fmt="%d")
open(F + "cells.csv", "w").write("donor\n" + "\n".join(donor) + "\n")
open(F + "donors.csv", "w").write("donor,is_b\n" + "".join(f"{d},{int(b)}\n" for d, b in zip(donors, is_b)))
res.to_csv(F + "expected_power.csv", index=False)
np.savetxt(F + "expected_p5.csv", p, fmt="%.12g")
print(res)
