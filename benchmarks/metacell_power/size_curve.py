"""Genes found at each metacell size (README figure 4).

20 % of treated cells respond; ~500-1,500 cells per donor; 8 donors (4 vs 4);
12 simulated datasets. Each size is tested with the same donor-level
90th/10th-percentile tail test that scagg's size check uses (pure Python).
Sizes that would leave fewer than 2 metacells in any donor are skipped.

    python size_curve.py results/size_curve.csv
"""

from __future__ import annotations

import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

SIZES = (1, 2, 3, 5, 8, 10, 15, 20, 30, 40, 50, 75, 100, 150, 200)
RESP_FRAC = 0.2
CELLS = (500, 1500)
REPS = 12
MIN_UNITS = 2


def run_one(rep: int) -> list[dict]:
    import anndata as ad
    from scipy import sparse
    import scagg
    from scagg._size_check import _power_at_fdr, _tail_test
    from common import pca_embedding
    from simulate import SimParams, simulate

    p = replace(SimParams(frac_de=0.10, lfc_min=0.8, lfc_max=2.0),
                cells_min=CELLS[0], cells_max=CELLS[1], resp_frac=RESP_FRAC)
    counts, obs, genes = simulate(p, zlib.crc32(f"size_curve_{rep}".encode()) % 10_000_000)
    samples = obs["sample"].to_numpy()
    donors = np.unique(samples)
    pb = np.vstack([counts[samples == d].sum(0) for d in donors])
    cpm = pb / pb.sum(1, keepdims=True) * 1e6
    keep = (cpm >= 5).sum(0) >= len(donors) // 2
    counts = counts[:, keep].astype(np.int64)
    truth = genes["is_de"].to_numpy()[keep]
    sign = np.sign(genes["lfc"].to_numpy()[keep])
    is_b = np.array([obs.loc[obs["sample"] == d, "condition"].iat[0] == "B" for d in donors])
    a = ad.AnnData(X=sparse.csr_matrix(counts),
                   obs=pd.DataFrame({"sample": samples, "ct": "x"},
                                    index=[f"c{i}" for i in range(len(samples))]))
    a.obsm["X_pca"] = pca_embedding(counts, seed=rep)
    n_min = np.unique(samples, return_counts=True)[1].min()

    rows = []
    for s in [x for x in SIZES if n_min / x >= MIN_UNITS] + ["pb"]:
        if s == 1:
            U, us = counts, samples
        elif s == "pb":
            U, us = pb[:, keep], donors
        else:
            m = scagg.make_metacells_by_size(a, ["ct", "sample"], s, method="similarity")
            U = m.X.toarray() if sparse.issparse(m.X) else np.asarray(m.X)
            us = m.obs["sample"].astype(str).to_numpy()
        if s == "pb":
            from scagg._size_check import _logcpm, _moderated_t
            pv, lfc = _moderated_t(_logcpm(U).T, is_b)
        else:
            pv, lfc = _tail_test(U, us, donors, is_b)
        rows.append(dict(rep=rep, size=str(s), units_per_donor=len(us) / len(donors),
                         power=_power_at_fdr(pv, truth & (np.sign(lfc) == sign), truth.sum())))
    return rows


def main(out: str) -> None:
    with ProcessPoolExecutor(4) as ex:
        rows = [r for rs in ex.map(run_one, range(REPS)) for r in rs]
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).groupby("size", sort=False)["power"].agg(["mean", "count"]).round(3))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(HERE / "results" / "size_curve.csv"))
