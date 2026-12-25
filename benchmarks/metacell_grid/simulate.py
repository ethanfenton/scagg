"""
(Same simulator as benchmarks/metacell_power/simulate.py, plus gene-module
response patterns: n_modules, module_state_w.)
Multi-donor scRNA-seq simulator with known ground truth.

One cell type, ``n_donors`` donors split evenly into two conditions.  Counts are
gamma-Poisson (negative binomial) around a mean built from four parts:

    log mu[c, g] = log L[c] + log p[g]            library size x baseline
                 + b[d, g]                        donor effect (biological
                                                  between-donor variation)
                 + s[k(c), g]                     cell state within the donor
                 + delta[g] * 1{condition = B}    true DE (0 under the null)

* Donor effects ``b`` are what make cells from one donor correlated.  A method
  that treats cells (or metacells) as independent replicates mistakes this
  variation for a condition effect and returns false positives.
* Cell states (``n_states`` sub-states with donor-specific proportions) give
  each donor real internal structure, so similarity metacells have something
  to group by, and give donors slightly different compositions.
* Donors have unequal cell numbers.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
import pandas as pd


@dataclass
class SimParams:
    n_genes: int = 2000
    n_donors: int = 8               # split evenly into conditions A and B
    cells_min: int = 150            # cells per donor ~ U(cells_min, cells_max)
    cells_max: int = 500
    lib_mean: float = 4000.0        # mean UMIs per cell
    lib_sdlog: float = 0.4
    base_sdlog: float = 1.6         # spread of baseline gene abundances
    donor_sd: float = 0.25          # median SD of donor effects (log scale)
    donor_sd_spread: float = 0.5    # per-gene SD ~ donor_sd * lognormal(0, spread)
    n_states: int = 3
    state_frac_genes: float = 0.05  # genes that mark a cell state
    state_lfc_sd: float = 1.0
    state_conc: float = 10.0        # Dirichlet concentration of donor state mix
    cell_disp: float = 0.2          # NB dispersion at the single-cell level
    frac_de: float = 0.0            # 0 = null scenario
    lfc_min: float = 0.4            # |true log fold change| ~ U(min, max)
    lfc_max: float = 1.2
    # which condition-B cells respond to the treatment (carry the DE):
    resp_frac: float = 1.0          # fraction of eligible cells that respond
    resp_state: int | None = None   # only cells of this state are eligible
    resp_donor_sd: float = 0.0
    # gene-set patterns: DE genes split into n_modules modules; each module
    # has its own responding cells. module_state_w = None: responders of each
    # module drawn at random; w in (0, 1]: on average a share w of module k's
    # responders come from cell state k (partly state-dependent).
    n_modules: int = 1
    module_state_w: float | None = None      # donor-to-donor SD of the responder
                                    # fraction (logit scale), e.g. uneven
                                    # viral delivery across donors


def simulate(params: SimParams, seed: int):
    """Return (counts cells x genes int32, obs DataFrame, gene DataFrame)."""
    p = params
    rng = np.random.default_rng(seed)
    G, D = p.n_genes, p.n_donors

    log_p = rng.normal(0.0, p.base_sdlog, G)
    log_p -= np.log(np.exp(log_p).sum())

    tau = p.donor_sd * np.exp(rng.normal(0.0, p.donor_sd_spread, G))
    donor_eff = rng.normal(0.0, 1.0, (D, G)) * tau

    state_eff = np.zeros((p.n_states, G))
    n_state_genes = int(round(p.state_frac_genes * G))
    for k in range(p.n_states):
        idx = rng.choice(G, n_state_genes, replace=False)
        state_eff[k, idx] = rng.normal(0.0, p.state_lfc_sd, n_state_genes)

    is_de = np.zeros(G, dtype=bool)
    lfc = np.zeros(G)
    n_de = int(round(p.frac_de * G))
    if n_de:
        idx = rng.choice(G, n_de, replace=False)
        is_de[idx] = True
        lfc[idx] = rng.uniform(p.lfc_min, p.lfc_max, n_de) * rng.choice([-1, 1], n_de)
    module = np.full(G, -1)
    module[is_de] = rng.permutation(np.arange(n_de) % p.n_modules)

    condition = np.array(["A"] * (D // 2) + ["B"] * (D - D // 2))
    base_mix = np.ones(p.n_states) / p.n_states

    blocks, obs_rows = [], []
    for d in range(D):
        n = int(rng.integers(p.cells_min, p.cells_max + 1))
        mix = rng.dirichlet(p.state_conc * base_mix)
        state = rng.choice(p.n_states, n, p=mix)
        lib = p.lib_mean * np.exp(rng.normal(-p.lib_sdlog ** 2 / 2, p.lib_sdlog, n))
        log_mu = (np.log(lib)[:, None] + log_p[None, :] + donor_eff[d][None, :]
                  + state_eff[state])
        responder = np.zeros(n, dtype=bool)
        if condition[d] == "B":
            eligible = (state == p.resp_state) if p.resp_state is not None \
                else np.ones(n, dtype=bool)
            f = p.resp_frac
            if p.resp_donor_sd > 0 and 0 < f < 1:
                f = 1 / (1 + np.exp(-(np.log(f / (1 - f))
                                      + rng.normal(0, p.resp_donor_sd))))
            if p.n_modules == 1:
                responder = eligible & (rng.random(n) < f)
                log_mu = log_mu + responder[:, None] * lfc[None, :]
            else:
                for k in range(p.n_modules):
                    if p.module_state_w is None:
                        prob = np.full(n, f)
                    else:
                        w = p.module_state_w
                        prob = f * (w * (state == k) / max(mix[k], 1e-9) + (1 - w))
                    r_k = eligible & (rng.random(n) < np.minimum(prob, 1.0))
                    responder |= r_k
                    log_mu = log_mu + r_k[:, None] * (lfc * (module == k))[None, :]
        mu = np.exp(log_mu)
        # gamma-Poisson: lambda ~ Gamma(shape=1/phi, scale=mu*phi)
        lam = rng.gamma(1.0 / p.cell_disp, mu * p.cell_disp)
        blocks.append(rng.poisson(lam).astype(np.int32))
        for i in range(n):
            obs_rows.append((f"d{d}_c{i}", f"donor{d}", condition[d], f"state{state[i]}",
                             bool(responder[i])))

    counts = np.vstack(blocks)
    obs = pd.DataFrame(obs_rows, columns=["cell", "sample", "condition", "state",
                                          "responder"])
    obs = obs.set_index("cell")
    obs["cell_type"] = "T"  # one cell type
    genes = pd.DataFrame({"is_de": is_de, "lfc": lfc, "donor_sd": tau},
                         index=[f"g{g}" for g in range(G)])
    return counts, obs, genes


def params_dict(params: SimParams) -> dict:
    return asdict(params)
