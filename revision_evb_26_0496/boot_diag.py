#!/usr/bin/env python3
"""Diagnostic for Reviewer 2 major #1: why is the block-bootstrap CI NARROWER
than the OLS CI?  Read-only: reads the saved primary site tables, writes nothing
into the repository.

Variants tested, all on the same resampled rows:
  A  published      : restandardize x and y inside each replicate (as shipped)
  B  fixed-scale    : standardize ONCE on the original sample, never again
  C  iid pairs      : ordinary case resampling of single sites, restandardized
  D  iid pairs      : ordinary case resampling of single sites, fixed scale
plus block-length sweep for the published estimator.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

REPO = Path("/Users/anthony/Documents/sheath_evolution")
PRED = ["R", "rsa", "wcn", "gnm"]
SEED = 20261013
NBOOT = 10_000
BLOCK = 10


def z(v):
    return (v - v.mean()) / v.std(ddof=1)


def ols(d):
    X = sm.add_constant(d[PRED].apply(z))
    y = z(d["rate"])
    m = sm.OLS(y, X).fit()
    ci = m.conf_int(alpha=0.05)
    return dict(beta=float(m.params["R"]), se=float(m.bse["R"]),
                p=float(m.pvalues["R"]),
                ci=[float(ci.loc["R", 0]), float(ci.loc["R", 1])],
                r2=float(m.rsquared), n=len(d))


def slope(s, restandardize):
    """Standardized slope on R for one resample."""
    if restandardize:
        X = sm.add_constant(s[PRED].apply(z).to_numpy())
        y = z(s["rate"]).to_numpy()
    else:
        # scale fixed by the ORIGINAL sample: the usual meaning of a
        # standardized coefficient held constant across replicates
        X = sm.add_constant(s[[p + "_z0" for p in PRED]].to_numpy())
        y = s["rate_z0"].to_numpy()
    if np.nanmin(X[:, 1:].std(axis=0, ddof=1)) == 0 or y.std(ddof=1) == 0:
        return np.nan
    try:
        return np.linalg.lstsq(X, y, rcond=None)[0][1]
    except np.linalg.LinAlgError:
        return np.nan


def block_boot(d, restandardize=True, block=BLOCK, nboot=NBOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    d = d.sort_values("seqres_pos").reset_index(drop=True)
    d["_block"] = (d.seqres_pos - 1) // block
    blocks = [g.index.to_numpy() for _, g in d.groupby("_block")]
    n = len(d)
    out = np.full(nboot, np.nan)
    for b in range(nboot):
        idx = []
        while len(idx) < n:
            idx.extend(blocks[rng.integers(len(blocks))])
        out[b] = slope(d.loc[np.asarray(idx[:n])], restandardize)
    return out[~np.isnan(out)], len(blocks)


def iid_boot(d, restandardize=True, nboot=NBOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    d = d.reset_index(drop=True)
    n = len(d)
    out = np.full(nboot, np.nan)
    for b in range(nboot):
        out[b] = slope(d.loc[rng.integers(0, n, n)], restandardize)
    return out[~np.isnan(out)]


def summarize(name, arr):
    lo, hi = np.percentile(arr, [2.5, 97.5])
    return (f"{name:<34} CI [{lo:+.3f}, {hi:+.3f}]  width {hi-lo:.3f}  "
            f"sd {arr.std(ddof=1):.3f}  median {np.median(arr):+.3f}  n={arr.size}")


def main():
    for ds in ["afp_Afp2", "afp_Afp3", "diffocin"]:
        d = pd.read_csv(REPO / f"results/sitetable_primary_{ds}.csv")
        for p in PRED:
            d[p + "_z0"] = z(d[p])
        d["rate_z0"] = z(d["rate"])

        o = ols(d)
        print(f"\n=== {ds}  (n={o['n']}, R2={o['r2']:.3f}) ===")
        print(f"{'OLS':<34} CI [{o['ci'][0]:+.3f}, {o['ci'][1]:+.3f}]  "
              f"width {o['ci'][1]-o['ci'][0]:.3f}  se {o['se']:.3f}  "
              f"beta {o['beta']:+.3f}  p={o['p']:.4f}")

        a, nblk = block_boot(d, restandardize=True)
        print(summarize(f"A block, restandardized (as shipped)", a) + f"  [{nblk} blocks]")
        b, _ = block_boot(d, restandardize=False)
        print(summarize("B block, fixed scale", b))
        c = iid_boot(d, restandardize=True)
        print(summarize("C iid pairs, restandardized", c))
        e = iid_boot(d, restandardize=False)
        print(summarize("D iid pairs, fixed scale", e))

        print("  block-length sweep (published estimator):")
        for bl in (5, 10, 20, 40):
            s, nb = block_boot(d, restandardize=True, block=bl, nboot=2000)
            lo, hi = np.percentile(s, [2.5, 97.5])
            print(f"    block={bl:<3} {nb:>3} blocks  CI [{lo:+.3f}, {hi:+.3f}]  width {hi-lo:.3f}")


if __name__ == "__main__":
    sys.exit(main())
