#!/usr/bin/env python3
"""Why the corrected bootstrap intervals can still be narrower than the OLS intervals.

Reviewer 1 item 9 asks for the difference between the OLS and bootstrap uncertainty.
With the standardization fixed (Note S1), the remaining difference is between the
classical OLS standard error, which assumes constant residual variance, and the
pairs bootstrap, which does not. This compares, for the planned and variable-site
models: classical OLS SE, heteroscedasticity-robust HC0/HC3 SEs, and an
independent-site pairs bootstrap with fixed scale. Read-only: re-reads the saved site
tables; writes results/rev_bootstrap_vs_robust_se.csv. Post hoc (added 2026-12-07).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import capture  # noqa: F401,E402  (adds reproducibility_check/ to the path)
import fitlib as fl  # noqa: E402

REPO = Path("/Users/anthony/Documents/sheath_evolution")
SETS = {
    ("afp_Afp2", "primary"): lambda: fl.primary_table("afp_Afp2"),
    ("afp_Afp3", "primary"): lambda: fl.primary_table("afp_Afp3"),
    ("diffocin", "primary"): lambda: fl.primary_table("diffocin"),
    ("afp_Afp2", "variable sites"): lambda: pd.read_csv(
        REPO / "results/sitetable_S3_afp_Afp2_variable_only_afp_Afp2.csv"),
    ("afp_Afp3", "variable sites"): lambda: pd.read_csv(
        REPO / "results/sitetable_S3_afp_Afp3_variable_only_afp_Afp3.csv"),
    ("diffocin", "variable sites"): lambda: pd.read_csv(
        REPO / "results/sitetable_S3_diffocin_variable_only_diffocin.csv"),
}


def main():
    rng = np.random.default_rng(fl.SEED)
    blocks = pd.read_csv(fl.OUTDIR / "r1_04_sequence_blocks.csv")
    rows = []
    for (prot, model), load in SETS.items():
        d = load().reset_index(drop=True)
        X = sm.add_constant(np.column_stack([np.asarray(fl.z(d[p])) for p in fl.PRED]))
        y = np.asarray(fl.z(d["rate"]))
        m = sm.OLS(y, X).fit()
        n = len(y)
        b = np.empty(fl.NBOOT)
        for i in range(fl.NBOOT):
            idx = rng.integers(0, n, n)
            b[i] = np.linalg.lstsq(X[idx], y[idx], rcond=None)[0][1]
        lo, hi = np.percentile(b, [2.5, 97.5])
        bm = "primary" if model == "primary" else "S3 variable-only"
        blk = blocks[(blocks.protein == prot) & (blocks.model == bm) & (blocks.block == fl.BLOCK)].iloc[0]
        rows.append(dict(
            protein=prot, model=model, n=n, beta_R=m.params[1],
            se_ols=m.bse[1], se_hc0=m.get_robustcov_results("HC0").bse[1],
            se_hc3=m.get_robustcov_results("HC3").bse[1],
            iid_boot_sd=b.std(ddof=1), iid_boot_lo=lo, iid_boot_hi=hi,
            width_ols=2 * 1.959964 * m.bse[1], width_iid_boot=hi - lo,
            width_block10_boot=blk.hi - blk.lo, nboot=fl.NBOOT, seed=fl.SEED))
    t = pd.DataFrame(rows)
    t.to_csv(fl.OUTDIR / "rev_bootstrap_vs_robust_se.csv", index=False)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
