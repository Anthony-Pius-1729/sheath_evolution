#!/usr/bin/env python3
"""Completes Reviewer 1 item 9, which asks specifically about the Afp3
variable-site bootstrap: (a) the distribution of bootstrap slope estimates,
(b) interval stability under alternative block definitions, (c) the OLS-vs-
bootstrap explanation (covered in BOOTSTRAP_DIAGNOSIS.md).

Read-only with respect to results/. Writes slope draws and a sweep table into
this folder only.
"""
import numpy as np
import pandas as pd
from pathlib import Path

import boot_diag as bd

REPO = Path("/Users/anthony/Documents/sheath_evolution")
HERE = Path(__file__).resolve().parent
PRED = bd.PRED

TABLES = {
    "S3_afp_Afp3_variable_only": "sitetable_S3_afp_Afp3_variable_only_afp_Afp3.csv",
    "S3_afp_Afp2_variable_only": "sitetable_S3_afp_Afp2_variable_only_afp_Afp2.csv",
    "S3_diffocin_variable_only": "sitetable_S3_diffocin_variable_only_diffocin.csv",
}
BLOCKS = (5, 10, 15, 20, 30, 40)


def main():
    rows = []
    draws = {}
    for label, fn in TABLES.items():
        d = pd.read_csv(REPO / "results" / fn)
        for p in PRED:
            d[p + "_z0"] = bd.z(d[p])
        d["rate_z0"] = bd.z(d["rate"])
        o = bd.ols(d)
        print(f"\n=== {label}  (n={o['n']}) ===")
        print(f"OLS  beta {o['beta']:+.3f}  se {o['se']:.3f}  "
              f"CI [{o['ci'][0]:+.3f}, {o['ci'][1]:+.3f}]  p={o['p']:.4f}")
        for blk in BLOCKS:
            for restd, tag in ((True, "as submitted"), (False, "fixed scale")):
                s, nb = bd.block_boot(d, restandardize=restd, block=blk)
                lo, hi = np.percentile(s, [2.5, 97.5])
                rows.append(dict(model=label, n=o["n"], block=blk, n_blocks=nb,
                                 estimator=tag, lo=lo, hi=hi, width=hi - lo,
                                 sd=s.std(ddof=1), median=float(np.median(s)),
                                 excludes_zero=bool(lo > 0 or hi < 0)))
                print(f"  block={blk:<3} {nb:>3} blocks  {tag:<12} "
                      f"CI [{lo:+.3f}, {hi:+.3f}]  width {hi-lo:.3f}  "
                      f"{'excludes 0' if (lo > 0 or hi < 0) else 'includes 0'}")
                if blk == 10:
                    draws[f"{label}__{tag.replace(' ', '_')}"] = s

    sweep = pd.DataFrame(rows)
    sweep.to_csv(HERE / "r1_item09_block_sweep.csv", index=False)

    n = max(len(v) for v in draws.values())
    pd.DataFrame({k: np.pad(v, (0, n - len(v)), constant_values=np.nan)
                  for k, v in draws.items()}).to_csv(
        HERE / "r1_item09_slope_draws_block10.csv", index=False)

    print("\nwrote r1_item09_block_sweep.csv and r1_item09_slope_draws_block10.csv")
    print("\n--- stability summary (fixed-scale estimator) ---")
    fx = sweep[sweep.estimator == "fixed scale"]
    for m, g in fx.groupby("model"):
        print(f"{m:<28} width {g.width.min():.3f}-{g.width.max():.3f}  "
              f"excludes zero in {int(g.excludes_zero.sum())}/{len(g)} block sizes")


if __name__ == "__main__":
    main()
