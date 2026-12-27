#!/usr/bin/env python3
"""Same diagnostic on the variable-site (S3) models that both reviewers single out,
plus a first look at propagating Rate4Site posterior SDs (Reviewer 1 item 5).
Read-only with respect to the repository."""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from pathlib import Path

import boot_diag as bd

REPO = Path("/Users/anthony/Documents/sheath_evolution")
PRED = bd.PRED


def main():
    tables = {
        "S3 Afp2 variable-only": "sitetable_S3_afp_Afp2_variable_only_afp_Afp2.csv",
        "S3 Afp3 variable-only": "sitetable_S3_afp_Afp3_variable_only_afp_Afp3.csv",
        "S3 diffocin variable-only": "sitetable_S3_diffocin_variable_only_diffocin.csv",
    }
    for label, fn in tables.items():
        d = pd.read_csv(REPO / "results" / fn)
        for p in PRED:
            d[p + "_z0"] = bd.z(d[p])
        d["rate_z0"] = bd.z(d["rate"])
        o = bd.ols(d)
        print(f"\n=== {label}  (n={o['n']}, R2={o['r2']:.3f}) ===")
        print(f"{'OLS':<36} CI [{o['ci'][0]:+.3f}, {o['ci'][1]:+.3f}]  "
              f"width {o['ci'][1]-o['ci'][0]:.3f}  se {o['se']:.3f}  "
              f"beta {o['beta']:+.3f}  p={o['p']:.4f}")
        a, nblk = bd.block_boot(d, restandardize=True)
        print(bd.summarize("A block, restandardized (shipped)", a) + f"  [{nblk} blocks]")
        b, _ = bd.block_boot(d, restandardize=False)
        print(bd.summarize("B block, fixed scale", b))

    # ---- Reviewer 1 item 5: propagate Rate4Site posterior uncertainty ----
    print("\n=== rate-uncertainty propagation (primary models, 2000 draws) ===")
    rng = np.random.default_rng(7)
    for ds in ["afp_Afp2", "afp_Afp3", "diffocin"]:
        d = pd.read_csv(REPO / f"results/sitetable_primary_{ds}.csv")
        base = bd.ols(d)
        betas = np.empty(2000)
        Xz = sm.add_constant(d[PRED].apply(bd.z).to_numpy())
        for i in range(2000):
            draw = d["rate"].to_numpy() + rng.normal(0, d["rate_std"].to_numpy())
            y = (draw - draw.mean()) / draw.std(ddof=1)
            betas[i] = np.linalg.lstsq(Xz, y, rcond=None)[0][1]
        lo, hi = np.percentile(betas, [2.5, 97.5])
        # total interval: rate noise combined with sampling error, added in quadrature
        tot = float(np.hypot(betas.std(ddof=1), base["se"]))
        print(f"{ds:<10} point {base['beta']:+.3f}  OLS se {base['se']:.3f}  "
              f"rate-noise sd {betas.std(ddof=1):.3f}  draws CI [{lo:+.3f}, {hi:+.3f}]  "
              f"combined se {tot:.3f} -> CI "
              f"[{base['beta']-1.96*tot:+.3f}, {base['beta']+1.96*tot:+.3f}]")
        print(f"{'':10} median rate_std = {d.rate_std.median():.3f}, "
              f"rate range {d.rate.min():+.2f}..{d.rate.max():+.2f}")


if __name__ == "__main__":
    main()
