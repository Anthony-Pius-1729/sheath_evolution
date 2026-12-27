#!/usr/bin/env python3
"""Follow-up to a1_within_state.py (iv): the B-factor adjustment attenuates the
AFP coefficient. Characterise that before interpreting it.

  - extended-map and contracted-map B separately (the extended maps are the
    higher-resolution ones: 2.8 A AFP, 2.2 A diffocin)
  - B alone as a rate predictor, and R versus B in a head-to-head model
  - partial R^2 of R given B, and of B given R
  - VIFs with B in the model
  - correlation of B with the monomer GNM already in the model
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import a1_within_state as a1
import capture as cp
import fitlib as fl


def vif(d, pred):
    import statsmodels.api as sm
    out = {}
    for p in pred:
        others = [q for q in pred if q != p]
        X = sm.add_constant(pd.DataFrame({q: fl.z(d[q]) for q in others}, index=d.index))
        out[p] = 1.0 / (1.0 - sm.OLS(fl.z(d[p]), X).fit().rsquared)
    return out


def main():
    caps = cp.run_all()
    rows = []
    for prot in fl.PROTEINS:
        c = caps[prot]
        pe, pc = a1.PDB[prot]
        be = a1.residue_b(pe, c.ref_e.key.split("#")[0].split("~")[0])
        bc = a1.residue_b(pc, c.ref_c.key.split("#")[0].split("~")[0])
        inv_e, inv_c = cp.canon_to_resid(c.ref_e), cp.canon_to_resid(c.ref_c)
        d = fl.primary_table(prot).sort_values("seqres_pos").reset_index(drop=True)
        d["b_ext"] = d.canon.map(lambda k: be.get(inv_e.get(k), np.nan))
        d["b_con"] = d.canon.map(lambda k: bc.get(inv_c.get(k), np.nan))
        d = d.dropna(subset=["b_ext", "b_con"]).reset_index(drop=True)
        d["bfac"] = (fl.z(d.b_ext) + fl.z(d.b_con)) / 2.0

        for bname in ("bfac", "b_ext", "b_con"):
            full = fl.PRED + [bname]
            o_full = fl.ols(d, pred=full)                       # focus R
            o_b = fl.ols(d, pred=full, focus=bname)             # focus B, same model
            o_bonly = fl.ols(d, pred=fl.BASE + [bname], focus=bname)
            v = vif(d, full)
            bci = fl.block_ci(d, pred=full)
            rows.append(dict(
                protein=prot, b_measure=bname, n=len(d),
                rho_R_B=float(spearmanr(d.R, d[bname]).statistic),
                rho_B_gnm=float(spearmanr(d[bname], d.gnm).statistic),
                rho_B_rate=float(spearmanr(d[bname], d.rate).statistic),
                rho_R_rate=float(spearmanr(d.R, d.rate).statistic),
                beta_R_base=fl.ols(d)["beta"],
                beta_R_adjB=o_full["beta"], se_R_adjB=o_full["se"], p_R_adjB=o_full["p"],
                ols_lo=o_full["ci"][0], ols_hi=o_full["ci"][1],
                boot_lo=bci["lo"], boot_hi=bci["hi"],
                beta_B_adjR=o_b["beta"], p_B_adjR=o_b["p"],
                beta_B_withoutR=o_bonly["beta"], p_B_withoutR=o_bonly["p"],
                partial_r2_R_given_B=o_full["partial_r2"],
                partial_r2_B_given_R=o_b["partial_r2"],
                r2_base_plus_R=fl.ols(d)["r2"], r2_base_plus_B=o_bonly["r2"],
                r2_full=o_full["r2"], vif_R=v["R"], vif_B=v[bname]))
    t = pd.DataFrame(rows)
    t.to_csv(fl.OUTDIR / "r2m3_bfactor_detail.csv", index=False)
    pd.set_option("display.width", 250)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
