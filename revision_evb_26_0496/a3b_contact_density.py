#!/usr/bin/env python3
"""Follow-up to a3_covariates.py: adjusting for intermolecular contact density
(mean contacts per state, n_mean = (|C_E| + |C_C|)/2) removes the AFP remodeling
coefficient. Before interpreting that, check it is not an artefact of one
specification:

  A. functional form: n_mean, log(n_mean), extended and contracted counts
     separately, and a 3-df natural spline in n_mean
  B. stratification: R-rate association within tertiles of n_mean (no
     parametric adjustment at all)
  C. contact definition: the adjustment repeated on all 20 cutoff x eligibility
     definitions of R1-01, with n_mean recomputed at each cutoff
  D. how much of R_i is predictable from n_mean alone (R^2), i.e. how much
     independent variation in R_i is left to relate to rate
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import spearmanr

import capture as cp
import fitlib as fl
import remodeling as rem


def tab(d):
    d = d.copy()
    d["n_mean"] = (d.n_ext + d.n_con) / 2.0
    d["log_n_mean"] = np.log(d.n_mean)
    return d.sort_values("seqres_pos").reset_index(drop=True)


def spline_fit(d):
    dd = d.copy()
    for c in ["R", "rsa", "wcn", "gnm", "rate"]:
        dd[c] = fl.z(dd[c])
    m1 = smf.ols("rate ~ R + rsa + wcn + gnm + cr(n_mean, df=3)", dd).fit()
    m0 = smf.ols("rate ~ rsa + wcn + gnm + cr(n_mean, df=3)", dd).fit()
    ci = m1.conf_int().loc["R"]
    return dict(beta=float(m1.params["R"]), p=float(m1.pvalues["R"]),
                ols_lo=float(ci[0]), ols_hi=float(ci[1]),
                partial_r2=float((m0.ssr - m1.ssr) / m0.ssr))


def main():
    rowsA, rowsB, rowsC, rowsD = [], [], [], []
    caps = cp.run_all()
    for prot in fl.PROTEINS:
        d = tab(pd.read_csv(fl.OUTDIR / f"sitetable_revision_{prot}.csv"))

        # ---- A. functional form ----
        specs = {"archived": fl.PRED,
                 "+ n_mean": fl.PRED + ["n_mean"],
                 "+ log n_mean": fl.PRED + ["log_n_mean"],
                 "+ n_ext + n_con": fl.PRED + ["n_ext", "n_con"]}
        for name, pred in specs.items():
            o, b = fl.ols(d, pred=pred), fl.block_ci(d, pred=pred)
            rowsA.append(dict(protein=prot, model=name, n=o["n"], beta_R=o["beta"],
                              p=o["p"], ols_lo=o["ci"][0], ols_hi=o["ci"][1],
                              boot_lo=b["lo"], boot_hi=b["hi"],
                              partial_r2_R=o["partial_r2"], r2=o["r2"]))
        s = spline_fit(d)
        rowsA.append(dict(protein=prot, model="+ spline(n_mean, 3 df)", n=len(d),
                          beta_R=s["beta"], p=s["p"], ols_lo=s["ols_lo"],
                          ols_hi=s["ols_hi"], boot_lo=np.nan, boot_hi=np.nan,
                          partial_r2_R=s["partial_r2"], r2=np.nan))

        # ---- B. stratification by n_mean tertile ----
        d["tertile"] = pd.qcut(d.n_mean.rank(method="first"), 3, labels=["low", "mid", "high"])
        for t, g in d.groupby("tertile", observed=True):
            rho = spearmanr(g.R, g.rate)
            rowsB.append(dict(protein=prot, tertile=str(t), n=len(g),
                              n_mean_range=f"{g.n_mean.min():.1f}-{g.n_mean.max():.1f}",
                              mean_R=float(g.R.mean()), mean_rate=float(g.rate.mean()),
                              rho_R_rate=float(rho.statistic), p=float(rho.pvalue)))

        # ---- D. how much of R is explained by n_mean ----
        X = sm.add_constant(np.column_stack([d.n_mean, d.log_n_mean]))
        rowsD.append(dict(protein=prot,
                          rho_R_nmean=float(spearmanr(d.R, d.n_mean).statistic),
                          r2_R_on_nmean_lognmean=float(sm.OLS(d.R, X).fit().rsquared),
                          rho_rate_nmean=float(spearmanr(d.rate, d.n_mean).statistic)))

        # ---- C. across the 20 contact definitions ----
        c = caps[prot]
        covs = c.df.set_index("canon")[["rsa", "wcn", "gnm", "seqres_pos"]]
        for cut in rem.SWEEP_CUTOFFS:
            for mu in rem.SWEEP_MIN_UNION:
                r = pd.DataFrame(rem.remodeling_index(c.sets_e, c.sets_c, cutoff=cut,
                                                      min_union=mu))
                r = r[r.in_domain].set_index("canon")[["R", "n_ext", "n_con"]]
                st = r.join(covs, how="left").reset_index()
                dd = tab(fl.site_table(prot, st))
                o0 = fl.ols(dd)
                o1 = fl.ols(dd, pred=fl.PRED + ["n_mean"])
                b1 = fl.block_ci(dd, pred=fl.PRED + ["n_mean"], nboot=2000)
                ob = fl.ols(dd, pred=fl.PRED + ["n_mean"], focus="n_mean")
                rowsC.append(dict(protein=prot, cutoff_A=cut, min_union=mu, n=o0["n"],
                                  beta_R=o0["beta"], beta_R_adj_nmean=o1["beta"],
                                  p_adj=o1["p"], boot_lo=b1["lo"], boot_hi=b1["hi"],
                                  beta_nmean=ob["beta"], p_nmean=ob["p"]))
        print(f"{prot} done", flush=True)

    out = fl.OUTDIR
    A, B, C, D = (pd.DataFrame(x) for x in (rowsA, rowsB, rowsC, rowsD))
    A.to_csv(out / "r1_03_contact_density_forms.csv", index=False)
    B.to_csv(out / "r1_03_contact_density_strata.csv", index=False)
    C.to_csv(out / "r1_03_contact_density_by_definition.csv", index=False)
    D.to_csv(out / "r1_03_contact_density_R_explained.csv", index=False)
    pd.set_option("display.width", 250)
    print(A.round(3).to_string(index=False))
    print(B.round(3).to_string(index=False))
    print(D.round(3).to_string(index=False))
    print(C.groupby("protein").agg(
        defs=("n", "size"), beta_R_unadj_min=("beta_R", "min"),
        beta_R_unadj_max=("beta_R", "max"),
        beta_R_adj_min=("beta_R_adj_nmean", "min"),
        beta_R_adj_max=("beta_R_adj_nmean", "max"),
        adj_boot_excl_zero=("boot_lo", lambda s: int((s > 0).sum())),
        nmean_p_lt_05=("p_nmean", lambda s: int((s < 0.05).sum()))).round(3).to_string())


if __name__ == "__main__":
    main()
