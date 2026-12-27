#!/usr/bin/env python3
"""Reviewer 1 items 6, 7, 8 (and the leverage half of Reviewer 2 minor 2).

Item 6  regression and influence diagnostics on the primary models
        - leverage h_ii, Cook's distance, DFBETA for R
        - flags: h > 2k/n (k = 5 parameters), Cook's D > 4/n
        - cumulative removal of the 1, 2, 3, 5 most influential positions
          (by Cook's D, and separately by |DFBETA_R|)
        - leave-one-region-out: each of 5 contiguous sequence segments and each of
          6 domain-scale spatial clusters dropped in turn
        - Breusch-Pagan heteroscedasticity and Shapiro-Wilk on residuals
Item 7  limited nonlinearity, specified here before fitting:
        - natural cubic spline in R, 3 df (patsy cr), covariates linear
        - three-level R: fully persistent (R = 0), partial, fully remodeled (R = 1),
          which follows the observed point masses at 0 and 1
        compared with the linear model by nested F test and AIC.
Item 8  blocked cross-validation of incremental predictive value:
        reduced (RSA, WCN, GNM) vs full (+ R); also reduced (+ contact density)
        vs full. Folds: 5 contiguous sequence segments, and leave-one-cluster-out
        over the 6 domain-scale spatial clusters. Standardization is fitted on the
        training fold only and applied to the held-out fold.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import shapiro
from sklearn.cluster import AgglomerativeClustering
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.diagnostic import het_breuschpagan

import capture as cp
import fitlib as fl


def zdf(d, cols):
    out = d.copy()
    for c in cols:
        out[c] = fl.z(out[c])
    return out


def segments(d, k=5):
    return np.array_split(np.arange(len(d)), k)


def cv(d, folds, reduced, full):
    """Out-of-fold predictions; scaler fitted on the training rows only."""
    pred = {"reduced": np.full(len(d), np.nan), "full": np.full(len(d), np.nan)}
    for test in folds:
        train = np.setdiff1d(np.arange(len(d)), test)
        tr, te = d.iloc[train], d.iloc[test]
        mu, sd = tr.mean(numeric_only=True), tr.std(ddof=1, numeric_only=True)
        for name, cols in (("reduced", reduced), ("full", full)):
            Xtr = sm.add_constant(((tr[cols] - mu[cols]) / sd[cols]).to_numpy(), has_constant="add")
            Xte = sm.add_constant(((te[cols] - mu[cols]) / sd[cols]).to_numpy(), has_constant="add")
            ytr = ((tr.rate - mu["rate"]) / sd["rate"]).to_numpy()
            b = np.linalg.lstsq(Xtr, ytr, rcond=None)[0]
            pred[name][test] = Xte @ b * sd["rate"] + mu["rate"]
    y = d.rate.to_numpy()
    out = {}
    for name in ("reduced", "full"):
        sse = float(np.sum((y - pred[name]) ** 2))
        # held-out baseline: each fold predicted by its own training mean
        base = np.full(len(d), np.nan)
        for test in folds:
            base[test] = np.delete(y, test).mean()
        sst = float(np.sum((y - base) ** 2))
        out[name] = dict(mse=sse / len(y), pred_r2=1.0 - sse / sst)
    return out


def main():
    caps = cp.run_all()
    infl_rows, drop_rows, loro_rows, test_rows, nl_rows, cv_rows, flags = [], [], [], [], [], [], []
    for prot in fl.PROTEINS:
        d = pd.read_csv(fl.OUTDIR / f"sitetable_revision_{prot}.csv")
        d["n_mean"] = (d.n_ext + d.n_con) / 2.0
        d = d.sort_values("seqres_pos").reset_index(drop=True)
        o = fl.ols(d)
        m = o["model"]
        inf = m.get_influence()
        h = inf.hat_matrix_diag
        cook = inf.cooks_distance[0]
        dfb = inf.dfbetas[:, 1]       # column 1 = R (constant is column 0)
        n, k = len(d), m.df_model + 1
        hi_lev, hi_cook = h > 2 * k / n, cook > 4 / n
        for i in range(n):
            flags.append(dict(protein=prot, canon=int(d.canon[i]),
                              seqres_pos=int(d.seqres_pos[i]), aa=d.aa[i], R=float(d.R[i]),
                              rate=float(d.rate[i]), fitted=float(m.fittedvalues[i]),
                              resid=float(m.resid[i]), std_resid=float(inf.resid_studentized_internal[i]),
                              leverage=float(h[i]), cooks_d=float(cook[i]),
                              dfbeta_R=float(dfb[i]), high_leverage=bool(hi_lev[i]),
                              high_cook=bool(hi_cook[i])))
        infl_rows.append(dict(protein=prot, n=n, k=int(k), lev_threshold=2 * k / n,
                              n_high_leverage=int(hi_lev.sum()), cook_threshold=4 / n,
                              n_high_cook=int(hi_cook.sum()), max_cook=float(cook.max()),
                              max_abs_dfbeta_R=float(np.abs(dfb).max())))

        # cumulative removal of influential positions
        for crit, score in (("Cook's D", cook), ("|DFBETA_R|", np.abs(dfb))):
            order = np.argsort(-score)
            for kk in (1, 2, 3, 5):
                keep = np.setdiff1d(np.arange(n), order[:kk])
                dd = d.iloc[keep].reset_index(drop=True)
                oo, bb = fl.ols(dd), fl.block_ci(dd, nboot=2000)
                drop_rows.append(dict(protein=prot, criterion=crit, removed=kk,
                                      removed_positions=",".join(str(int(x)) for x in d.seqres_pos.iloc[order[:kk]]),
                                      beta=oo["beta"], p=oo["p"], ols_lo=oo["ci"][0],
                                      ols_hi=oo["ci"][1], boot_lo=bb["lo"], boot_hi=bb["hi"]))

        # leave one region out
        XYZ = np.array([cp.ca_by_canon(caps[prot].ref_e)[c] for c in d.canon])
        clus = AgglomerativeClustering(n_clusters=6, linkage="ward").fit_predict(XYZ)
        regions = [("sequence segment", i, seg) for i, seg in enumerate(segments(d))]
        regions += [("spatial cluster", g, np.flatnonzero(clus == g)) for g in range(6)]
        for kind, rid, idx in regions:
            dd = d.drop(index=idx).reset_index(drop=True)
            oo = fl.ols(dd)
            loro_rows.append(dict(protein=prot, region_type=kind, region=int(rid),
                                  n_removed=len(idx),
                                  span=f"{int(d.seqres_pos.iloc[idx].min())}-{int(d.seqres_pos.iloc[idx].max())}",
                                  beta=oo["beta"], p=oo["p"], ols_lo=oo["ci"][0],
                                  ols_hi=oo["ci"][1]))

        # residual tests
        bp = het_breuschpagan(m.resid, m.model.exog)
        test_rows.append(dict(protein=prot, breusch_pagan_p=float(bp[1]),
                              shapiro_p=float(shapiro(m.resid).pvalue)))

        # ---- item 7: nonlinearity ----
        dz = zdf(d, ["rsa", "wcn", "gnm", "rate"])
        dz["Rcat"] = pd.Categorical(np.where(d.R <= 1e-9, "persistent",
                                             np.where(d.R >= 1 - 1e-9, "full", "partial")),
                                    categories=["persistent", "partial", "full"])
        lin = smf.ols("rate ~ R + rsa + wcn + gnm", dz).fit()
        spl = smf.ols("rate ~ cr(R, df=3) + rsa + wcn + gnm", dz).fit()
        cat = smf.ols("rate ~ C(Rcat) + rsa + wcn + gnm", dz).fit()
        null = smf.ols("rate ~ rsa + wcn + gnm", dz).fit()
        a_spl = anova_lm(lin, spl)
        counts = dz.Rcat.value_counts().reindex(["persistent", "partial", "full"]).tolist()
        nl_rows.append(dict(
            protein=prot, n=n, n_persistent=counts[0], n_partial=counts[1], n_full=counts[2],
            aic_null=null.aic, aic_linear=lin.aic, aic_spline=spl.aic, aic_3level=cat.aic,
            F_spline_vs_linear=float(a_spl["F"].iloc[1]),
            p_spline_vs_linear=float(a_spl["Pr(>F)"].iloc[1]),
            p_spline_vs_null=float(anova_lm(null, spl)["Pr(>F)"].iloc[1]),
            p_3level_vs_null=float(anova_lm(null, cat)["Pr(>F)"].iloc[1]),
            beta_partial_vs_persistent=float(cat.params["C(Rcat)[T.partial]"]),
            beta_full_vs_persistent=float(cat.params["C(Rcat)[T.full]"]),
            p_full_vs_persistent=float(cat.pvalues["C(Rcat)[T.full]"])))

        # ---- item 8: blocked cross-validation ----
        fold_sets = {"5 contiguous sequence segments": segments(d),
                     "leave-one-spatial-cluster-out (6)": [np.flatnonzero(clus == g) for g in range(6)]}
        comparisons = {"monomer covariates": (fl.BASE, fl.PRED),
                       "monomer + contact density": (fl.BASE + ["n_mean"], fl.PRED + ["n_mean"])}
        for fname, folds in fold_sets.items():
            for cname, (red, full) in comparisons.items():
                r = cv(d, folds, red, full)
                cv_rows.append(dict(protein=prot, folds=fname, reduced_model=cname,
                                    mse_reduced=r["reduced"]["mse"], mse_full=r["full"]["mse"],
                                    pred_r2_reduced=r["reduced"]["pred_r2"],
                                    pred_r2_full=r["full"]["pred_r2"],
                                    delta_pred_r2=r["full"]["pred_r2"] - r["reduced"]["pred_r2"]))
        print(f"{prot} done", flush=True)

    out = fl.OUTDIR
    tabs = dict(r1_06_influence_summary=infl_rows, r1_06_influential_removal=drop_rows,
                r1_06_leave_one_region_out=loro_rows, r1_06_residual_tests=test_rows,
                r1_06_site_diagnostics=flags, r1_07_nonlinear=nl_rows, r1_08_blocked_cv=cv_rows)
    pd.set_option("display.width", 250)
    for name, rows in tabs.items():
        t = pd.DataFrame(rows)
        t.to_csv(out / f"{name}.csv", index=False)
        if name != "r1_06_site_diagnostics":
            print(f"\n== {name}")
            print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
