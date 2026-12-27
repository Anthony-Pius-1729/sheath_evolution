#!/usr/bin/env python3
"""Robustness of the intermolecular contact-number association (post hoc).

The revision reframes the paper around the finding of a3b_contact_density.py:
the remodeling coefficient is not separable from intermolecular contact number,
n_i = (|C_i^E| + |C_i^C|) / 2, the mean number of distinct intersubunit contacts
per state. Because contact number now carries the paper's main message, it gets
the same checks R_i received. All of this is post hoc and is logged as such in
FROZEN_ANALYSIS.md.

Model C:   z(rate) ~ z(n) + z(RSA) + z(WCN) + z(GNM)          (contact number)
Model CR:  z(rate) ~ z(n) + z(R) + z(RSA) + z(WCN) + z(GNM)   (both)

  1. primary fit: OLS and corrected (fixed-scale) sequence-block bootstrap CI,
     partial R^2, VIF; log(n) form; unadjusted Spearman
  2. joint model with R_i
  3. variable sites only
  4. Rate4Site posterior uncertainty (2000 draws)
  5. spatial: Moran's I of residuals, Ward-cluster bootstrap, spatial GLS
  6. extra covariates: B-factor, assembly burial, partner multiplicity
  7. influence: top-5 Cook's D removal, leave-one-segment/cluster-out
  8. contact definition: 5 cutoffs x 4 eligibility thresholds
  9. blocked CV: monomer covariates vs + contact number (scaler in-fold)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from sklearn.cluster import AgglomerativeClustering

import a4_spatial as a4
import a5_diagnostics as a5
import capture as cp
import fitlib as fl
import remodeling as rem

SEED = 20261207
C_PRED = ["n_mean"] + fl.BASE
CR_PRED = ["n_mean", "R"] + fl.BASE


def tab(d):
    d = d.copy()
    d["n_mean"] = (d.n_ext + d.n_con) / 2.0
    d["log_n_mean"] = np.log(d.n_mean)
    return d.sort_values("seqres_pos").reset_index(drop=True)


def vif(d, pred, col):
    X = np.column_stack([fl.z(d[p]) for p in pred if p != col])
    y = fl.z(d[col])
    r2 = sm.OLS(y, sm.add_constant(X)).fit().rsquared
    return 1.0 / (1.0 - r2)


def fit_row(d, pred, focus, **extra):
    o = fl.ols(d, pred=pred, focus=focus)
    b = fl.block_ci(d, pred=pred, focus=focus)
    return dict(**extra, n=o["n"], focus=focus, beta=o["beta"], se=o["se"], p=o["p"],
                ols_lo=o["ci"][0], ols_hi=o["ci"][1], boot_lo=b["lo"], boot_hi=b["hi"],
                boot_excl_zero=bool(b["lo"] > 0 or b["hi"] < 0),
                partial_r2=o["partial_r2"], r2=o["r2"])


def main():
    caps = cp.run_all()
    rng = np.random.default_rng(SEED)
    fits, spatial, influence, sweep, cvrows = [], [], [], [], []
    for prot in fl.PROTEINS:
        d = tab(pd.read_csv(fl.OUTDIR / f"sitetable_revision_{prot}.csv"))
        lab = fl.LABEL[prot]

        # 1-2. primary, log form, joint
        fits.append(fit_row(d, C_PRED, "n_mean", protein=prot, model="C: n + monomer",
                            vif_focus=vif(d, C_PRED, "n_mean"),
                            rho_unadj=float(spearmanr(d.n_mean, d.rate).statistic),
                            p_unadj=float(spearmanr(d.n_mean, d.rate).pvalue)))
        lp = ["log_n_mean"] + fl.BASE
        fits.append(fit_row(d, lp, "log_n_mean", protein=prot, model="C: log n + monomer",
                            vif_focus=vif(d, lp, "log_n_mean")))
        for focus in ("n_mean", "R"):
            fits.append(fit_row(d, CR_PRED, focus, protein=prot, model="CR: n + R + monomer",
                                vif_focus=vif(d, CR_PRED, focus)))
        fits.append(fit_row(d, ["n_mean"], "n_mean", protein=prot, model="n alone"))

        # 3. variable sites
        s3 = pd.read_csv(fl.REPO / "results" / f"sitetable_S3_{prot}_variable_only_{prot}.csv")
        dv = d[d.canon.isin(s3.canon)].reset_index(drop=True)
        fits.append(fit_row(dv, C_PRED, "n_mean", protein=prot, model="C: variable sites"))
        fits.append(fit_row(dv, CR_PRED, "R", protein=prot, model="CR: variable sites"))

        # 6. extra covariates
        for name, extra in (("+ B-factor", ["bfac"]), ("+ assembly burial", ["burial"]),
                            ("+ partner subunits", ["n_partners"]),
                            ("+ B-factor + burial + partners", ["bfac", "burial", "n_partners"])):
            fits.append(fit_row(d, C_PRED + extra, "n_mean", protein=prot,
                                model=f"C {name}"))

        # 4. rate uncertainty
        o = fl.ols(d, pred=C_PRED, focus="n_mean")
        Xz = sm.add_constant(np.column_stack([fl.z(d[c]) for c in C_PRED]))
        r = np.random.default_rng(7)
        betas = np.array([np.linalg.lstsq(Xz, fl.z(d.rate + r.normal(0, d.rate_std)),
                                          rcond=None)[0][1] for _ in range(2000)])
        tot = float(np.hypot(betas.std(ddof=1), o["se"]))
        fits.append(dict(protein=prot, model="C: + rate uncertainty", n=o["n"],
                         focus="n_mean", beta=o["beta"], se=tot,
                         ols_lo=o["beta"] - 1.96 * tot, ols_hi=o["beta"] + 1.96 * tot,
                         se_inflation=tot / o["se"] - 1.0))

        # 5. spatial
        c = caps[prot]
        ca = cp.ca_by_canon(c.ref_e)
        XYZ = np.array([ca[k] for k in d.canon])
        D = cdist(XYZ, XYZ)
        resid = o["model"].resid.to_numpy()
        I, p, EI = a4.moran(resid, a4.band_weights(D, 8.0), rng)
        I_n, p_n, _ = a4.moran(d.n_mean.to_numpy(), a4.band_weights(D, 8.0), rng)
        nblk = len(np.unique(fl.seq_blocks(d)))
        for label, k in (("= sequence blocks", nblk), ("1/2 blocks", max(nblk // 2, 4)),
                         ("1/4 blocks", max(nblk // 4, 4)), ("domain scale (6)", 6)):
            cl = AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(XYZ)
            s = fl.group_bootstrap(d, cl, pred=C_PRED, focus="n_mean")
            lo, hi = np.percentile(s, [2.5, 97.5])
            spatial.append(dict(protein=prot, analysis="cluster bootstrap", detail=label,
                                k=k, beta=o["beta"], lo=float(lo), hi=float(hi),
                                excl_zero=bool(hi < 0 or lo > 0)))
        g = a4.spatial_gls(d, D, pred=C_PRED)
        spatial.append(dict(protein=prot, analysis="spatial GLS",
                            detail=f"range {g['phi_A']:.0f} A, nugget {g['nugget']:.2f}",
                            beta=g["beta"], lo=g["lo"], hi=g["hi"],
                            excl_zero=bool(g["hi"] < 0 or g["lo"] > 0),
                            lr=g["lr_vs_independence"]))
        gR = a4.spatial_gls(d, D, pred=CR_PRED)
        spatial.append(dict(protein=prot, analysis="spatial GLS, joint with R",
                            detail=f"range {gR['phi_A']:.0f} A", beta=gR["beta"],
                            lo=gR["lo"], hi=gR["hi"], excl_zero=bool(gR["hi"] < 0 or gR["lo"] > 0)))
        spatial.append(dict(protein=prot, analysis="Moran I residuals (8 A)", detail="",
                            beta=np.nan, moran_I=I, moran_p=p))
        spatial.append(dict(protein=prot, analysis="Moran I contact number (8 A)", detail="",
                            beta=np.nan, moran_I=I_n, moran_p=p_n))

        # 7. influence
        infl = o["model"].get_influence()
        cook = infl.cooks_distance[0]
        drop = np.argsort(cook)[::-1][:5]
        o5 = fl.ols(d.drop(index=drop).reset_index(drop=True), pred=C_PRED, focus="n_mean")
        influence.append(dict(protein=prot, test="drop top-5 Cook's D", beta=o5["beta"], p=o5["p"]))
        for name, groups in (("segment", np.concatenate([np.full(len(s_), i) for i, s_ in
                                                         enumerate(a5.segments(d))])),
                             ("cluster", AgglomerativeClustering(n_clusters=6, linkage="ward")
                              .fit_predict(XYZ))):
            for gid in np.unique(groups):
                dd = d[groups != gid].reset_index(drop=True)
                oo = fl.ols(dd, pred=C_PRED, focus="n_mean")
                influence.append(dict(protein=prot, test=f"leave one {name} out", group=int(gid),
                                      n=oo["n"], beta=oo["beta"], p=oo["p"]))

        # 9. blocked CV
        for fname, folds in (("5 contiguous sequence segments", a5.segments(d)),
                             ("leave-one-spatial-cluster-out (6)",
                              [np.flatnonzero(groups == g_) for g_ in np.unique(groups)])):
            res = a5.cv(d, folds, fl.BASE, C_PRED)
            cvrows.append(dict(protein=prot, folds=fname,
                               pred_r2_monomer=res["reduced"]["pred_r2"],
                               pred_r2_plus_n=res["full"]["pred_r2"],
                               delta=res["full"]["pred_r2"] - res["reduced"]["pred_r2"]))

        # 8. contact definition sweep
        covs = c.df.set_index("canon")[["rsa", "wcn", "gnm", "seqres_pos"]]
        for cut in rem.SWEEP_CUTOFFS:
            for mu in rem.SWEEP_MIN_UNION:
                rr = pd.DataFrame(rem.remodeling_index(c.sets_e, c.sets_c, cutoff=cut,
                                                       min_union=mu))
                rr = rr[rr.in_domain].set_index("canon")[["R", "n_ext", "n_con"]]
                dd = tab(fl.site_table(prot, rr.join(covs, how="left").reset_index()))
                oc = fl.ols(dd, pred=C_PRED, focus="n_mean")
                bc = fl.block_ci(dd, pred=C_PRED, focus="n_mean", nboot=2000)
                sweep.append(dict(protein=prot, cutoff_A=cut, min_union=mu, n=oc["n"],
                                  beta_n=oc["beta"], p=oc["p"], boot_lo=bc["lo"],
                                  boot_hi=bc["hi"], boot_excl_zero=bool(bc["hi"] < 0)))
        print(f"{lab} done", flush=True)

    out = fl.OUTDIR
    F, S, I_, W, V = (pd.DataFrame(x) for x in (fits, spatial, influence, sweep, cvrows))
    F.to_csv(out / "rev_contact_number_fits.csv", index=False)
    S.to_csv(out / "rev_contact_number_spatial.csv", index=False)
    I_.to_csv(out / "rev_contact_number_influence.csv", index=False)
    W.to_csv(out / "rev_contact_number_definition_sweep.csv", index=False)
    V.to_csv(out / "rev_contact_number_blocked_cv.csv", index=False)
    pd.set_option("display.width", 260)
    pd.set_option("display.max_columns", 30)
    print(F.round(3).to_string(index=False))
    print(S.round(3).to_string(index=False))
    print(I_.groupby(["protein", "test"]).agg(bmin=("beta", "min"), bmax=("beta", "max"),
                                              pmax=("p", "max")).round(3).to_string())
    print(W.groupby("protein").agg(defs=("n", "size"), neg=("beta_n", lambda s: int((s < 0).sum())),
                                   excl=("boot_excl_zero", "sum"), bmin=("beta_n", "min"),
                                   bmax=("beta_n", "max")).to_string())
    print(V.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
