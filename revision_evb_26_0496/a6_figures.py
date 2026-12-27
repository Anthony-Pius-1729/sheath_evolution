#!/usr/bin/env python3
"""Figures for the revision. Style is imported from the archived make_figures.py so
the revised panels match the submitted ones. Nothing is written into figures/ or
word/; outputs go to revision_evb_26_0496/figures/.

  Figure3_revised   added-variable plots; high-leverage sites flagged and
                    labelled (R2 minor 2); intervals from the corrected bootstrap
  FigureS6          Afp3 variable-site bootstrap: slope distributions under both
                    estimators, and interval stability across block lengths (R1-09)
  FigureS7          remodeling and evolutionary rate mapped onto the AFP reference
                    subunits (R1-10); PDB files with R_i / rate in the B-factor
                    column are written alongside for any molecular viewer
  FigureS8          residual and influence diagnostics (R1-06)
  FigureS9          robustness summary: beta_R across every revision analysis

Also writes results/r1_05_rate_uncertainty.csv, the canonical table for R1-05.
"""
from __future__ import annotations

import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from Bio.PDB import PDBIO
from matplotlib.lines import Line2D

import a3_covariates as a3
import capture as cp
import fitlib as fl

sys.path.insert(0, str(fl.REPO))
import make_figures as mf  # noqa: E402

FIG = fl.HERE / "figures"
FIG.mkdir(exist_ok=True)
NAMES = {"afp_Afp2": "AFP Afp2", "afp_Afp3": "AFP Afp3", "diffocin": "Diffocin"}
COLS = {"afp_Afp2": mf.ORANGE, "afp_Afp3": mf.ORANGE_L, "diffocin": mf.BLUE}
MM = mf.MM


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{stem}.{ext}")
    mf.check(fig, stem)
    plt.close(fig)


# ------------------------------------------------------------------ R1-05 table
def rate_uncertainty():
    rng = np.random.default_rng(7)
    rows = []
    for p in fl.PROTEINS:
        d = fl.primary_table(p)
        base = fl.ols(d)
        Xz = sm.add_constant(np.column_stack([fl.z(d[c]) for c in fl.PRED]))
        betas = np.empty(2000)
        for i in range(2000):
            draw = d.rate.to_numpy() + rng.normal(0, d.rate_std.to_numpy())
            betas[i] = np.linalg.lstsq(Xz, fl.z(draw), rcond=None)[0][1]
        tot = float(np.hypot(betas.std(ddof=1), base["se"]))
        rows.append(dict(protein=p, beta=base["beta"], ols_se=base["se"],
                         rate_noise_sd=float(betas.std(ddof=1)), combined_se=tot,
                         lo=base["beta"] - 1.96 * tot, hi=base["beta"] + 1.96 * tot,
                         se_inflation=tot / base["se"] - 1.0,
                         median_rate_std=float(d.rate_std.median())))
    t = pd.DataFrame(rows)
    t.to_csv(fl.OUTDIR / "r1_05_rate_uncertainty.csv", index=False)
    return t


# ------------------------------------------------------------------ Figure 3
def figure3():
    pr = pd.read_csv(fl.REPO / "results/partial_residuals.csv")
    diag = pd.read_csv(fl.OUTDIR / "r1_06_site_diagnostics.csv")
    fig, axs = plt.subplots(1, 3, figsize=(mf.W2, 96 * MM), sharex=True, sharey=True)
    fig.subplots_adjust(left=.10, right=.98, bottom=.27, top=.70, wspace=.15)
    for letter, ax, k in zip("abc", axs, fl.PROTEINS):
        dd = pr[pr.protein == k].merge(diag[diag.protein == k][["seqres_pos", "leverage",
                                                                "high_leverage", "high_cook"]],
                                       on="seqres_pos", validate="one_to_one")
        prim = fl.primary_table(k)
        o, b = fl.ols(prim), fl.block_ci(prim)
        x, y = dd.resid_R.to_numpy(), dd.resid_rate.to_numpy()
        assert np.isclose(x @ y / (x @ x), o["beta"], rtol=1e-8)
        col = COLS[k]
        ax.axhline(0, color="#ddd", lw=.7)
        ax.axvline(0, color="#ddd", lw=.7)
        ax.scatter(x, y, s=15, facecolor=col, edgecolor="white", linewidth=.4, alpha=.8, zorder=3)
        hl = dd.high_leverage.to_numpy()
        ax.scatter(x[hl], y[hl], s=46, facecolor="none", edgecolor="#222", linewidth=.8, zorder=4)
        for xi, yi, pos in zip(x[hl], y[hl], dd.seqres_pos[hl]):
            ax.annotate(str(int(pos)), (xi, yi), xytext=(4, 3), textcoords="offset points",
                        fontsize=6, color="#222", zorder=5)
        xs = np.linspace(x.min(), x.max(), 100)
        ax.plot(xs, o["beta"] * xs, color=col, lw=1.8, zorder=4)
        ax.set_title(f"{letter}  {NAMES[k]}", fontsize=mf.BASE, fontweight="bold", pad=53)
        ax.text(0, 1.05, f"$\\beta_R$ = {o['beta']:+.3f}\nPartial $R^2$ = {o['partial_r2']:.3f}\n"
                         f"95% CI [{b['lo']:+.3f}, {b['hi']:+.3f}]",
                transform=ax.transAxes, fontsize=mf.TICK, va="bottom", linespacing=1.5)
        ax.text(.04, .95, f"n = {o['n']} sites\n{int(hl.sum())} high leverage",
                transform=ax.transAxes, va="top", fontsize=mf.TICK, color=mf.GREY,
                linespacing=1.4)
        ax.set_xlim(-2.6, 2.6)
        ax.set_ylim(-2.0, 4.5)
    axs[0].set_ylabel("Residualized evolutionary rate")
    fig.supxlabel("Residualized contact remodeling", y=.15, fontsize=mf.BASE)
    fig.text(.10, .02,
             "Axes adjusted for monomer RSA, WCN and GNM averaged across states. Circled: leverage "
             "h > 2k/n (k = 5),\nlabelled with reference-sequence position. Intervals: bootstrap over "
             "ten-position sequence windows,\nstandardization fixed at the original sample.",
             fontsize=mf.TICK, color=mf.GREY, linespacing=1.5)
    save(fig, "Figure3_revised")


# ------------------------------------------------------------------ Figure S6
def figure_s6():
    dr = pd.read_csv(fl.HERE / "r1_item09_slope_draws_block10.csv")
    sw = pd.read_csv(fl.HERE / "r1_item09_block_sweep.csv")
    prim = pd.read_csv(fl.REPO / "results/sitetable_S3_afp_Afp3_variable_only_afp_Afp3.csv")
    o = fl.ols(prim)
    fig, axs = plt.subplots(1, 2, figsize=(mf.W2, 82 * MM))
    fig.subplots_adjust(left=.08, right=.98, bottom=.30, top=.84, wspace=.32)
    ax = axs[0]
    bins = np.linspace(-0.3, 1.0, 66)
    for col, lab, c in (("S3_afp_Afp3_variable_only__as_submitted", "As submitted (re-standardized)", mf.GREY),
                        ("S3_afp_Afp3_variable_only__fixed_scale", "Corrected (fixed scale)", mf.ORANGE_L)):
        v = dr[col].dropna().to_numpy()
        ax.hist(v, bins=bins, density=True, histtype="stepfilled", alpha=.35, color=c, label=lab)
        ax.hist(v, bins=bins, density=True, histtype="step", color=c, lw=1.0)
    xs = np.linspace(-0.3, 1.0, 300)
    ax.plot(xs, np.exp(-0.5 * ((xs - o["beta"]) / o["se"]) ** 2) / (o["se"] * np.sqrt(2 * np.pi)),
            color="#222", lw=1.0, ls="--", label="OLS sampling distribution")
    ax.axvline(0, color="#bbb", lw=.7)
    ax.set_xlabel("Bootstrap slope on $R_i$ (Afp3 variable sites, n = 64)")
    ax.set_ylabel("Density")
    ax.set_title("a  Slope distributions, ten-position blocks", fontsize=mf.SMALL)
    ax.legend(frameon=False, fontsize=mf.TICK, loc="upper center", bbox_to_anchor=(.5, -.28), ncol=1)
    ax = axs[1]
    g = sw[sw.model == "S3_afp_Afp3_variable_only"]
    for est, c, off in (("as submitted", mf.GREY, -0.8), ("fixed scale", mf.ORANGE_L, 0.8)):
        gg = g[g.estimator == est]
        ax.errorbar(gg.block + off, (gg.lo + gg.hi) / 2, yerr=(gg.hi - gg.lo) / 2, fmt="none",
                    ecolor=c, elinewidth=1.6, capsize=0, label=est)
    ax.axhspan(o["ci"][0], o["ci"][1], color="#222", alpha=.07, lw=0, label="OLS 95% CI")
    ax.axhline(0, color="#bbb", lw=.7)
    ax.set_xticks([5, 10, 15, 20, 30, 40])
    ax.set_xlabel("Block length (reference positions)")
    ax.set_ylabel("95% bootstrap interval")
    ax.set_title("b  Interval stability across block definitions", fontsize=mf.SMALL)
    ax.legend(frameon=False, fontsize=mf.TICK, loc="upper center", bbox_to_anchor=(.5, -.28), ncol=3)
    save(fig, "FigureS6")


# ------------------------------------------------------------------ Figure S7 + PDBs
def figure_s7(caps):
    fig, axs = plt.subplots(2, 2, figsize=(mf.W2, 150 * MM))
    fig.subplots_adjust(left=.03, right=.90, bottom=.08, top=.92, wspace=.05, hspace=.22)
    cmapR, cmapr = plt.get_cmap("viridis"), plt.get_cmap("magma")
    for row, k in enumerate(["afp_Afp2", "afp_Afp3"]):
        c = caps[k]
        d = pd.read_csv(fl.OUTDIR / f"sitetable_revision_{k}.csv")
        ca = c.ref_e.ca
        ctr = ca.mean(0)
        U = np.linalg.svd(ca - ctr, full_matrices=False)[2]
        P = (ca - ctr) @ U.T
        canon_idx = {cn: i for i, cn in enumerate(c.ref_e.canon) if cn is not None}
        idx = np.array([canon_idx[cn] for cn in d.canon])
        depth = P[idx, 2]
        order = np.argsort(depth)
        for col, (var, cmap, lab) in enumerate((("R", cmapR, "$R_i$"),
                                                ("rate", cmapr, "Rate4Site score"))):
            ax = axs[row, col]
            ax.plot(P[:, 0], P[:, 1], color="#c8c8c8", lw=.6, zorder=1)
            v = d[var].to_numpy()
            vmin, vmax = (0, 1) if var == "R" else (np.percentile(v, 2), np.percentile(v, 98))
            sc = ax.scatter(P[idx[order], 0], P[idx[order], 1], c=v[order], cmap=cmap,
                            vmin=vmin, vmax=vmax, s=10 + 14 * (depth[order] - depth.min()) /
                            np.ptp(depth), edgecolor="#333", linewidth=.25, zorder=3)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            ax.set_title(f"{'abcd'[2 * row + col]}  {NAMES[k]}: {lab}", fontsize=mf.SMALL)
            cb = fig.colorbar(sc, ax=ax, fraction=.04, pad=.01)
            cb.ax.tick_params(labelsize=mf.TICK)
        # PDB files: reference subunit, extended state
        st, rid, _ = a3.build_complex(a3.sq.load(a3.SYS_PDB[c.system][0])[0], [c.ref_e], c.ref_e)
        chain = st[0][rid]
        chain.id = "A"                     # PDB format allows one-character chain IDs
        inv = cp.canon_to_resid(c.ref_e)
        for var in ("R", "rate"):
            m = {inv[cn]: val for cn, val in zip(d.canon, d[var])}
            for res in chain:
                val = m.get(res.get_id()[1], -1.0 if var == "R" else -9.99)
                for a in res:
                    a.set_bfactor(float(val))
            io = PDBIO()
            io.set_structure(st)
            io.save(str(FIG / f"{k}_6RBN_reference_{var}_in_Bfactor.pdb"))
    fig.text(.03, .02, "C-alpha trace of the extended-state reference subunit (6RBN), projected on its "
             "first two principal axes; marker size\nencodes depth. Coloured: fitted sites. PDB files "
             "with these values in the B-factor column are provided (non-fitted residues: -1).",
             fontsize=mf.TICK, color=mf.GREY, linespacing=1.5)
    save(fig, "FigureS7")


# ------------------------------------------------------------------ Figure S8
def figure_s8():
    diag = pd.read_csv(fl.OUTDIR / "r1_06_site_diagnostics.csv")
    from scipy.stats import probplot
    fig, axs = plt.subplots(3, 3, figsize=(mf.W2, 160 * MM))
    fig.subplots_adjust(left=.09, right=.98, bottom=.10, top=.95, wspace=.32, hspace=.55)
    for r, k in enumerate(fl.PROTEINS):
        g = diag[diag.protein == k]
        col = COLS[k]
        n = len(g)
        ax = axs[r, 0]
        ax.scatter(g.fitted, g.resid, s=8, color=col, alpha=.8)
        ax.axhline(0, color="#bbb", lw=.7)
        ax.set_xlabel("Fitted (SD units)", fontsize=mf.TICK)
        ax.set_ylabel("Residual", fontsize=mf.TICK)
        ax.set_title(f"{NAMES[k]}: residual vs fitted", fontsize=mf.SMALL)
        ax = axs[r, 1]
        (osm, osr), (sl, ic, _) = probplot(g.std_resid, dist="norm")
        ax.scatter(osm, osr, s=8, color=col, alpha=.8)
        ax.plot(osm, sl * osm + ic, color="#222", lw=.8)
        ax.set_xlabel("Normal quantile", fontsize=mf.TICK)
        ax.set_ylabel("Std. residual", fontsize=mf.TICK)
        ax.set_title("normal Q-Q", fontsize=mf.SMALL)
        ax = axs[r, 2]
        ax.scatter(g.leverage, g.std_resid, s=8 + 400 * g.cooks_d, color=col, alpha=.7,
                   edgecolor="#333", linewidth=.2)
        ax.axvline(2 * 5 / n, color="#999", lw=.7, ls="--")
        top = g.nlargest(3, "cooks_d")
        for _, t in top.iterrows():
            ax.annotate(str(int(t.seqres_pos)), (t.leverage, t.std_resid), xytext=(3, 2),
                        textcoords="offset points", fontsize=6)
        ax.set_xlabel("Leverage", fontsize=mf.TICK)
        ax.set_ylabel("Std. residual", fontsize=mf.TICK)
        ax.set_title("influence (size = Cook's D)", fontsize=mf.SMALL)
    fig.text(.09, .02, "Dashed line: leverage threshold 2k/n. Labelled: the three largest Cook's "
             "distances (reference-sequence position).", fontsize=mf.TICK, color=mf.GREY)
    save(fig, "FigureS8")


# ------------------------------------------------------------------ Figure S9
def robustness_table(ru):
    R = fl.OUTDIR
    rows = []

    def add(p, group, label, beta, lo, hi, kind="interval"):
        rows.append(dict(protein=p, group=group, analysis=label, beta=beta, lo=lo, hi=hi, kind=kind))

    sweep = pd.read_csv(R / "r1_01_definition_sweep.csv")
    avg = pd.read_csv(R / "r2m3_reference_averaged.csv")
    pert = pd.read_csv(R / "r2m3_perturbation.csv")
    covm = pd.read_csv(R / "r1_02_03_covariate_models.csv")
    dens = pd.read_csv(R / "r1_03_contact_density_forms.csv")
    clus = pd.read_csv(R / "r1_04_r2m2_cluster_bootstrap.csv")
    gls = pd.read_csv(R / "r1_04_r2m2_spatial_gls.csv")
    for p in fl.PROTEINS:
        prim = fl.primary_table(p)
        o, b = fl.ols(prim), fl.block_ci(prim)
        add(p, "Primary model", "OLS", o["beta"], *o["ci"])
        add(p, "Primary model", "Block bootstrap, corrected", o["beta"], b["lo"], b["hi"])
        r = ru[ru.protein == p].iloc[0]
        add(p, "Primary model", "+ Rate4Site uncertainty", r.beta, r.lo, r.hi)
        s = sweep[(sweep.protein == p) & ~sweep.lattice_stripped]
        add(p, "Measurement", "20 contact definitions (range of beta)", float(s.beta.median()),
            float(s.beta.min()), float(s.beta.max()), kind="range")
        a = avg[(avg.protein == p) & (avg.scope == "equivalent")].iloc[0]
        add(p, "Measurement", "Reference-averaged $R_i$", a.beta_Ravg, a.boot_lo, a.boot_hi)
        q = pert[(pert.protein == p) & (pert.sigma_rms_A == 0.5)].iloc[0]
        add(p, "Measurement", "Coordinate noise 0.5 A (spread of beta)", q.beta_R_median,
            q.beta_R_q025, q.beta_R_q975, kind="range")
        for name, lab in (("extended-state monomer", "Extended-state covariates"),
                          ("contracted-state monomer", "Contracted-state covariates"),
                          ("+ assembly burial", "+ assembly burial"),
                          ("+ B-factor", "+ B-factor")):
            m = covm[(covm.protein == p) & (covm.model == name)].iloc[0]
            add(p, "Adjustment", lab, m.beta_R, m.boot_lo, m.boot_hi)
        m = dens[(dens.protein == p) & (dens.model == "+ n_mean")].iloc[0]
        add(p, "Adjustment", "+ contact number $N_i$", m.beta_R, m.boot_lo, m.boot_hi)
        c = clus[(clus.protein == p) & (clus.model == "primary") &
                 (clus.clustering == "domain scale (6)")].iloc[0]
        add(p, "Spatial dependence", "Spatial-cluster bootstrap (6)", c.beta, c.lo, c.hi)
        g = gls[(gls.protein == p) & (gls.model == "primary")].iloc[0]
        add(p, "Spatial dependence", "Spatial GLS", g.beta, g.lo, g.hi)
    t = pd.DataFrame(rows)
    t.to_csv(R / "robustness_summary.csv", index=False)
    return t


def figure_s9(t):
    labels = t[t.protein == "afp_Afp2"][["group", "analysis"]].to_records(index=False).tolist()
    nrow = len(labels)
    fig, axs = plt.subplots(1, 3, figsize=(mf.W2, 128 * MM), sharey=True)
    fig.subplots_adjust(left=.36, right=.98, bottom=.15, top=.92, wspace=.12)
    ypos = np.arange(nrow)[::-1]
    for ax, p in zip(axs, fl.PROTEINS):
        g = t[t.protein == p].reset_index(drop=True)
        for i, r in g.iterrows():
            y = ypos[i]
            ls = (0, (2, 1.2)) if r.kind == "range" else "-"
            ax.plot([r.lo, r.hi], [y, y], color=COLS[p], lw=1.6, ls=ls, solid_capstyle="butt")
            ax.plot(r.beta, y, "o", ms=3.5, color=COLS[p], mec="white", mew=.4)
        ax.axvline(0, color="#999", lw=.7)
        ax.set_title(NAMES[p], fontsize=mf.BASE, fontweight="bold")
        ax.set_xlabel("$\\beta_R$ (SD units)", fontsize=mf.SMALL)
        ax.set_xlim(-0.6, 1.0)
        ax.grid(axis="x", color="#eee", lw=.5)
        ax.set_axisbelow(True)
        prev = None
        for i, (grp, _) in enumerate(labels):
            if grp != prev and i:
                ax.axhline(ypos[i] + .5, color="#ddd", lw=.6)
            prev = grp
    axs[0].set_yticks(ypos)
    axs[0].set_yticklabels([f"{a}" for _, a in labels], fontsize=mf.TICK)
    axs[0].set_ylim(-0.6, nrow - 0.2)
    to_fig = fig.transFigure.inverted()
    prev = None
    for i, (grp, _) in enumerate(labels):
        if grp != prev:
            # centred in the gap between the group's separator and its first row
            yf = to_fig.transform(axs[0].transData.transform((0, ypos[i] + 0.47)))[1]
            fig.text(.005, yf, grp, fontsize=mf.TICK, fontweight="bold", color="#444",
                     va="center")
        prev = grp
    handles = [Line2D([], [], color="#555", lw=1.6, label="95% interval"),
               Line2D([], [], color="#555", lw=1.6, ls=(0, (2, 1.2)),
                      label="range across definitions / noise replicates")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.36, .0), ncol=2,
               frameon=False, fontsize=mf.TICK)
    save(fig, "FigureS9")


def main():
    mf.style()
    caps = cp.run_all()
    ru = rate_uncertainty()
    figure3()
    figure_s6()
    figure_s7(caps)
    figure_s8()
    figure_s9(robustness_table(ru))
    print(ru.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
