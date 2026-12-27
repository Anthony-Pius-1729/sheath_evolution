#!/usr/bin/env python3
"""Figures for the reframed revision (contact number). Style from make_figures.py.

  Figure4    (a) remodeling against intermolecular contact number; (b) the planned
             remodeling coefficient, the same coefficient adjusted for contact
             number, and the contact-number coefficient, with corrected intervals
  FigureS10  robustness of the contact-number coefficient across every check
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

import a6_figures as a6
import fitlib as fl

mf = a6.mf
MM = mf.MM
R = fl.OUTDIR


def tab(p):
    d = pd.read_csv(R / f"sitetable_revision_{p}.csv")
    d["N"] = (d.n_ext + d.n_con) / 2.0
    return d


def figure4():
    F = pd.read_csv(R / "rev_contact_number_fits.csv")
    fig, axs = plt.subplots(1, 2, figsize=(mf.W2, 82 * MM),
                            gridspec_kw=dict(width_ratios=[1, 1.15]))
    fig.subplots_adjust(left=.08, right=.93, bottom=.17, top=.88, wspace=.62)

    ax = axs[0]
    rng = np.random.default_rng(3)
    for k, mk in zip(fl.PROTEINS, ("o", "s", "^")):
        d = tab(k)
        jit = rng.uniform(-.06, .06, len(d))
        ax.scatter(d.N * np.exp(jit), d.R + rng.uniform(-.012, .012, len(d)), s=12, marker=mk,
                   facecolor=a6.COLS[k], edgecolor="white", linewidth=.3, alpha=.75,
                   label=a6.NAMES[k])
    ax.set_xscale("log")
    ax.set_xticks([1.5, 2, 3, 5, 8, 12])
    ax.set_xticklabels(["1.5", "2", "3", "5", "8", "12"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("Contact number $N_i$ (contacts per state)")
    ax.set_ylabel("Contact remodeling $R_i$")
    ax.set_ylim(-.05, 1.08)
    ax.legend(loc="lower left", bbox_to_anchor=(0.02, 1.0), ncol=3, fontsize=mf.TICK, frameon=False,
              handletextpad=.1, columnspacing=.8, borderaxespad=.1)
    ax.set_title("a", loc="left", fontsize=mf.BASE, fontweight="bold", pad=14)

    ax = axs[1]
    rows = []
    for k in fl.PROTEINS:
        d = fl.primary_table(k)
        o, b = fl.ols(d), fl.block_ci(d)
        rows.append((k, "$\\beta_R$, planned model", o["beta"], b["lo"], b["hi"]))
        g = F[(F.protein == k) & (F.model == "CR: n + R + monomer") & (F.focus == "R")].iloc[0]
        rows.append((k, "$\\beta_R$, adjusted for $N_i$", g.beta, g.boot_lo, g.boot_hi))
        g = F[(F.protein == k) & (F.model == "C: n + monomer")].iloc[0]
        rows.append((k, "$\\beta_N$, contact number", g.beta, g.boot_lo, g.boot_hi))
    y = 0
    yt, yl = [], []
    for i, (k, lab, b, lo, hi) in enumerate(rows):
        if i and i % 3 == 0:
            y -= .8
        ls = "-"
        mfc = a6.COLS[k] if "planned" not in lab else "white"
        ax.plot([lo, hi], [y, y], color=a6.COLS[k], lw=1.7, ls=ls, solid_capstyle="butt")
        ax.plot(b, y, "o", ms=4.2, color=a6.COLS[k], mfc=mfc, mew=1.1)
        yt.append(y)
        yl.append(lab)
        if i % 3 == 0:
            ax.text(1.02, y + .02, a6.NAMES[k], transform=ax.get_yaxis_transform(),
                    fontsize=mf.TICK, fontweight="bold", color="#444", va="center")
        y -= 1
    ax.axvline(0, color="#999", lw=.7)
    ax.set_yticks(yt)
    ax.set_yticklabels(yl, fontsize=mf.TICK)
    ax.set_xlim(-1.05, .8)
    ax.set_xlabel("Standardized coefficient (95% CI)")
    ax.grid(axis="x", color="#eee", lw=.5)
    ax.set_axisbelow(True)
    ax.set_title("b", loc="left", fontsize=mf.BASE, fontweight="bold", pad=14)
    a6.save(fig, "Figure4")


def figure_s10():
    F = pd.read_csv(R / "rev_contact_number_fits.csv")
    S = pd.read_csv(R / "rev_contact_number_spatial.csv")
    W = pd.read_csv(R / "rev_contact_number_definition_sweep.csv")
    I_ = pd.read_csv(R / "rev_contact_number_influence.csv")
    rows = []

    def add(p, grp, lab, b, lo, hi, kind="interval"):
        rows.append(dict(protein=p, group=grp, analysis=lab, beta=b, lo=lo, hi=hi, kind=kind))

    for p in fl.PROTEINS:
        f = F[F.protein == p].set_index("model")
        c = f.loc["C: n + monomer"]
        add(p, "Contact-number model", "OLS", c.beta, c.ols_lo, c.ols_hi)
        add(p, "Contact-number model", "Block bootstrap, corrected", c.beta, c.boot_lo, c.boot_hi)
        u = f.loc["C: + rate uncertainty"]
        add(p, "Contact-number model", "+ Rate4Site uncertainty", u.beta, u.ols_lo, u.ols_hi)
        lg = f.loc["C: log n + monomer"]
        add(p, "Contact-number model", "log $N_i$", lg.beta, lg.boot_lo, lg.boot_hi)
        w = W[W.protein == p]
        add(p, "Measurement", "20 contact definitions (range of beta)", float(w.beta_n.median()),
            float(w.beta_n.min()), float(w.beta_n.max()), kind="range")
        v = f.loc["C: variable sites"]
        add(p, "Measurement", "Variable sites only", v.beta, v.boot_lo, v.boot_hi)
        for name, lab in (("C + B-factor", "+ B-factor"), ("C + assembly burial", "+ assembly burial"),
                          ("C + partner subunits", "+ partner subunits"),
                          ("C + B-factor + burial + partners", "+ all three")):
            m = f.loc[name]
            add(p, "Adjustment", lab, m.beta, m.boot_lo, m.boot_hi)
        j = F[(F.protein == p) & (F.model == "CR: n + R + monomer") & (F.focus == "n_mean")].iloc[0]
        add(p, "Adjustment", "+ remodeling $R_i$", j.beta, j.boot_lo, j.boot_hi)
        i_ = I_[(I_.protein == p) & I_.test.str.startswith("leave one")]
        add(p, "Influence", "Leave one region out (range)", float(i_.beta.median()),
            float(i_.beta.min()), float(i_.beta.max()), kind="range")
        s = S[S.protein == p].set_index(["analysis", "detail"])
        cb = S[(S.protein == p) & (S.detail == "domain scale (6)")].iloc[0]
        add(p, "Spatial dependence", "Spatial-cluster bootstrap (6)", cb.beta, cb.lo, cb.hi)
        g = S[(S.protein == p) & (S.analysis == "spatial GLS")].iloc[0]
        add(p, "Spatial dependence", "Spatial GLS", g.beta, g.lo, g.hi)
    t = pd.DataFrame(rows)
    t.to_csv(R / "rev_contact_number_robustness_summary.csv", index=False)

    labels = t[t.protein == "afp_Afp2"][["group", "analysis"]].to_records(index=False).tolist()
    nrow = len(labels)
    fig, axs = plt.subplots(1, 3, figsize=(mf.W2, 120 * MM), sharey=True)
    fig.subplots_adjust(left=.36, right=.98, bottom=.15, top=.92, wspace=.12)
    ypos = np.arange(nrow)[::-1]
    for ax, p in zip(axs, fl.PROTEINS):
        g = t[t.protein == p].reset_index(drop=True)
        for i, r in g.iterrows():
            ls = (0, (2, 1.2)) if r.kind == "range" else "-"
            ax.plot([r.lo, r.hi], [ypos[i]] * 2, color=a6.COLS[p], lw=1.6, ls=ls,
                    solid_capstyle="butt")
            ax.plot(r.beta, ypos[i], "o", ms=3.5, color=a6.COLS[p], mec="white", mew=.4)
        ax.axvline(0, color="#999", lw=.7)
        ax.set_title(a6.NAMES[p], fontsize=mf.BASE, fontweight="bold")
        ax.set_xlabel("$\\beta_N$ (SD units)", fontsize=mf.SMALL)
        ax.set_xlim(-1.1, 0.5)
        ax.grid(axis="x", color="#eee", lw=.5)
        ax.set_axisbelow(True)
        prev = None
        for i, (grp, _) in enumerate(labels):
            if grp != prev and i:
                ax.axhline(ypos[i] + .5, color="#ddd", lw=.6)
            prev = grp
    axs[0].set_yticks(ypos)
    axs[0].set_yticklabels([a for _, a in labels], fontsize=mf.TICK)
    axs[0].set_ylim(-0.6, nrow - 0.2)
    to_fig = fig.transFigure.inverted()
    prev = None
    for i, (grp, _) in enumerate(labels):
        if grp != prev:
            yf = to_fig.transform(axs[0].transData.transform((0, ypos[i] + 0.47)))[1]
            fig.text(.005, yf, grp, fontsize=mf.TICK, fontweight="bold", color="#444", va="center")
        prev = grp
    handles = [Line2D([], [], color="#555", lw=1.6, label="95% interval"),
               Line2D([], [], color="#555", lw=1.6, ls=(0, (2, 1.2)),
                      label="range across definitions / left-out regions")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.36, .0), ncol=2,
               frameon=False, fontsize=mf.TICK)
    a6.save(fig, "FigureS10")
    return t


if __name__ == "__main__":
    mf.style()
    figure4()
    print(figure_s10().round(3).to_string(index=False))
