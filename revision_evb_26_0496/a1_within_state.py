#!/usr/bin/env python3
"""Reviewer 2 major 3: how much of R_i exceeds within-state variability?

Four analyses, all on the primary fitted sites (84 Afp2, 81 Afp3, 58 diffocin):

 (i)  Copy baseline (reviewer's first suggestion). Jaccard distance between the
      contact sets of the reference subunit and other copies of the same protein
      IN THE SAME STATE. Contact labels are relative to the reference
      (family, d_ring, d_azimuth, partner residue), so they are directly comparable
      between copies.
 (ii) Reference-averaged R_i (reviewer's second suggestion). R_i recomputed for
      every pairing of equivalent extended and contracted copies, averaged, and
      the regression refitted.
 (iii) Coordinate-perturbation baseline. Isotropic Gaussian noise added to every
      atom; R between two independently perturbed copies of the SAME state is the
      remodeling that coordinate error alone produces. The between-state R and the
      regression are recomputed under the same noise.
 (iv) Local reconstruction quality. Per-residue B-factors of the reference chains
      (standardized within each map) as a covariate.

Copies count as "equivalent" when they have a complete axial shell and the same
neighbour count as the producer's own reference (its selection criterion).
"""
from __future__ import annotations

import json
from dataclasses import replace

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from scipy.stats import spearmanr

import capture as cp
import fitlib as fl
import remodeling as rem

SIGMAS = (0.25, 0.5, 1.0)   # RMS 3D displacement per atom, Angstrom
NREP = 200
SEED = 20261207
CUT = rem.PRIMARY_CUTOFF


def r_between(sets_a, sets_b, sites, cutoff=CUT):
    A = rem._threshold(sets_a, cutoff, False)
    B = rem._threshold(sets_b, cutoff, False)
    out = {}
    for c in sites:
        a, b = A.get(c, set()), B.get(c, set())
        u = a | b
        out[c] = (1.0 - len(a & b) / len(u)) if u else np.nan
    return pd.Series(out)


def sets_for(ref, subs):
    return rem.contact_sets(ref, subs)[0]


def perturbed(subs, ref, rng, sigma_rms):
    s1d = sigma_rms / np.sqrt(3.0)
    new = [replace(s, coords=[c + rng.normal(0.0, s1d, c.shape) for c in s.coords])
           for s in subs]
    return new, new[subs.index(ref)]


def equivalent_copies(ref, subs, family):
    n0 = cp.neighbour_count(ref, subs)
    cands = [s for s in subs if s.family == family and cp.interior(s, subs)
             and cp.has_shell(s, subs)]
    eq = [s for s in cands if cp.neighbour_count(s, subs) == n0]
    return eq, cands


def residue_b(pdb, chain_id):
    st = MMCIFParser(QUIET=True).get_structure(
        pdb, str(cp.PKG / "structures" / f"{pdb}.cif"))[0]
    ch = st[chain_id]
    return {r.get_id()[1]: float(np.mean([a.get_bfactor() for a in r if a.element != "H"]))
            for r in ch}


PDB = {"afp_Afp2": ("6RBN", "6RC8"), "afp_Afp3": ("6RBN", "6RC8"),
       "diffocin": ("8V3X", "8V3Y")}


def main():
    caps = cp.run_all()
    copy_rows, avg_rows, pert_rows, b_rows = [], [], [], []
    site_level = []

    for prot in fl.PROTEINS:
        c = caps[prot]
        prim = fl.primary_table(prot).sort_values("seqres_pos").reset_index(drop=True)
        sites = prim.canon.tolist()
        R0 = prim.set_index("canon")["R"]
        # sanity: recomputed between-state R reproduces the archived values
        chk = r_between(c.sets_e, c.sets_c, sites)
        assert np.allclose(chk.loc[sites].to_numpy(), R0.loc[sites].to_numpy()), prot

        # ---------------- (i) copy baseline ----------------
        for state, ref, subs, sets_ref in (("extended", c.ref_e, c.subs_e, c.sets_e),
                                           ("contracted", c.ref_c, c.subs_c, c.sets_c)):
            eq, cands = equivalent_copies(ref, subs, c.family)
            for s in cands:
                if s is ref:
                    continue
                rw = r_between(sets_ref, sets_for(s, subs), sites).dropna()
                copy_rows.append(dict(
                    protein=prot, state=state, ref=ref.key, copy=s.key, ring=s.ring,
                    azimuth=s.azim, equivalent_environment=s in eq,
                    neighbours=cp.neighbour_count(s, subs),
                    ref_neighbours=cp.neighbour_count(ref, subs),
                    n_sites=len(rw), mean_R_within=float(rw.mean()),
                    frac_sites_R_within_gt0=float((rw > 0).mean())))

        # ---------------- (ii) reference-averaged R ----------------
        for scope in ("equivalent", "all_interior"):
            eq_e, all_e = equivalent_copies(c.ref_e, c.subs_e, c.family)
            eq_c, all_c = equivalent_copies(c.ref_c, c.subs_c, c.family)
            E = eq_e if scope == "equivalent" else all_e
            C = eq_c if scope == "equivalent" else all_c
            se = {s.key: sets_for(s, c.subs_e) for s in E}
            sc = {s.key: sets_for(s, c.subs_c) for s in C}
            mats = [r_between(se[a], sc[b], sites) for a in se for b in sc]
            M = pd.concat(mats, axis=1)
            Ravg = M.mean(axis=1)
            d = prim.copy()
            d["R"] = d.canon.map(Ravg)
            d = d.dropna(subset=["R"])
            o, b = fl.ols(d), fl.block_ci(d)
            base = fl.ols(prim)
            avg_rows.append(dict(
                protein=prot, scope=scope, n_ext_copies=len(E), n_con_copies=len(C),
                n_pairs=M.shape[1], n_sites=o["n"],
                mean_sd_across_pairs=float(M.std(axis=1, ddof=1).mean()),
                rho_R_vs_Ravg=float(spearmanr(R0.loc[d.canon], d.R).statistic),
                beta_primary=base["beta"], beta_Ravg=o["beta"], se_Ravg=o["se"],
                ols_lo=o["ci"][0], ols_hi=o["ci"][1], boot_lo=b["lo"], boot_hi=b["hi"],
                p_Ravg=o["p"]))

        # ---------------- (iii) perturbation baseline ----------------
        rng = np.random.default_rng(SEED)
        for sig in SIGMAS:
            nullE, nullC, betw, betas, rel = [], [], [], [], []
            for _ in range(NREP):
                e1, r_e1 = perturbed(c.subs_e, c.ref_e, rng, sig)
                e2, r_e2 = perturbed(c.subs_e, c.ref_e, rng, sig)
                c1, r_c1 = perturbed(c.subs_c, c.ref_c, rng, sig)
                c2, r_c2 = perturbed(c.subs_c, c.ref_c, rng, sig)
                S_e1, S_e2 = sets_for(r_e1, e1), sets_for(r_e2, e2)
                S_c1, S_c2 = sets_for(r_c1, c1), sets_for(r_c2, c2)
                nullE.append(r_between(S_e1, S_e2, sites))
                nullC.append(r_between(S_c1, S_c2, sites))
                rb = r_between(S_e1, S_c1, sites)
                betw.append(rb)
                d = prim.copy()
                d["R"] = d.canon.map(rb)
                d = d.dropna(subset=["R"])
                betas.append(fl.ols(d)["beta"])
                rel.append(float(spearmanr(R0.loc[d.canon], d.R).statistic))
            NE, NC, BW = (pd.concat(x, axis=1) for x in (nullE, nullC, betw))
            null_pool = pd.concat([NE, NC], axis=1)
            q95 = null_pool.quantile(0.95, axis=1)
            exceed = (R0.loc[sites] > q95.loc[sites])
            noise_share = float(BW.var(axis=1, ddof=1).mean() / R0.var(ddof=1))
            betas = np.array(betas)
            pert_rows.append(dict(
                protein=prot, sigma_rms_A=sig, n_rep=NREP, n_sites=len(sites),
                mean_R_between_original=float(R0.mean()),
                mean_R_null_extended=float(NE.mean(axis=1).mean()),
                mean_R_null_contracted=float(NC.mean(axis=1).mean()),
                mean_R_between_perturbed=float(BW.mean(axis=1).mean()),
                frac_sites_R_exceeds_null95=float(exceed.mean()),
                noise_share_of_R_variance=noise_share,
                rho_R_original_vs_perturbed_median=float(np.median(rel)),
                beta_R_median=float(np.median(betas)),
                beta_R_q025=float(np.quantile(betas, 0.025)),
                beta_R_q975=float(np.quantile(betas, 0.975)),
                frac_beta_positive=float((betas > 0).mean())))
            if sig == 0.5:
                for cn in sites:
                    site_level.append(dict(
                        protein=prot, canon=cn, R=float(R0[cn]),
                        null_mean=float(null_pool.loc[cn].mean()),
                        null_q95=float(q95[cn]), exceeds=bool(R0[cn] > q95[cn])))
            print(f"{prot} sigma={sig}: null E {NE.mean(axis=1).mean():.3f} "
                  f"C {NC.mean(axis=1).mean():.3f} vs R {R0.mean():.3f}; "
                  f"beta median {np.median(betas):+.3f}", flush=True)

        # ---------------- (iv) local reconstruction quality ----------------
        pe, pc = PDB[prot]
        be = residue_b(pe, c.ref_e.key.split("#")[0].split("~")[0])
        bc = residue_b(pc, c.ref_c.key.split("#")[0].split("~")[0])
        inv_e, inv_c = cp.canon_to_resid(c.ref_e), cp.canon_to_resid(c.ref_c)
        d = prim.copy()
        d["b_ext"] = d.canon.map(lambda k: be.get(inv_e.get(k), np.nan))
        d["b_con"] = d.canon.map(lambda k: bc.get(inv_c.get(k), np.nan))
        d = d.dropna(subset=["b_ext", "b_con"])
        d["bfac"] = (fl.z(d.b_ext) + fl.z(d.b_con)) / 2.0
        o0 = fl.ols(d)
        o1 = fl.ols(d, pred=fl.PRED + ["bfac"])
        b1 = fl.block_ci(d, pred=fl.PRED + ["bfac"])
        b_rows.append(dict(
            protein=prot, n_sites=len(d),
            rho_R_bfac=float(spearmanr(d.R, d.bfac).statistic),
            rho_R_bfac_p=float(spearmanr(d.R, d.bfac).pvalue),
            beta_R_without=o0["beta"], beta_R_with_bfac=o1["beta"],
            ols_lo=o1["ci"][0], ols_hi=o1["ci"][1], boot_lo=b1["lo"], boot_hi=b1["hi"],
            p=o1["p"]))

    out = fl.OUTDIR
    pd.DataFrame(copy_rows).to_csv(out / "r2m3_copy_baseline.csv", index=False)
    pd.DataFrame(avg_rows).to_csv(out / "r2m3_reference_averaged.csv", index=False)
    pd.DataFrame(pert_rows).to_csv(out / "r2m3_perturbation.csv", index=False)
    pd.DataFrame(site_level).to_csv(out / "r2m3_perturbation_sites_sigma0.5.csv", index=False)
    pd.DataFrame(b_rows).to_csv(out / "r2m3_bfactor.csv", index=False)
    (out / "r2m3_settings.json").write_text(json.dumps(
        {"sigmas_rms_A": SIGMAS, "n_rep": NREP, "seed": SEED, "cutoff_A": CUT}, indent=1))
    print("done")


if __name__ == "__main__":
    main()
