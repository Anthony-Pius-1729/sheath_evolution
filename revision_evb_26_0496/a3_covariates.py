#!/usr/bin/env python3
"""Reviewer 1 items 2 and 3: state-specific structural adjustment and
assembled-interface confounding.

Item 2 -- the archive adjusts for the MEAN of extended- and contracted-state
monomer RSA, WCN and GNM. Here each state's values are used separately, and both
together, and compared with the archived state-averaged model.

Item 3 -- three assembly-level covariates, each computed in both states and
averaged (the archive's convention), then added to the archived model:

  burial      fraction of the residue's monomer SASA buried by neighbouring
              subunits in the assembled lattice: (SASA_mono - SASA_assembly)/maxASA
  n_union     contact abundance: number of distinct intermolecular contacts across
              both states (the denominator of R_i, from the producer's output)
  n_partners  interface multiplicity: distinct partner subunits contacted within
              the primary 5.0 A cutoff

The archived covariates are monomer-based by design (covariates.py docstring):
assembly-level burial is close to a restatement of interface involvement, so
adjusting for it can absorb part of the quantity R_i measures. These models are
therefore sensitivity analyses, interpreted with that caveat.

A fully adjusted model adds the per-residue B-factor from a1b_bfactor_detail.py.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
from Bio.PDB import Atom, Chain, Model, Residue, Structure
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

import a1_within_state as a1
import capture as cp
import covariates as cov
import fitlib as fl
import remodeling as rem
import structural_qc as sq

SYS_PDB = {"afp": ("6RBN", "6RC8"), "diffocin": ("8V3X", "8V3Y")}
NEIGHBOUR_A = 12.0     # any atom within this distance of the reference can occlude


def source_residues(chain):
    """Residues exactly as lattice.build_subunits keeps them, with heavy atoms."""
    out = []
    for r in chain:
        if not (is_aa(r, standard=True) and "CA" in r):
            continue
        heavy = [a for a in r if a.element != "H"]
        if heavy:
            out.append((r, heavy))
    return out


def build_complex(model, subs, ref):
    """Bio.PDB structure holding the reference subunit and every subunit with an
    atom within NEIGHBOUR_A of it, using the PRODUCER's coordinates and the source
    chain's atom names and elements."""
    ref_tree = cKDTree(np.vstack(ref.coords))
    keep = []
    for s in subs:
        if s is ref:
            continue
        dist, _ = ref_tree.query(np.vstack(s.coords), k=1,
                                 distance_upper_bound=NEIGHBOUR_A)
        if np.isfinite(dist).any():
            keep.append(s)
    st = Structure.Structure("complex")
    md = Model.Model(0)
    st.add(md)
    ref_chain_id = None
    for k, s in enumerate([ref] + keep):
        assert "~" not in s.key, "ring-completed subunits not supported here"
        src = model[s.key.split("#")[0]]
        resl = source_residues(src)
        assert len(resl) == len(s.coords), (s.key, len(resl), len(s.coords))
        ch = Chain.Chain(f"s{k}")
        for (r, heavy), xyz in zip(resl, s.coords):
            assert len(heavy) == len(xyz)
            nr = Residue.Residue(r.get_id(), r.get_resname(), r.get_segid())
            for a, p in zip(heavy, xyz):
                nr.add(Atom.Atom(a.get_name(), np.asarray(p, float), 0.0, 1.0, " ",
                                 a.get_fullname(), a.get_serial_number(), a.element))
            ch.add(nr)
        md.add(ch)
        if k == 0:
            ref_chain_id = ch.id
    return st, ref_chain_id, len(keep)


def burial(model, subs, ref):
    st, rid, n_nb = build_complex(model, subs, ref)
    ShrakeRupley().compute(st[0], level="R")
    asm = {r.get_id()[1]: r.sasa for r in st[0][rid]}
    mono_st = Structure.Structure("mono")
    mm = Model.Model(0)
    mono_st.add(mm)
    mm.add(st[0][rid].copy())
    ShrakeRupley().compute(mono_st[0], level="R")
    out = {}
    for r in mono_st[0][rid]:
        mx = cov.MAX_ASA.get(r.get_resname())
        out[r.get_id()[1]] = ((r.sasa - asm[r.get_id()[1]]) / mx if mx else np.nan,
                              r.sasa / mx if mx else np.nan)
    return out, n_nb


def n_partners(sets, cutoff=rem.PRIMARY_CUTOFF):
    return {c: len({lbl[:3] for lbl, d in labels.items() if d < cutoff})
            for c, labels in sets.items()}


def vif(d, pred):
    out = {}
    for p in pred:
        others = [q for q in pred if q != p]
        X = sm.add_constant(pd.DataFrame({q: fl.z(d[q]) for q in others}, index=d.index))
        out[p] = 1.0 / (1.0 - sm.OLS(fl.z(d[p]), X).fit().rsquared)
    return out


def main():
    caps = cp.run_all()
    models, state_rows, check_rows = [], [], []
    loaded = {}
    for prot in fl.PROTEINS:
        c = caps[prot]
        pe, pc = SYS_PDB[c.system]
        for pid in (pe, pc):
            if pid not in loaded:
                loaded[pid] = sq.load(pid)[0]
        inv_e, inv_c = cp.canon_to_resid(c.ref_e), cp.canon_to_resid(c.ref_c)
        d = fl.primary_table(prot).sort_values("seqres_pos").reset_index(drop=True)

        # ---- item 2: state-specific monomer covariates ----
        for nm in ("rsa", "wcn", "gnm"):
            d[f"{nm}_e"] = d.canon.map(lambda k: c.cov_e[nm].get((" ", inv_e.get(k), " "), np.nan))
            d[f"{nm}_c"] = d.canon.map(lambda k: c.cov_c[nm].get((" ", inv_c.get(k), " "), np.nan))
            recon = (d[f"{nm}_e"] + d[f"{nm}_c"]) / 2.0
            check_rows.append(dict(protein=prot, covariate=nm,
                                   max_abs_diff_mean_vs_archive=float(np.max(np.abs(recon - d[nm])))))
            state_rows.append(dict(protein=prot, covariate=nm,
                                   rho_ext_vs_con=float(spearmanr(d[f"{nm}_e"], d[f"{nm}_c"]).statistic)))

        # ---- item 3: assembly-level covariates ----
        be, nb_e = burial(loaded[pe], c.subs_e, c.ref_e)
        bc, nb_c = burial(loaded[pc], c.subs_c, c.ref_c)
        d["burial_e"] = d.canon.map(lambda k: be.get(inv_e.get(k), (np.nan,))[0])
        d["burial_c"] = d.canon.map(lambda k: bc.get(inv_c.get(k), (np.nan,))[0])
        d["burial"] = (d.burial_e + d.burial_c) / 2.0
        # sanity: our monomer SASA reproduces the archived per-state RSA
        mono_e = d.canon.map(lambda k: be.get(inv_e.get(k), (np.nan, np.nan))[1])
        mono_c = d.canon.map(lambda k: bc.get(inv_c.get(k), (np.nan, np.nan))[1])
        check_rows.append(dict(protein=prot, covariate="monomer RSA rebuilt from producer coords",
                               max_abs_diff_mean_vs_archive=float(np.max(np.abs(
                                   (mono_e + mono_c) / 2.0 - d.rsa)))))
        pe_, pc_ = n_partners(c.sets_e), n_partners(c.sets_c)
        d["n_partners"] = d.canon.map(lambda k: (pe_.get(k, 0) + pc_.get(k, 0)) / 2.0)
        # B-factor, as in a1b
        bfe = a1.residue_b(pe, c.ref_e.key.split("#")[0])
        bfc = a1.residue_b(pc, c.ref_c.key.split("#")[0])
        d["b_ext"] = d.canon.map(lambda k: bfe.get(inv_e.get(k), np.nan))
        d["b_con"] = d.canon.map(lambda k: bfc.get(inv_c.get(k), np.nan))
        d["bfac"] = (fl.z(d.b_ext) + fl.z(d.b_con)) / 2.0
        assert not d[["burial", "n_partners", "bfac", "rsa_e", "rsa_c"]].isna().any().any()
        print(f"{prot}: neighbour subunits in burial complex ext={nb_e} con={nb_c}", flush=True)

        specs = {
            "archived (state-mean monomer)": ["R", "rsa", "wcn", "gnm"],
            "extended-state monomer": ["R", "rsa_e", "wcn_e", "gnm_e"],
            "contracted-state monomer": ["R", "rsa_c", "wcn_c", "gnm_c"],
            "both states separately": ["R", "rsa_e", "wcn_e", "gnm_e", "rsa_c", "wcn_c", "gnm_c"],
            "+ assembly burial": ["R", "rsa", "wcn", "gnm", "burial"],
            "+ contact abundance (n_union)": ["R", "rsa", "wcn", "gnm", "n_union"],
            "+ interface multiplicity": ["R", "rsa", "wcn", "gnm", "n_partners"],
            "+ all three interface terms": ["R", "rsa", "wcn", "gnm", "burial", "n_union", "n_partners"],
            "+ B-factor": ["R", "rsa", "wcn", "gnm", "bfac"],
            "+ interface terms + B-factor": ["R", "rsa", "wcn", "gnm", "burial", "n_union",
                                             "n_partners", "bfac"],
        }
        for name, pred in specs.items():
            o, b = fl.ols(d, pred=pred), fl.block_ci(d, pred=pred)
            v = vif(d, pred)
            models.append(dict(
                protein=prot, model=name, item="R1-02" if "monomer" in name or "states" in name
                else "R1-03", n=o["n"], k=len(pred), beta_R=o["beta"], se=o["se"],
                p=o["p"], ols_lo=o["ci"][0], ols_hi=o["ci"][1],
                boot_lo=b["lo"], boot_hi=b["hi"], partial_r2_R=o["partial_r2"],
                r2=o["r2"], vif_R=v["R"], max_vif=max(v.values()),
                rho_R_burial=float(spearmanr(d.R, d.burial).statistic),
                rho_R_nunion=float(spearmanr(d.R, d.n_union).statistic),
                rho_R_npartners=float(spearmanr(d.R, d.n_partners).statistic)))
        d.to_csv(fl.OUTDIR / f"sitetable_revision_{prot}.csv", index=False)

    out = pd.DataFrame(models)
    out.to_csv(fl.OUTDIR / "r1_02_03_covariate_models.csv", index=False)
    pd.DataFrame(check_rows).to_csv(fl.OUTDIR / "r1_02_03_reconstruction_checks.csv", index=False)
    pd.DataFrame(state_rows).to_csv(fl.OUTDIR / "r1_02_state_agreement.csv", index=False)
    pd.set_option("display.width", 250)
    print(pd.DataFrame(check_rows).to_string(index=False))
    print(pd.DataFrame(state_rows).round(3).to_string(index=False))
    print(out[["protein", "model", "n", "k", "beta_R", "p", "ols_lo", "ols_hi", "boot_lo",
               "boot_hi", "vif_R", "max_vif"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
