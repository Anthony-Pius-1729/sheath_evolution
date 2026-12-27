#!/usr/bin/env python3
"""Reviewer 1 item 1: contact-definition robustness.

R_i and the adjusted regression recomputed for every combination of

    heavy-atom cutoff     4.0, 4.5, 5.0, 5.5, 6.0 A   (the frozen sweep values)
    eligibility |union|   >= 2, 3, 4, 5               (the frozen sweep values)

plus the frozen robustness identity (lattice information stripped). For each
definition: eligible and fitted site counts, overlap with the primary site set,
the cross-definition Spearman correlation of R_i with the primary R_i on shared
sites, the adjusted coefficient, its OLS interval, and the fixed-scale block
bootstrap interval.

Covariates are per-residue monomer properties and do not depend on the contact
definition; they are taken from the producer's own output. Contact distances were
retained to 6.0 A by the producer, so no contact is recomputed.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import capture as cp
import fitlib as fl
import remodeling as rem

CUTOFFS = rem.SWEEP_CUTOFFS
DOMAINS = rem.SWEEP_MIN_UNION


def main():
    caps = cp.run_all()
    rows = []
    for prot in fl.PROTEINS:
        c = caps[prot]
        cov = c.df.set_index("canon")[["rsa", "wcn", "gnm", "seqres_pos"]]
        prim = fl.primary_table(prot)
        R0 = prim.set_index("canon")["R"]
        prim_sites = set(prim.canon)
        defs = [(cut, mu, False) for cut in CUTOFFS for mu in DOMAINS]
        defs.append((rem.PRIMARY_CUTOFF, rem.PRIMARY_MIN_UNION, True))
        for cut, mu, strip in defs:
            r = pd.DataFrame(rem.remodeling_index(c.sets_e, c.sets_c, cutoff=cut,
                                                  min_union=mu, strip_lattice=strip))
            r = r[r.in_domain].set_index("canon")[["R", "n_union"]]
            st = r.join(cov, how="left").reset_index()
            d = fl.site_table(prot, st).sort_values("seqres_pos").reset_index(drop=True)
            shared = sorted(set(d.canon) & prim_sites)
            rho = (spearmanr(d.set_index("canon").R.loc[shared], R0.loc[shared]).statistic
                   if len(shared) > 5 else np.nan)
            o, b = fl.ols(d), fl.block_ci(d)
            rows.append(dict(
                protein=prot, cutoff_A=cut, min_union=mu, lattice_stripped=strip,
                primary=(cut == rem.PRIMARY_CUTOFF and mu == rem.PRIMARY_MIN_UNION
                         and not strip),
                eligible_structural=len(r), fitted=o["n"],
                shared_with_primary=len(shared),
                only_here=len(set(d.canon) - prim_sites),
                dropped_vs_primary=len(prim_sites - set(d.canon)),
                rho_R_vs_primary=float(rho), mean_R=float(d.R.mean()),
                beta=o["beta"], se=o["se"], p=o["p"],
                ols_lo=o["ci"][0], ols_hi=o["ci"][1],
                boot_lo=b["lo"], boot_hi=b["hi"], partial_r2=o["partial_r2"],
                r2=o["r2"]))
            print(f"{prot:9s} cut={cut} mu={mu} strip={strip}: n={o['n']:3d} "
                  f"rho={rho:.3f} beta={o['beta']:+.3f} boot {fl.fmt_ci(b['lo'], b['hi'])}",
                  flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(fl.OUTDIR / "r1_01_definition_sweep.csv", index=False)

    # compact summary over the 20-definition grid (stripped identity excluded)
    g = t[~t.lattice_stripped]
    summ = g.groupby("protein").agg(
        definitions=("beta", "size"), fitted_min=("fitted", "min"),
        fitted_max=("fitted", "max"), rho_min=("rho_R_vs_primary", "min"),
        beta_min=("beta", "min"), beta_max=("beta", "max"),
        boot_excl_zero=("boot_lo", lambda s: int((s > 0).sum())),
        ols_excl_zero=("ols_lo", lambda s: int((s > 0).sum())))
    summ.to_csv(fl.OUTDIR / "r1_01_definition_sweep_summary.csv")
    print(summ.round(3).to_string())


if __name__ == "__main__":
    main()
