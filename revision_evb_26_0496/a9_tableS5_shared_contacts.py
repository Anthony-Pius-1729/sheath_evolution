#!/usr/bin/env python3
"""Two small revision outputs that were first computed inline (2026-12-07), now scripted.

  results/rev_tableS5_corrected_intervals.csv  Table S5 sensitivity specifications refitted
      from their saved site tables, with the corrected fixed-scale block bootstrap
      (Reviewer 2 major 1; Supplementary Table S5, Note S1).
  results/rev_afp_shared_contacts.csv  Share of AFP contact identities at fitted sites
      whose partner family is the other AFP sheath protein (Reviewer 2 major 4).

With --check, writes to a temporary folder and compares with the saved files.
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import capture as cp  # noqa: E402  (adds reproducibility_check/ to the path)
import fitlib as fl  # noqa: E402
import remodeling as rem  # noqa: E402

S5 = {
    "Diffocin screened": "sitetable_S1_diffocin_as_screened_diffocin.csv",
    "Diffocin collinear": "sitetable_S2_diffocin_collinear_frame_diffocin.csv",
    "Afp2 variable": "sitetable_S3_afp_Afp2_variable_only_afp_Afp2.csv",
    "Afp3 variable": "sitetable_S3_afp_Afp3_variable_only_afp_Afp3.csv",
    "Diffocin variable": "sitetable_S3_diffocin_variable_only_diffocin.csv",
    "Diffocin occupancy 50%": "sitetable_S4_diffocin_occ50_diffocin.csv",
    "Afp2 occupancy 50%": "sitetable_S4_afp_Afp2_occ50_afp_Afp2.csv",
    "Afp3 occupancy 50%": "sitetable_S4_afp_Afp3_occ50_afp_Afp3.csv",
}
OTHER = {"afp_Afp2": "F2", "afp_Afp3": "F1"}  # partner-family label of the other AFP protein


def table_s5() -> pd.DataFrame:
    rows = []
    for spec, f in S5.items():
        d = pd.read_csv(fl.REPO / "results" / f)
        o, b = fl.ols(d), fl.block_ci(d)
        rows.append(dict(spec=spec, n=len(d), beta=o["beta"], lo=b["lo"], hi=b["hi"]))
    return pd.DataFrame(rows)


def shared_contacts() -> pd.DataFrame:
    caps = cp.run_all()
    out = []
    for prot, other in OTHER.items():
        c = caps[prot]
        E = rem._threshold(c.sets_e, rem.PRIMARY_CUTOFF, False)
        C = rem._threshold(c.sets_c, rem.PRIMARY_CUTOFF, False)
        d = fl.primary_table(prot)
        tot = cross = touching = 0
        for k in d.canon:
            u = E.get(k, set()) | C.get(k, set())
            tot += len(u)
            n_other = sum(1 for t in u if t[0] == other)
            cross += n_other
            touching += n_other > 0
        out.append(dict(protein=prot, sites=len(d), contact_ids=tot, with_other_afp=cross,
                        frac=cross / tot, sites_touching_other=touching,
                        frac_sites=touching / len(d)))
    return pd.DataFrame(out)


def main(check: bool):
    outdir = Path(tempfile.mkdtemp()) if check else fl.OUTDIR
    outputs = {"rev_tableS5_corrected_intervals.csv": table_s5(),
               "rev_afp_shared_contacts.csv": shared_contacts()}
    for name, t in outputs.items():
        t.to_csv(outdir / name, index=False)
        if check:
            saved = pd.read_csv(fl.OUTDIR / name)
            pd.testing.assert_frame_equal(pd.read_csv(outdir / name), saved, rtol=0, atol=1e-12)
            print(f"{name}: identical to the saved file")
        else:
            print(f"wrote {name}")


if __name__ == "__main__":
    main(check="--check" in sys.argv)
