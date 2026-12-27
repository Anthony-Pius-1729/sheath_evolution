"""Run the frozen structural producer unchanged and record what it builds.

The producer (`reproducibility_check/structural_qc.py`) is imported as-is. Three
of its module-level functions are wrapped so that their inputs and outputs are
recorded; their behaviour is not altered:

  remodeling.contact_sets            -> reference subunit, all subunits, contact sets
  covariates.monomer_rsa / _wcn / _gnm_fluctuation
                                     -> per-state monomer covariates (the archive
                                        stores only their two-state mean)

GNM uses the explicit zero-mode treatment that reproduces the retained values
(`covariates_zeromode_fix.py`), exactly as `run_check.py` does by default.

The producer writes R_{system}.csv into `sq.OUT` on every call; OUT is pointed at
a throwaway directory so the archived qc_output/ is never touched.
"""
from __future__ import annotations

import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path("/Users/anthony/Documents/sheath_evolution")
PKG = REPO / "reproducibility_check"
sys.path.insert(0, str(PKG))

import covariates as cov                     # noqa: E402
import remodeling as rem                     # noqa: E402
import structural_qc as sq                   # noqa: E402
from covariates_zeromode_fix import monomer_gnm_fluctuation as _gnm_fixed  # noqa: E402

SYSTEMS = {
    "afp": ("Serratia entomophila AFP", "6RBN", "6RC8"),
    "diffocin": ("Clostridioides difficile diffocin", "8V3X", "8V3Y"),
}
PROTEIN = {("afp", "F1"): "afp_Afp2", ("afp", "F2"): "afp_Afp3",
           ("diffocin", "F1"): "diffocin"}


@dataclass
class FamilyCapture:
    system: str
    family: str
    df: pd.DataFrame                       # producer output rows for this family
    ref_e: object = None
    ref_c: object = None
    subs_e: list = field(default_factory=list)
    subs_c: list = field(default_factory=list)
    sets_e: dict = field(default_factory=dict)
    sets_c: dict = field(default_factory=dict)
    cov_e: dict = field(default_factory=dict)   # {"rsa": {resid_tuple: v}, ...}
    cov_c: dict = field(default_factory=dict)


def run(system: str) -> dict[str, FamilyCapture]:
    label, pe, pc = SYSTEMS[system]
    calls_cs, calls_cov = [], []

    orig_cs = rem.contact_sets
    orig_rsa, orig_wcn = cov.monomer_rsa, cov.monomer_wcn

    def cs(ref, subunits, *a, **k):
        out = orig_cs(ref, subunits, *a, **k)
        calls_cs.append((ref, subunits, out[0]))
        return out

    def rsa(chain, residues):
        out = orig_rsa(chain, residues)
        calls_cov.append(("rsa", out))
        return out

    def wcn(residues):
        out = orig_wcn(residues)
        calls_cov.append(("wcn", out))
        return out

    def gnm(residues):
        out = _gnm_fixed(residues)
        calls_cov.append(("gnm", out))
        return out

    rem.contact_sets, cov.monomer_rsa = cs, rsa
    cov.monomer_wcn, cov.monomer_gnm_fluctuation = wcn, gnm
    sq.STRUCT = PKG / "structures"
    sq.OUT = Path(tempfile.mkdtemp(prefix="capture_"))
    try:
        df = sq.analyse_system(system, label, pe, pc, [])
    finally:
        rem.contact_sets, cov.monomer_rsa = orig_cs, orig_rsa
        cov.monomer_wcn = orig_wcn

    fams = sorted(df.family.unique())
    # analyse_system calls contact_sets as (ext, con) once per family, in order,
    # then covariates as rsa,wcn,gnm (ext) then rsa,wcn,gnm (con) per family.
    assert len(calls_cs) == 2 * len(fams), len(calls_cs)
    assert len(calls_cov) == 6 * len(fams), len(calls_cov)
    out = {}
    for k, fam in enumerate(fams):
        (re_, se_, ce_), (rc_, sc_, cc_) = calls_cs[2 * k], calls_cs[2 * k + 1]
        assert re_.family == fam and rc_.family == fam
        cv = calls_cov[6 * k: 6 * k + 6]
        assert [c[0] for c in cv] == ["rsa", "wcn", "gnm"] * 2
        out[fam] = FamilyCapture(
            system=system, family=fam, df=df[df.family == fam].copy(),
            ref_e=re_, ref_c=rc_, subs_e=se_, subs_c=sc_, sets_e=ce_, sets_c=cc_,
            cov_e={c[0]: c[1] for c in cv[:3]}, cov_c={c[0]: c[1] for c in cv[3:]})
    return out


def run_all() -> dict[str, FamilyCapture]:
    """{protein_name: FamilyCapture} for the three fitted proteins."""
    res = {}
    for system in SYSTEMS:
        for fam, cap in run(system).items():
            if (system, fam) in PROTEIN:
                res[PROTEIN[(system, fam)]] = cap
    return res


# ---------------------------------------------------------------------------
# helpers shared by the analysis scripts
# ---------------------------------------------------------------------------

def canon_to_resid(sub) -> dict:
    return {c: r for c, r in zip(sub.canon, sub.resids) if c is not None}


def ca_by_canon(sub) -> dict:
    return {c: sub.ca[i] for i, c in enumerate(sub.canon) if c is not None}


def neighbour_count(sub, subs, radius=90.0) -> int:
    cents = np.array([s.centroid for s in subs])
    return int(np.sum(np.linalg.norm(cents - sub.centroid, axis=1) < radius))


def has_shell(sub, subs) -> bool:
    rings = {s.ring for s in subs}
    return (sub.ring - 1 in rings) and (sub.ring + 1 in rings)


def interior(sub, subs) -> bool:
    rings = sorted({s.ring for s in subs})
    return rings[0] < sub.ring < rings[-1]
