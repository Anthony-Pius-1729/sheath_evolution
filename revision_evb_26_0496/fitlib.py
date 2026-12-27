"""Shared fitting code for the revision analyses.

Everything here follows the frozen specification (FROZEN_ANALYSIS.md) except the
one documented correction: bootstrap standardization is fixed at the original
sample (see BOOTSTRAP_DIAGNOSIS.md). The site filter, occupancy rule, model form
and rate files are those of hypothesis_test.py, imported rather than re-typed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

REPO = Path("/Users/anthony/Documents/sheath_evolution")
sys.path.insert(0, str(REPO))
import hypothesis_test as ht  # noqa: E402

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "results"
OUTDIR.mkdir(exist_ok=True)

BASE = ["rsa", "wcn", "gnm"]
PRED = ["R"] + BASE
SEED = ht.RNG_SEED
NBOOT = ht.N_BOOT
BLOCK = ht.BLOCK_LEN
MIN_OCC = ht.MIN_OCCUPANCY
PROTEINS = ["afp_Afp2", "afp_Afp3", "diffocin"]
LABEL = {"afp_Afp2": "Afp2", "afp_Afp3": "Afp3", "diffocin": "diffocin"}


def z(v):
    v = np.asarray(v, dtype=float)
    return (v - v.mean()) / v.std(ddof=1)


def rates(protein: str) -> pd.DataFrame:
    res, _rcsv, _fam = ht.DATASETS[protein]
    return ht.read_r4s(REPO / res)


def primary_table(protein: str) -> pd.DataFrame:
    return pd.read_csv(REPO / f"results/sitetable_primary_{protein}.csv")


def site_table(protein: str, struct: pd.DataFrame) -> pd.DataFrame:
    """Join an in-domain structural table (needs seqres_pos) to the rate file and
    apply the frozen occupancy rule. Mirrors hypothesis_test.run()."""
    s = struct.dropna(subset=["seqres_pos"]).copy()
    s["seqres_pos"] = s.seqres_pos.astype(int)
    d = s.merge(rates(protein), on="seqres_pos", how="inner", validate="one_to_one")
    return d[d.occupancy >= MIN_OCC].reset_index(drop=True)


def ols(d: pd.DataFrame, pred=PRED, focus="R") -> dict:
    X = sm.add_constant(pd.DataFrame({p: z(d[p]) for p in pred}, index=d.index))
    y = z(d["rate"])
    m = sm.OLS(y, X).fit()
    ci = m.conf_int()
    others = [p for p in pred if p != focus]
    m0 = sm.OLS(y, sm.add_constant(pd.DataFrame({p: z(d[p]) for p in others},
                                                 index=d.index))).fit()
    return {"beta": float(m.params[focus]), "se": float(m.bse[focus]),
            "p": float(m.pvalues[focus]),
            "ci": [float(ci.loc[focus, 0]), float(ci.loc[focus, 1])],
            "r2": float(m.rsquared), "partial_r2": (m0.ssr - m.ssr) / m0.ssr,
            "n": int(len(d)), "model": m}


def _design(d, pred):
    X = np.column_stack([np.ones(len(d))] + [z(d[p]) for p in pred])
    return X, z(d["rate"])


def group_bootstrap(d: pd.DataFrame, groups, pred=PRED, focus="R",
                    nboot=NBOOT, seed=SEED) -> np.ndarray:
    """Resample whole groups with replacement until the original site count is
    reached (truncating the last group), as the frozen block bootstrap does.
    Standardization is FIXED at the original sample."""
    X, y = _design(d, pred)
    j = 1 + pred.index(focus)
    labels = np.asarray(groups)
    blocks = [np.flatnonzero(labels == g) for g in pd.unique(labels)]
    n = len(d)
    rng = np.random.default_rng(seed)
    out = np.full(nboot, np.nan)
    for b in range(nboot):
        idx = []
        while len(idx) < n:
            idx.extend(blocks[rng.integers(len(blocks))])
        idx = np.asarray(idx[:n])
        Xb = X[idx]
        if np.min(Xb[:, 1:].std(axis=0, ddof=1)) == 0:
            continue
        out[b] = np.linalg.lstsq(Xb, y[idx], rcond=None)[0][j]
    return out[~np.isnan(out)]


def seq_blocks(d: pd.DataFrame, block=BLOCK) -> np.ndarray:
    """The frozen sequence blocks. Rows must already be sorted by seqres_pos for
    the draw order to match hypothesis_test.block_bootstrap."""
    return ((d.seqres_pos.to_numpy() - 1) // block).astype(int)


def block_ci(d: pd.DataFrame, pred=PRED, focus="R", block=BLOCK, nboot=NBOOT,
             seed=SEED) -> dict:
    d = d.sort_values("seqres_pos").reset_index(drop=True)
    s = group_bootstrap(d, seq_blocks(d, block), pred, focus, nboot, seed)
    lo, hi = np.percentile(s, [2.5, 97.5])
    return {"lo": float(lo), "hi": float(hi), "width": float(hi - lo),
            "sd": float(s.std(ddof=1)), "n_rep": int(s.size)}


def fmt_ci(lo, hi):
    return f"[{lo:+.3f}, {hi:+.3f}]"
