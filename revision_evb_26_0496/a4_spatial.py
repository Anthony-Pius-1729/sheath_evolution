#!/usr/bin/env python3
"""Reviewer 1 item 4 and Reviewer 2 major 2: spatially structured uncertainty.

  1. Moran's I of the regression residuals (and of R_i and rate themselves)
     with C-alpha distance weights, permutation p-values.
  2. Sequence-block sizes 5-40 under the corrected (fixed-scale) estimator.
  3. Structure-aware cluster bootstrap: sites grouped by agglomerative (Ward)
     clustering of C-alpha coordinates into as many clusters as the frozen
     sequence analysis has blocks, half as many, a quarter as many, and six
     ("domain scale"); whole clusters resampled, scale fixed.
  4. Spatial GLS: residual covariance  s2 [(1-eta) exp(-D/phi) + eta I]  on
     C-alpha distance, phi and eta by maximum likelihood over a grid; the
     coefficient's standard error then reflects estimated spatial dependence.

Applied to the primary models and to the S3 variable-site models that both
reviewers single out. Coordinates are those of the extended-state reference
subunit the producer selected (contracted-state coordinates as a check for 1).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from sklearn.cluster import AgglomerativeClustering

import capture as cp
import fitlib as fl

NPERM = 9999
SEED = 20261207
MORAN_RADII = (8.0, 12.0)


def moran(x, W, rng, nperm=NPERM):
    x = np.asarray(x, float) - np.mean(x)
    s0 = W.sum()
    n = len(x)
    I = n / s0 * (x @ W @ x) / (x @ x)
    null = np.empty(nperm)
    for k in range(nperm):
        xp = rng.permutation(x)
        null[k] = n / s0 * (xp @ W @ xp) / (xp @ xp)
    p = (1 + np.sum(null >= I)) / (nperm + 1)
    return float(I), float(p), float(-1.0 / (n - 1))


def band_weights(D, r):
    W = ((D <= r) & (D > 0)).astype(float)
    return W


def spatial_gls(d, D, pred=fl.PRED):
    X = np.column_stack([np.ones(len(d))] + [fl.z(d[p]) for p in pred])
    y = fl.z(d["rate"])
    n = len(y)
    best = None
    for phi in np.concatenate([[1e-6], np.geomspace(2, 80, 40)]):
        for eta in np.linspace(0.0, 1.0, 21):
            C = (1 - eta) * np.exp(-D / phi) + eta * np.eye(n)
            try:
                L = np.linalg.cholesky(C)
            except np.linalg.LinAlgError:
                continue
            Xi, yi = np.linalg.solve(L, X), np.linalg.solve(L, y)
            b = np.linalg.lstsq(Xi, yi, rcond=None)[0]
            r = yi - Xi @ b
            s2 = r @ r / n
            ll = -0.5 * (n * np.log(2 * np.pi * s2) + 2 * np.sum(np.log(np.diag(L))) + n)
            if best is None or ll > best[0]:
                cov = s2 * n / (n - X.shape[1]) * np.linalg.inv(Xi.T @ Xi)
                best = (ll, phi, eta, b[1], float(np.sqrt(cov[1, 1])))
    ll, phi, eta, beta, se = best
    # likelihood at independence (eta = 1) for a likelihood-ratio comparison
    Xi, yi = X, y
    b0 = np.linalg.lstsq(Xi, yi, rcond=None)[0]
    r0 = yi - Xi @ b0
    ll0 = -0.5 * (n * np.log(2 * np.pi * (r0 @ r0 / n)) + n)
    return dict(phi_A=float(phi), nugget=float(eta), beta=float(beta), se=se,
                lo=float(beta - 1.96 * se), hi=float(beta + 1.96 * se),
                lr_vs_independence=float(2 * (ll - ll0)))


def models():
    yield "primary", {p: fl.primary_table(p) for p in fl.PROTEINS}
    s3 = {"afp_Afp2": "sitetable_S3_afp_Afp2_variable_only_afp_Afp2.csv",
          "afp_Afp3": "sitetable_S3_afp_Afp3_variable_only_afp_Afp3.csv",
          "diffocin": "sitetable_S3_diffocin_variable_only_diffocin.csv"}
    yield "S3 variable-only", {p: pd.read_csv(fl.REPO / "results" / f) for p, f in s3.items()}


def main():
    caps = cp.run_all()
    rng = np.random.default_rng(SEED)
    moran_rows, block_rows, clus_rows, gls_rows = [], [], [], []
    for mname, tables in models():
        for prot, d in tables.items():
            c = caps[prot]
            d = d.sort_values("seqres_pos").reset_index(drop=True)
            ca_e, ca_c = cp.ca_by_canon(c.ref_e), cp.ca_by_canon(c.ref_c)
            XYZ = np.array([ca_e[k] for k in d.canon])
            XYZc = np.array([ca_c[k] for k in d.canon])
            D, Dc = cdist(XYZ, XYZ), cdist(XYZc, XYZc)
            o = fl.ols(d)
            resid = o["model"].resid.to_numpy()

            # 1. Moran's I
            for r in MORAN_RADII:
                for coords, DD in (("extended", D), ("contracted", Dc)):
                    W = band_weights(DD, r)
                    if W.sum() == 0:
                        continue
                    for what, x in (("residual", resid), ("R", d.R), ("rate", d.rate)):
                        I, p, EI = moran(x, W, rng)
                        moran_rows.append(dict(model=mname, protein=prot, coords=coords,
                                               radius_A=r, variable=what, n=len(d),
                                               mean_neighbours=float(W.sum(1).mean()),
                                               moran_I=I, expected_I=EI, p_perm=p))

            # 2. sequence blocks, fixed scale
            for bl in (5, 10, 15, 20, 30, 40):
                b = fl.block_ci(d, block=bl)
                block_rows.append(dict(model=mname, protein=prot, block=bl,
                                       n_blocks=int(len(np.unique(fl.seq_blocks(d, bl)))),
                                       lo=b["lo"], hi=b["hi"], width=b["width"],
                                       excludes_zero=bool(b["lo"] > 0 or b["hi"] < 0)))

            # 3. structure-aware cluster bootstrap
            nblk = len(np.unique(fl.seq_blocks(d)))
            for label, k in (("= sequence blocks", nblk), ("1/2 blocks", max(nblk // 2, 4)),
                             ("1/4 blocks", max(nblk // 4, 4)), ("domain scale (6)", 6)):
                lab = AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(XYZ)
                s = fl.group_bootstrap(d, lab)
                lo, hi = np.percentile(s, [2.5, 97.5])
                sizes = np.bincount(lab)
                diam = max(float(D[np.ix_(lab == g, lab == g)].max()) for g in range(k))
                clus_rows.append(dict(model=mname, protein=prot, clustering=label,
                                      n_clusters=k, median_size=float(np.median(sizes)),
                                      max_diameter_A=diam, beta=o["beta"],
                                      lo=float(lo), hi=float(hi), width=float(hi - lo),
                                      excludes_zero=bool(lo > 0 or hi < 0),
                                      frac_positive=float((s > 0).mean())))

            # 4. spatial GLS
            g = spatial_gls(d, D)
            gls_rows.append(dict(model=mname, protein=prot, n=len(d), beta_ols=o["beta"],
                                 se_ols=o["se"], **g,
                                 excludes_zero=bool(g["lo"] > 0 or g["hi"] < 0)))
            print(f"{mname:16s} {prot}: GLS beta {g['beta']:+.3f} "
                  f"{fl.fmt_ci(g['lo'], g['hi'])} phi={g['phi_A']:.1f} nugget={g['nugget']:.2f}",
                  flush=True)

    out = fl.OUTDIR
    M, B, C, G = (pd.DataFrame(x) for x in (moran_rows, block_rows, clus_rows, gls_rows))
    M.to_csv(out / "r1_04_moran.csv", index=False)
    B.to_csv(out / "r1_04_sequence_blocks.csv", index=False)
    C.to_csv(out / "r1_04_r2m2_cluster_bootstrap.csv", index=False)
    G.to_csv(out / "r1_04_r2m2_spatial_gls.csv", index=False)
    pd.set_option("display.width", 250)
    print(M[(M.coords == "extended")].round(3).to_string(index=False))
    print(C.round(3).to_string(index=False))
    print(G.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
