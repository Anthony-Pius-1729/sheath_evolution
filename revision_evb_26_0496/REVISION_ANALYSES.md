# Revision analyses — results for every reviewer item

EVB-26-0496. All analyses run 2026-12-07 from the packaged coordinates, the retained
rates and the retained site tables; scripts and CSVs are in this folder. β is the
standardized coefficient on R_i; "corrected bootstrap" is the frozen ten-position block
bootstrap with standardization held at the original sample. Everything after the primary
model is post hoc and logged in `FROZEN_ANALYSIS.md` ("Review-triggered revision record").

Robustness overview: `figures/FigureS9.png`, data in `results/robustness_summary.csv`.

---

## Bottom line

The primary result survives every check of **measurement and uncertainty**: corrected
intervals, rate uncertainty, contact definition, reference choice, coordinate noise,
state-specific covariates, influential sites, regions and spatial-cluster resampling.

It does **not** survive the adjustment Reviewer 1 item 3 asks for. Residues with few
intermolecular contacts per state both remodel more (ρ = −0.76) and evolve faster
(ρ = −0.53). Once contact density is in the model, β_R falls from 0.43 to 0.06 (Afp2)
and 0.11 (Afp3), on every functional form tried. Per-residue B-factor attenuates it by
31–49%, and a spatial GLS by 59–83%. In Afp3 a weaker residual association remains under
stricter eligibility and within low- and mid-density strata; in Afp2 nothing robust
remains.

So the data support: *sites that rewire their intermolecular contacts during contraction
evolve faster in AFP, but this is not separable from those sites' low intermolecular
contact density, and it operates mainly at the scale of structural regions.*

---

## Reviewer 2 major 1 / Reviewer 1 item 9 — bootstrap narrower than OLS

**Cause:** re-standardization inside each replicate (`BOOTSTRAP_DIAGNOSIS.md`).
**Corrected intervals:** Afp2 [+0.200, +0.669], Afp3 [+0.214, +0.644], diffocin
[−0.163, +0.273]; S3 variable-site Afp2 [−0.024, +0.521], Afp3 [+0.139, +0.556],
diffocin [−0.304, +0.267]. No interval changes its relation to zero.
With the scale fixed, the block bootstrap is wider than an iid bootstrap for Afp2
(0.469 vs 0.421) and Afp3 (0.429 vs 0.378), as dependence should make it.
**Afp3 variable-site:** excludes zero at all six block lengths 5–40 (widths
0.417–0.486). Slope distributions: `figures/FigureS6`. Afp2 variable-site depends on
block length (includes zero at 10 and 15, excludes it at 5, 20, 30 and 40).

## Reviewer 1 item 5 — Rate4Site uncertainty

2000 draws from the posterior SDs, combined with sampling error in quadrature:
SE grows 9.1% (Afp2), 4.2% (Afp3), 11.0% (diffocin). Intervals: [+0.184, +0.687],
[+0.193, +0.657], [−0.260, +0.329]. `results/r1_05_rate_uncertainty.csv`.

## Reviewer 1 item 1 — contact definition

Five cutoffs (4.0–6.0 Å) × four eligibility thresholds (|union| ≥ 2–5), refitted:

| | β > 0 | corrected bootstrap excludes 0 | fitted n | ρ(R_i, primary R_i) |
|---|---|---|---|---|
| Afp2 | 19/20 | 15/20 | 17–131 | 0.60–1.00 |
| Afp3 | 20/20 | 19/20 | 21–136 | 0.46–1.00 |
| diffocin | 17/20 | 3/20 | 14–98 | 0.26–1.00 |

The Afp2 failures are all at 4.0–4.5 Å with strict eligibility (n = 17–46). Diffocin
becomes positive at 5.5 Å (|union| ≥ 2 and ≥ 3) and at 6.0 Å with |union| ≥ 2
(β 0.22–0.30). The diffocin null therefore depends on the definition, which supports
"not resolved" wording. The lattice-stripped contact identity gives identical R_i.
`results/r1_01_definition_sweep.csv`.

## Reviewer 1 item 2 — state-specific covariates

Extended- and contracted-state covariates agree closely (ρ 0.87–0.998).

| β_R (corrected bootstrap) | Afp2 | Afp3 | diffocin |
|---|---|---|---|
| archived, state-mean | 0.435 [0.200, 0.669] | 0.425 [0.214, 0.644] | 0.035 [−0.163, 0.273] |
| extended-state | 0.419 [0.202, 0.651] | 0.418 [0.210, 0.645] | 0.019 [−0.173, 0.256] |
| contracted-state | 0.467 [0.215, 0.713] | 0.448 [0.219, 0.677] | 0.050 [−0.153, 0.285] |
| both, separately (VIF ≤ 78) | 0.401 [0.082, 0.668] | 0.475 [0.198, 0.804] | −0.025 [−0.299, 0.233] |

This also tests the extended-state-only model that the 2026-10-14 deviation record lists
as untested. `results/r1_02_03_covariate_models.csv`.

## Reviewer 1 item 3 — assembled-interface confounding

| added covariate | Afp2 β_R (bootstrap) | Afp3 β_R (bootstrap) |
|---|---|---|
| assembly burial (SASA buried by neighbours) | 0.489 [0.239, 0.739] | 0.396 [0.196, 0.616] |
| contact abundance, \|C_E ∪ C_C\| | 0.207 [−0.017, 0.440] | 0.261 [0.110, 0.448] |
| interface multiplicity (partner subunits) | 0.246 [0.007, 0.495] | 0.262 [0.080, 0.442] |
| **mean contacts per state** | **0.062 [−0.278, 0.337]** | **0.114 [−0.054, 0.312]** |
| per-residue B-factor | 0.300 [−0.047, 0.606] | 0.218 [−0.122, 0.395] |
| burial + contacts + multiplicity + B-factor | −0.001 [−0.344, 0.338] | −0.022 [−0.335, 0.215] |

**Contact density follow-up** (`a3b_contact_density.py`):
- Contact density explains 61% (Afp2) and 60% (Afp3) of the variance in R_i. Residues in
  the lowest density tertile (1.5–2 contacts per state) have mean R_i of 0.98 and 0.93:
  with so few contacts, almost any change gives R_i = 1.
- Linear, log, per-state and 3-df spline adjustment all give β_R between −0.08 and +0.11
  in AFP.
- Within density tertiles, without parametric adjustment: Afp2 ρ(R_i, rate) is −0.16,
  −0.18 and +0.14 (all p > 0.3). Afp3 is +0.40 (p = 0.04), +0.47 (p = 0.014) and 0.00.
- Across the 20 definitions, adjusted β_R in Afp3 stays positive in 20/20 (0.06–0.55)
  and excludes zero in 9/20, mostly with |union| ≥ 4–5. Those definitions drop the
  small-set extremes. Afp2: 18/20 positive, 2/20 exclude zero.
- Contact density itself predicts rate in all three proteins (β −0.42 to −0.50,
  p ≤ 0.013), diffocin included.

Burial does not attenuate β_R because burial and R_i are almost unrelated (ρ −0.15 to
−0.19). Contact density does, because it is not.

## Reviewer 1 item 4 / Reviewer 2 major 2 — spatial dependence

- **Moran's I**, Cα distance ≤ 8 Å: residuals Afp2 0.13 (p = 0.05), Afp3 0.22
  (p = 0.010), diffocin 0.11 (p = 0.11). R_i itself 0.69 and 0.52 in AFP. Residual
  dependence is present in AFP.
- **Sequence blocks 5–40** (corrected): Afp2 width 0.42–0.48 and Afp3 0.43–0.50, all
  excluding zero; diffocin all include zero.
- **Spatial-cluster bootstrap** (Ward clusters of Cα coordinates; 26 down to 6
  clusters): every AFP primary interval excludes zero, including six domain-scale
  clusters: Afp2 [0.170, 0.714], Afp3 [0.137, 0.767]. The Afp3 variable-site result
  survives at every scale. Diffocin includes zero throughout.
- **Spatial GLS** (exponential residual correlation on Cα distance, fitted by maximum
  likelihood): Afp2 β 0.180 [−0.100, 0.459], range 50 Å; Afp3 β 0.073 [−0.112, 0.259],
  range 66 Å. The likelihood ratio against independence is 14.7 and 43.8. GLS
  estimates the association from local contrasts. Its attenuation means the OLS
  association is carried largely by differences between structural regions.

`results/r1_04_*`.

## Reviewer 1 item 6 — diagnostics

High leverage (h > 2k/n): 6 Afp2, 3 Afp3 and 3 diffocin sites, now circled in
`figures/Figure3_revised`. Removing the 1–5 most influential sites (by Cook's D or
DFBETA) leaves β at 0.45–0.52 (Afp2) and 0.43–0.50 (Afp3). Leaving out any one of 5
sequence segments or 6 spatial clusters gives Afp2 0.32–0.58 and Afp3 0.34–0.49, all
p < 0.025. Residuals are right-skewed (Shapiro p < 0.001 in AFP). Breusch–Pagan p is
0.13, 0.041 and 0.39. The bootstrap and GLS intervals do not rely on normality.
`figures/FigureS8`, `results/r1_06_*`.

## Reviewer 1 item 7 — nonlinearity

Both forms were specified before fitting. The spline is preferred over linear in Afp3
(F p = 0.011, AIC 214.9 vs 219.9) and marginally in Afp2 (p = 0.081). The three-level
form shows where the effect sits: fully remodeled sites (R_i = 1) evolve faster than
fully persistent ones by 0.92 SD (Afp2, p = 0.009) and 1.01 SD (Afp3, p = 0.002).
Partial remodeling is indistinguishable from persistence (−0.03, −0.05). Combined
with the contact-density result, the association is concentrated in low-contact,
fully remodeled sites. Diffocin shows no form (p = 0.63). `results/r1_07_nonlinear.csv`.

## Reviewer 1 item 8 — out-of-sample value

Blocked CV, standardization fitted on training folds only. Against monomer covariates,
adding R_i improves held-out error: Δ predictive R² is +0.27 and +0.23 (Afp2) and
+0.34 and +0.22 (Afp3) across sequence-segment and spatial-cluster folds. But the full
model's held-out R² stays between −0.24 and +0.07, so neither model predicts well.
Against a contact-density baseline, R_i adds nothing (Δ −0.04 to +0.002). **No claim of
predictive usefulness is made.** `results/r1_08_blocked_cv.csv`.

## Reviewer 1 item 10 — mapping and provenance

`figures/FigureS7` maps R_i and rate onto the extended-state reference subunits. PDB
files with R_i or the rate in the B-factor column are in `figures/`. The reproduced
versus unrecovered provenance table is `PROVENANCE_TABLE.md`.

## Reviewer 2 major 3 — within-state baseline

- **Copy baseline.** AFP depositions are symmetry-expanded asymmetric units, so copies
  are identical (0.000 Å internal RMSD) and within-state R_i is exactly 0; subunit
  heterogeneity cannot be measured from them. Contracted copies in end-proximal rings
  differ by 0.04, a lattice-truncation effect. Diffocin's chains were modeled
  independently (0.02–0.25 Å RMSD): within-state R_i is 0.012 extended and 0.107
  contracted, against 0.294 between states.
- **Reference-averaged R_i.** AFP is unchanged (36 and 108 reference pairs give identical
  R_i). Diffocin's averaged R_i correlates 0.95 with the original, β 0.007.
- **Coordinate perturbation** (200 replicates per level). At 0.5 Å RMS, two noisy copies
  of the same state differ by mean R_i 0.17–0.20 (AFP) and 0.13–0.14 (diffocin),
  against 0.55 and 0.29 between states. 46% (Afp2), 51% (Afp3) and 21% (diffocin) of
  sites exceed their own 95th-percentile noise level. Noise accounts for 6.6%, 7.2%
  and 16.9% of the variance in R_i. β_R stays positive in every AFP replicate at every
  noise level, 0.25 to 1.0 Å.
- **Local map quality.** R_i correlates with per-residue B-factor (ρ 0.61 in both AFP
  proteins). See item 3 above for the adjusted coefficients.

`results/r2m3_*`.

## Reviewer 2 minor 3 — `run_check.py`

Executed on release v1.0.1: passed, with agreement ≤ 1.1e-13. `run_check_v1.0.1/`.

## Added after the reframing decision (2026-12-07)

The author chose to reframe the paper around intermolecular contact number. These
analyses were specified after the remodeling results were known and are post hoc
(`FROZEN_ANALYSIS.md`, items 7–9).

### Contact number N_i in place of R_i (`a7_contact_number.py`, `a8_figures_contact_number.py`)

| | Afp2 | Afp3 | diffocin |
|---|---|---|---|
| β_N, corrected block CI | −0.520 [−0.887, −0.301] | −0.509 [−0.779, −0.284] | −0.389 [−0.736, −0.159] |
| partial R² / full R² | 0.239 / 0.309 | 0.217 / 0.267 | 0.128 / 0.232 |
| unadjusted Spearman ρ(N_i, rate) | −0.53 | −0.53 | −0.21 (p 0.12) |
| spatial-cluster bootstrap (6) | [−0.760, −0.300] | [−0.810, −0.213] | [−0.701, −0.109] |
| spatial GLS | −0.350 [−0.582, −0.119] | −0.161 [−0.380, +0.058] | −0.472 [−0.758, −0.187] |
| definitions β_N < 0 / CI excl. 0 (of 20) | 19 / 17 | 20 / 19 | 19 / 12 |
| + B-factor, burial, partners | −0.491 | −0.169 (CI incl. 0) | −0.459 |
| held-out Δ predictive R² (5 segments) | +0.35 | +0.48 | −0.60 |

AFP: robust except to spatial GLS and full assembly adjustment in Afp3. Diffocin:
association only after adjustment for collinear covariates, and it worsens held-out
prediction, so it is not counted as replication. With N_i in the model, adding R_i does
not improve held-out prediction (Δ −0.04 to +0.002).
`results/rev_contact_number_*`, `figures/Figure4`, `figures/FigureS10`.

### OLS versus bootstrap uncertainty, after the correction (`boot_diag4.py`)

The corrected block intervals can still be narrower than OLS. Reason: the classical OLS
SE assumes constant residual variance; an independent-site pairs bootstrap tracks the
HC3 robust SE instead (Afp3 0.098 vs 0.100; Afp3 variable sites 0.115 vs 0.124; classical
0.114 and 0.153). In AFP the block bootstrap is wider than the independent-site one
(0.469 vs 0.421; 0.429 vs 0.385). `results/rev_bootstrap_vs_robust_se.csv`.

### Scripted outputs (`a9_tableS5_shared_contacts.py`)

Corrected Table S5 intervals and AFP shared contacts (71.0% of Afp2 and 68.2% of Afp3
contact identities at fitted sites involve the other protein). `--check` reproduces
both saved files exactly.
