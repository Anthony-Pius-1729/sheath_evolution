# Item-by-item coverage — EVB-26-0496

Checked against the verbatim letter in `DECISION_LETTER.md`. Updated 2026-12-07.

**Analysis: complete for all 19 items.** Every requested computation, figure and
documentation change exists; results are in `REVISION_ANALYSES.md`.
**Manuscript text and response letter: written (2026-12-07).** The author chose to
reframe the paper around intermolecular contact number. R1 files are in
`word/revision_R1/` (see its README.md). The "Manuscript text" column below records the
state before that decision; every "pending" entry is now done there.

---

## Reviewer 1

| # | Ask | Analysis | Manuscript text |
|---|---|---|---|
| 01 | ≥3 cutoffs × >1 eligibility; coefficients, CIs, eligible sites, cross-definition correlations | **done**: 20 definitions + lattice-stripped (`a2_definition_sweep.py`) | pending: new supplementary table + Results paragraph |
| 02 | State-specific RSA/WCN/GNM vs state-averaged | **done** (`a3_covariates.py`) | pending |
| 03 | Interface / contact-abundance / burial covariates | **done**, plus contact-density follow-up (`a3_covariates.py`, `a3b_contact_density.py`) | pending: **changes the conclusion** |
| 04 | Residual autocorrelation; block sizes; structure-aware resampling; stop calling intervals dependence-corrected | **done**: Moran's I, blocks 5–40, cluster bootstrap, spatial GLS (`a4_spatial.py`) | pending: wording in Methods, Abstract, Conclusion |
| 05 | Propagate Rate4Site uncertainty | **done** (`r1_05_rate_uncertainty.csv`) | pending |
| 06 | Residual/fitted, influence, leverage, leave-one-region-out | **done** (`a5_diagnostics.py`, FigureS8) | pending |
| 07 | Low-complexity nonlinear form | **done**: 3-df spline + three-level R | pending |
| 08 | Blocked CV, standardization within folds — if claiming predictive value | **done**; result: decline the claim | pending: remove predictive wording |
| 09 | Afp3 variable-site bootstrap: distribution, block stability, OLS explanation | **done** (`BOOTSTRAP_DIAGNOSIS.md`, `boot_diag3.py`, FigureS6) | pending |
| 10 | Map remodeling onto AFP; document reconstruction; reproduced vs unrecovered | **done**: FigureS7 + PDB files; `PROVENANCE_TABLE.md`; audit updated | pending: supplementary table |

## Reviewer 2

| # | Ask | Analysis | Manuscript text |
|---|---|---|---|
| M1 | Bootstrap narrower than OLS | **done**: cause found, corrected everywhere | pending: Table 3, Table S4, Methods |
| M2 | Spatial-cluster bootstrap/permutation, or state the limitation | **done**: Afp3 survives cluster bootstrap; does not survive GLS | pending |
| M3 | Within-state baseline / averaged R_i | **done**: copy baseline, averaging, perturbation, B-factor (`a1_within_state.py`) | pending |
| M4 | Effective independent systems = one; shared contacts | writing only | pending: Abstract + Results |
| M5 | "Not detected / not resolved" for diffocin; no contrast framing; WCN VIF sentence | supported by new data (diffocin turns positive at 5.5–6.0 Å) | pending |
| M6 | "Planned/documented" instead of "prespecified" | logged in `FROZEN_ANALYSIS.md` item 5 | pending: global wording change |
| m1 | Soften R²; "provides evolutionary-rate information" | — | pending |
| m2 | (a) leverage flags on Figure 3; (b) duplicated Figure 3, "Page 41 of 40" | (a) **done**: `figures/Figure3_revised` | (b) pending: fix in the Word file |
| m3 | Execute `run_check.py` | **done**: passed on v1.0.1 | pending: supplementary note |

## Repository housekeeping, done

- `FROZEN_ANALYSIS.md`: dated review-triggered deviation record appended; the original
  text remains a byte-identical prefix.
- `REPRODUCIBILITY_AUDIT.md`, `reproducibility_check/REPRODUCIBILITY_CHECK.md`: dated
  updates appended.
- Overwritten `qc_output/R_afp.csv`, `R_diffocin.csv` restored to the committed,
  manifest-matching copies; the overwritten versions are kept in
  `overwritten_qc_output_backup/`.
- Nothing committed, tagged or pushed. The package manifest still describes v1.0.1. At
  release, run `reproducibility_check/refresh_manifest.py`, then tag v1.1.0.

---

## The decision the text waits on

At the primary definition, adjusting for intermolecular contact density removes the AFP
coefficient (Afp2 0.435 → 0.062, Afp3 0.425 → 0.114). B-factor and spatial GLS also
attenuate it. A residual Afp3 association survives under stricter eligibility and within
density strata. Every measurement and uncertainty check passes.

Whichever framing is chosen, these results must be reported, because Reviewer 1 item 3
asked for exactly this adjustment. What remains open is how far the Abstract,
Conclusion and title move.

## Decision taken (2026-12-07)

Reframe. New title: "Intermolecular Contact Number, Rather Than Contact Remodeling
During Sheath Contraction, Is Associated with Site-Specific Evolutionary Rates in an AFP
System". The planned remodeling analysis stays in full; the contact-number analyses are
post hoc (`FROZEN_ANALYSIS.md` items 7–9). Marked and clean manuscript, supplement and
title page, figures, supplementary data and the point-by-point response are in
`word/revision_R1/`.

## Pre-submission audit (2026-12-26)

Re-checked every item against the built files. Three stale sentences carried over from the
submitted supplement were fixed, because they contradicted the revision: the note that
`run_check.py` was "syntax-checked ... and not executed" (Reviewer 2, minor 3), the claim
that state-specific descriptors "cannot be checked from the tables" and that the analysis
"does not choose states or refit" (Reviewer 1, item 2), and the cutoff-sweep paragraph,
which now points to Table S6 (Reviewer 2, major 3). Two numerical wordings were tightened:
the diffocin sweep sentence (its interval, not its sign, changed at the widest cutoffs) and
the reference-averaging claim in the response letter (exact in AFP; diffocin +0.035 to
+0.007). All seven Word files re-validated. Abstract 296 words, main text 5,936.
