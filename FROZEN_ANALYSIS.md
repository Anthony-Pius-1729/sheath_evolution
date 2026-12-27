# Frozen analysis specification

**Written and frozen 2026-10-13, before any evolutionary rate was estimated.**
Nothing below may be changed on the basis of a fitted result. Deviations, if any become
unavoidable, are to be appended to §8 with a reason and a date — never silently applied.

**Question.** Does contact-network remodeling during contraction explain site-specific
evolutionary-rate variation beyond solvent accessibility, packing and intrinsic flexibility?

---

## 1. Datasets (fixed)

| protein | alignment | n sequences | structural sites |
|---|---|---|---|
| Diffocin (8V3X entity 1) | `orthology/diffocin_primary.afa` | 33 | 58 |
| AFP Afp2 (6RBN entity 2) | `orthology/afp_sf1_afp2_like.afa` | 27 | 84 |
| AFP Afp3 (6RBN entity 3) | `orthology/afp_sf1_afp3_like.afa` | 31 | 82 |

Each alignment contains its own structural reference as the row `REF`, whose ungapped
sequence equals the PDB SEQRES exactly — verified in
`orthology/primary_alignment_verification.csv`. Reference residue numbering is therefore
mapped to alignment columns without ambiguity, and `R_i` values join on `seqres_pos`.

The diffocin primary set **excludes both *Peptacetobacter hiranonis* copies**
(WP_006439294.1, WP_006440377.1, replicon NZ_CP036523.1), which received two mutually
exclusive positional assignments. The exclusion is justified by unresolved positional
orthology and was decided before any rate was computed. R2 pyocin and SalCIS are excluded
entirely (`R2_FINAL_DECISION.md`, `SALCIS_DECISION.md`).

## 2. Phylogenies (fixed procedure)

Final trees are inferred per dataset with IQ-TREE: ModelFinder (`-m MFP`) over the standard
amino-acid substitution models with rate heterogeneity, full ML branch-length optimisation,
1000 ultrafast bootstrap replicates and 1000 SH-aLRT replicates. The selected model and the
ML tree are recorded in `phylo/<dataset>.{iqtree,treefile,log}`.

The FastTree topologies used during orthology screening are **not** used for rate
estimation.

Selected models (ModelFinder, BIC): diffocin **LG+F+I+G4**, Afp2 **WAG+I+G4**, Afp3
**WAG+I+G4**.

## 3. Rate estimation (fixed)

Rate4Site (Pupko et al. 2002; Mayrose et al. 2004), **empirical Bayes** rates (`-ib`,
16 rate categories), one run per dataset, on each primary alignment with its IQ-TREE
topology supplied as a fixed tree (`-t`) and the reference row named as the query sequence
(`-a REF`) so rates are reported per reference residue. The `.res` output, the log and the
exact command line are archived under `rates/`.

Three implementation facts, recorded because they constrain the analysis:

- **Binary provenance.** No Rate4Site package exists for this platform in conda or pip. It
  was built from the ConSurf-bundled source tree (`rate4site.3.2.source_fast/sourceMar09`,
  Rostlab/ConSurf), which fails to compile under libc++; three pre-C++11 stream idioms were
  patched (`*_errorOut != cerr` → address comparison in `errorMsg.cpp`; `stream == NULL` →
  `!stream.is_open()` in `someUtil.cpp` and `rate4siteOptions.cpp`). The patches touch only
  error-reporting and file-open checks, no numerical code. **The resulting binary
  self-reports version 2.01**, not 3.2; the source directory label and the binary disagree,
  and 2.01 is what is being run. Source and patches are kept under `tools/src/`.
- **Substitution model.** Rate4Site 2.01 implements JTT, WAG, Dayhoff, REV, cpREV and JC
  only — not LG. The model is therefore fixed to **WAG (`-Mw`)** for all three datasets,
  which is the best-fitting *available* matrix by ModelFinder BIC in every one of them
  (diffocin: WAG+F+I+G4 at 32067.46, the best supported alternative to the overall choice
  LG+F+I+G4; Afp2: WAG+I+G4, also the overall choice; Afp3: WAG+F+I+G4, the best supported,
  overall choice WAG+I+G4). The IQ-TREE run therefore supplies the topology and the model
  ranking, and the rate estimation runs under WAG+Γ throughout.
- **Branch lengths.** The IQ-TREE ML topology is fixed, and branch lengths are
  **re-optimised by Rate4Site under its own gamma model** (the default, and the ConSurf
  convention), so that lengths and rates are on one model scale rather than importing
  lengths fitted under a different matrix. The IQ-TREE ML branch lengths are retained
  unchanged in `phylo/*.treefile` for the record.

**Rate direction and normalisation.** Rate4Site reports relative rates with the alignment
mean at 1, where **larger values mean faster evolution**; the sign convention is verified
against the per-site conservation scores in the same output before use. No transformation
is applied other than standardisation. Rates are then **z-scored within each protein**, so
β coefficients are in units of within-protein standard deviations.

Structural sites whose alignment column falls below 80% occupancy are dropped before
fitting; the count dropped is reported per protein.

Occupancy recomputed on the three **final** primary alignments (not on the sets as
screened): diffocin 58/58 sites, minimum occupancy 0.970 on 33 sequences; Afp2 84/84,
minimum 1.000 on 27; Afp3 81/82, minimum 0.742 on 31 — one Afp3 site dropped. These are
the counts the fitted models use (`results/hypothesis_test_primary.json`,
fields `sites_dropped_occupancy` / `sites_fitted`).

## 4. The model (fixed)

Per protein, ordinary least squares across sites:

```
z(r_i) = b0 + bR·z(R_i) + bA·z(RSA_i) + bP·z(WCN_i) + bF·z(GNM_i) + e_i
```

- `R_i` — frozen contact-remodeling score, `sheath_pilot/qc_output/R_*.csv`.
- `RSA_i`, `WCN_i`, `GNM_i` — the **already frozen monomer-based** descriptors in the same
  tables (`rsa`, `wcn`, `gnm` columns). Monomer, extended state, as frozen. No selection
  among extended-state, contracted-state or averaged variants.
- All predictors and the response are z-scored **within protein**.

**The primary scientific quantity is `bR`** — three protein-specific estimates, reported
separately. No pooled or meta-analytic estimate is the primary result.

Fixed exclusions: no interaction terms, no nonlinear terms, no variable selection, no
additional covariates. Four predictors plus intercept, on 58–84 sites.

## 5. Uncertainty (fixed)

Sites in a protein structure are spatially dependent, so independent-site OLS intervals
understate uncertainty. Both are reported, and the second is the one interpreted:

1. OLS 95% CI, labelled as assuming independent sites.
2. **Spatial block bootstrap**, 10,000 resamples, blocks defined by contiguous runs of
   reference residue numbering of fixed length 10, resampled with replacement to the
   original site count. Block length and replicate count are fixed here and are not tuned.

Reported per protein: `bR`, its OLS CI, its block-bootstrap CI, the partial R² of `R_i`,
and the model R². Variance inflation factors for the four predictors are reported as
descriptive collinearity information.

## 6. Prespecified sensitivity analyses (the complete list)

1. **Diffocin as screened** — the 35-sequence frozen set including both *P. hiranonis*
   copies.
2. **Diffocin collinear-frame set** — the 66-sequence set (`diffocin_collinear_frame.afa`),
   requiring a new IQ-TREE run and a new Rate4Site run under the same specification.
3. **Afp2 invariant sites** — the fit with and without its invariant structural sites, which
   carry no substitution information.
4. **Occupancy threshold** — structural sites at ≥50% instead of ≥80% column occupancy.

Nothing else. No additional sensitivity analysis may be introduced after seeing `bR`.

Sensitivity runs follow this specification unchanged, including the fixed WAG+Γ rate model.
Recorded for the record: ModelFinder selected **Q.PFAM+F+G4** for both diffocin sensitivity
alignments (as screened, and collinear frame), a family Rate4Site 2.01 does not implement;
their topologies therefore come from a model the rate estimation does not share, exactly as
for diffocin's primary LG+F+I+G4 topology.

## 7. Interpretation rules (fixed in advance)

- The result is reported in whichever direction it falls, including a null.
- Any conclusion is scoped to **three proteins from two systems** (AFP and diffocin). AFP
  Afp2 and Afp3 come from the same loci in the same genomes and are **not independent
  system-level replicates**.
- Concordance across the three proteins is described as consistency, not as a tested
  cross-system generalisation.
- No claim is made about contractile injection systems in general.

## 8. Disclosure, and deviations

**Prior exposure.** A Spearman correlation between alignment-column entropy and frozen `R_i`
at the 143 R2 pyocin structural sites was computed earlier as an alignment diagnostic:
ρ = 0.32 (narrow set), 0.33 (wide set). It is not covariate-adjusted and is not a rate
estimate, but it is outcome-adjacent and it has been seen. The analysis specified here is
prespecified **from this point forward**; it is not independent of prior sequence-variability
observations and must not be described as such. R2 pyocin, the protein in which that
correlation was computed, is not in any dataset above.

**Deviations from this specification:** none at the time of freezing.


---

## Retrospective deviation record (added 2026-10-14)

The original frozen specification above is preserved byte-for-byte; the statement that
no deviations were known applies to the time of freezing. The original file and checksum
are retained in `reproducibility_check/FROZEN_ANALYSIS_original.md` and the package manifest.

1. **Covariate state (discrepancy recorded 2026-10-13).** Section 4 specified
   extended-state monomer covariates. Retrospective auditing found that the producer
   computes descriptors separately on extended and contracted representative monomer
   chains, then averages available values (`np.nanmean`, structural_qc.py line 320).
   The retained models therefore condition on state-averaged descriptors. This is an
   implementation departure; an extended-state-only adjusted association has not
   been tested, and no model was refitted to resolve the discrepancy.
2. **GNM numerical reproduction (2026-10-14).** The initial reconstruction with the
   archived `np.linalg.pinv` implementation did not reproduce the retained GNM values.
   Explicit exclusion of Kirchhoff eigenvalues at or below 1e-10 times the maximum
   reproduced the retained values at all 224 eligible positions of AFP Afp2, Afp3
   and diffocin, with maximum absolute difference below 1.7e-13. This establishes
   numerical agreement with the supplied zero-mode treatment; it does not identify
   the historical LAPACK build or its eigenvalue handling. Original producer files,
   structural measurements, rates and fitted models remain unchanged. See
   `reproducibility_check/REPRODUCIBILITY_CHECK.md`.

---

## Review-triggered revision record (added 2026-12-07)

Trigger: decision letter for manuscript EVB-26-0496 (Evolutionary Bioinformatics),
received 2026-12-07, verbatim in `revision_evb_26_0496/DECISION_LETTER.md`. Everything
above remains unchanged. The primary datasets, rates, site tables, model form and point
estimates are not altered by anything below. Code, outputs and the item-by-item status
are in `revision_evb_26_0496/` (`COVERAGE.md` is the checklist).

3. **Bootstrap standardization (implementation correction).** `block_bootstrap` in
   `hypothesis_test.py` re-standardized predictors and response inside every replicate.
   That rescales each replicate's slope and makes the percentile interval too narrow
   (narrower than OLS for Afp3, 0.263 vs 0.453). Section 5's estimand is the standardized
   coefficient of the fitted sample, so the revision holds standardization fixed at the
   original sample. Block definition, replicate count and seed are unchanged. With the
   correction, every interval reported as excluding or including zero still does so.
   Diagnosis: `revision_evb_26_0496/BOOTSTRAP_DIAGNOSIS.md`.
4. **Post hoc analyses requested by the reviewers.** Section 6 closes the list of
   sensitivity analyses. The analyses below were added at the reviewers' request after
   the primary results were known. They are labelled post hoc wherever they are
   reported, they do not replace the primary result, and each is reported in full
   whichever way it falls:
   - contact cutoff (4.0–6.0 Å) × eligibility (|union| ≥ 2–5), regressions refitted
     (Reviewer 1, item 1);
   - extended-state, contracted-state and both-state monomer covariates (Reviewer 1,
     item 2). This tests the extended-state-only model that deviation 1 above records
     as untested;
   - assembly burial, contact abundance, interface multiplicity and per-residue B-factor
     as added covariates (Reviewer 1, item 3; Reviewer 2, major 3);
   - Moran's I, sequence blocks of 5–40, spatial-cluster bootstrap and spatial GLS
     (Reviewer 1, item 4; Reviewer 2, major 2);
   - propagation of Rate4Site posterior SDs (Reviewer 1, item 5);
   - leverage, Cook's distance, influential-site removal and leave-one-region-out refits
     (Reviewer 1, item 6);
   - a 3-df natural spline in R and a three-level R (0 / partial / 1), both specified in
     `a5_diagnostics.py` before fitting (Reviewer 1, item 7);
   - blocked cross-validation with standardization fitted on training folds only
     (Reviewer 1, item 8);
   - copy-to-copy within-state Jaccard, reference-averaged R_i, and coordinate
     perturbation at 0.25 / 0.5 / 1.0 Å RMS (Reviewer 2, major 3).

   Two follow-ups were added after the first adjusted fits, to check whether an
   attenuation depended on one specification: `a1b_bfactor_detail.py` (B-factor of each
   map separately) and `a3b_contact_density.py` (contact density on linear, log,
   per-state and spline scales, within tertiles, and across all 20 contact definitions).
   They are reported as follow-ups, not as planned analyses.
5. **Wording.** This repository's history begins on 2026-10-13, after the primary fits,
   so it cannot time-stamp this specification. The revised manuscript therefore calls
   the analysis "planned" or "documented before fitting" rather than "prespecified",
   and section 8's disclosure of prior exposure stands as written.
6. **Reconstruction runner executed (2026-12-07).** `reproducibility_check/run_check.py`,
   previously only syntax-checked, was run on a clean export of release v1.0.1. It
   passed: identical eligible-site sets for all three proteins, and maximum absolute
   differences of at most 1.1e-13 (GNM) and 2.2e-16 (R, RSA, WCN). The report is in
   `revision_evb_26_0496/run_check_v1.0.1/`.

7. **Contact-number analyses and reframing (later on 2026-12-07).** The follow-up in
   item 4 (`a3b_contact_density.py`) showed that adjusting for intermolecular contact
   number N_i = (|C_E| + |C_C|)/2 removes the AFP remodeling coefficient (Afp2 0.435 to
   0.062, Afp3 0.425 to 0.114). After seeing this, the author chose to reframe the
   manuscript around contact number. N_i was then analyzed as the focal predictor in
   place of R_i (model C) and alongside it (model CR), with the same monomer covariates,
   in `a7_contact_number.py`: corrected block bootstrap, rate-posterior propagation, log
   form, the 20 contact definitions (2,000 replicates each), variable sites, added
   B-factor / burial / partner multiplicity, influence and leave-one-region-out refits,
   spatial-cluster bootstrap, spatial GLS, Moran's I and blocked cross-validation.
   Figures: `a8_figures_contact_number.py` (Figure 4, Figure S10). Every contact-number
   result was specified after the remodeling results, including the attenuation, were
   known. They are post hoc and hypothesis-generating; the manuscript says that contact
   number needs confirmation in an independent system. Diffocin's contact-number
   association, which appears only after covariate adjustment and worsens held-out
   prediction, is not counted as replication. The planned remodeling analysis is still
   reported in full as the planned result.
8. **Bootstrap versus robust standard errors (diagnostic).** `boot_diag4.py` compares
   the classical OLS standard error, HC0/HC3 robust standard errors and an
   independent-site pairs bootstrap (fixed scale, 10,000 replicates, seed 20261013) to
   explain why corrected intervals can remain narrower than OLS intervals (Reviewer 1,
   item 9). The independent-site bootstrap SD tracks HC3; the remaining difference is
   heteroscedasticity, not dependence. No reported estimate changes.
9. **Scripted outputs.** `a9_tableS5_shared_contacts.py` regenerates two files first
   computed inline: the corrected Table S5 intervals (the eight archived sensitivity
   specifications refitted from their saved site tables with the corrected bootstrap)
   and the share of AFP contact identities involving the other AFP protein (Reviewer 2,
   major 4). Its `--check` mode reproduced both saved files exactly.
