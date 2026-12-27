# Revision plan — EVB-26-0496

Decision: revise and resubmit. Revision due **28 December 2026** (21 days from
7 December). AE: Fengjie Sun. Two reviewers: 10 prioritized items from
Reviewer 1, 6 major + 3 minor from Reviewer 2.

The letter is saved verbatim as `DECISION_LETTER.md`. Item-by-item status is
tracked in `COVERAGE.md` — **that file, not this one, is the checklist**.
As of 2026-12-07: 3 items done, 1 partial, 15 planned.

---

## Two things to settle before any analysis

**1. The freeze has to be reopened, explicitly and with a date.**
`INDEX.md:105` states "The computational phase is closed. No further proteins,
regression variants or evolutionary measurements are to be added." The reviewers
require new regression variants and new structural covariates. This is a normal
and expected consequence of peer review, but it must be logged rather than done
quietly. Extend the existing "Retrospective deviation record (added 2026-10-14)"
in `FROZEN_ANALYSIS.md` with a dated entry naming the review as the trigger and
listing every added analysis, and cut a new release (v1.1.0) rather than
altering v1.0.1. Nothing in the revision may change the *primary* model — the
new work is all sensitivity and diagnostics, which keeps the prespecification
intact.

**2. Revise from `word/Manuscript.docx`, not from `MANUSCRIPT.md` or
`manuscript.tex`.** The submitted file was edited directly in Word on 20 October
(conflict and ethics declarations, the 273-word abstract, the affiliation line).
Those edits never went back into the Markdown or TeX sources. Rebuilding from
either source would silently drop them. The journal wants changes highlighted,
so Word is the right working format anyway.

---

## Block A — already answered, needs writing only (1–2 days)

| Item | Status |
|---|---|
| R2 major 1 — bootstrap CI narrower than OLS | **Diagnosed.** See `BOOTSTRAP_DIAGNOSIS.md`. Cause is re-standardization inside each replicate; fixed-scale intervals computed for all six models; no conclusion changes. The iid-vs-block comparison is a direct answer to the reviewer's premise. |
| R1 item 9 — Afp3 variable-site bootstrap | **Closed.** `boot_diag3.py`: slope distribution saved for the requested figure, interval stability across six block definitions, explanation written. Afp3 variable-site excludes zero at 6/6 block sizes. Afp2 variable-site turns out to be block-size dependent — report it. |
| R1 item 5 — propagate Rate4Site rate uncertainty | **Computed.** `rate_std` was already saved. Inflates the SE by 4–11%; conclusions unchanged. |

This block alone answers both reviewers' sharpest statistical objection. It is
worth drafting the response-letter text for it first, because it sets the tone:
a real error, found by re-running the analysis, reported plainly, with no change
to the findings.

## Block B — desk work on the saved site tables (1–2 days)

No new structural or evolutionary computation; everything reads
`results/sitetable_*.csv`.

- **R1 item 6 — regression diagnostics.** Residual-vs-fitted, QQ, leverage,
  Cook's distance, leave-one-region-out refits. **Carry the leverage values into
  Figure 3** — that is the first half of R2 minor 2, and it costs nothing extra
  once these are computed.
- **R1 item 7 — nonlinearity.** Natural spline or LOESS on `R` against rate;
  report whether the linear term suffices.
- **R1 item 8 — blocked cross-validation. Decide first whether to claim
  predictive usefulness at all.** The item is explicitly conditional on that
  claim, and with R² of 0.12–0.23 at n = 50–84 the defensible answer is probably
  to decline it and say so, which closes the item. If you do run it: the
  reviewer requires standardization *within training folds*, which is the
  opposite of the bootstrap fix in Block A. Both are correct — within folds it
  prevents leakage, within bootstrap replicates it rescales the estimand — but
  the revision must say so explicitly, or the two methods paragraphs will look
  contradictory.
- **R2 major 4 — Afp2/Afp3 non-independence.** Wording, but it reaches the
  **Abstract**, which currently presents "both AFP proteins positive" as a main
  finding. State that the effective number of independent systems is one.
  Optionally quantify the overlap in contacting partners as a check.
- **R2 major 5 — diffocin.** Soften to "no detectable association at this sample
  size" and state the VIF situation explicitly rather than in passing.
- **R2 major 6 — "prespecified".** Accept the reviewer's point. The repository's
  own git history starts 2026-10-13, *after* the analysis ran, so it cannot
  serve as time-stamped evidence of prespecification. Use "planned" or
  "documented in advance of fitting" and cite `FROZEN_ANALYSIS.md` by content,
  not by timestamp.
- **R2 minor 1 — R² language.** Soften; R² is 0.12–0.23.

## Block C — recompute from the packaged structures (3–5 days)

All four mmCIFs ship in `reproducibility_check/` (6RBN, 6RC8 extended and
contracted AFP; 8V3X, 8V3Y diffocin), the producer modules are present
(`structural_qc.py`, `remodeling.py`, `covariates.py`, `lattice.py`,
`covariates_zeromode_fix.py`), and biopython 1.88 is installed. This is all
computable for the three fitted proteins. R2 pyocin and SalCIS were never
reconstructed and remain out of scope — say so.

- **R1 item 1 — contact-threshold and eligibility sweep.** `structural_qc.py`
  already sweeps cutoffs for `R` itself; what is new is re-running the
  *regressions* at each cutoff and domain threshold. Note that `sheath_pilot/QC_RESULTS.md`
  already records that the domain threshold matters more than the cutoff
  (AFP 0.59→0.39), so expect this to need honest discussion, not just a table.
  The item also asks for **cross-definition correlations** of R_i and for the
  change in eligible-site counts, not only the coefficients.
- **R1 item 2 — state-specific covariates.** Report RSA/WCN/GNM computed in the
  extended and contracted states separately, against the current state-averaged
  version.
- **R1 item 3 — interface covariates.** Add intermolecular-interface measures to
  the model.
- **R2 major 3 — within-state baseline.** Jaccard between subunit copies *within*
  one state, to establish how much apparent remodeling is reconstruction noise
  rather than contraction. This is the most scientifically valuable of the new
  analyses and should be prioritized within this block.
- **R1 item 10 — structural mapping and provenance.** Two halves. Colour the AFP
  structures by remodeling index (visualization, cheap, improves the paper); and
  edit `REPRODUCIBILITY_AUDIT.md` to separate inputs that were successfully
  reproduced from historical execution details that could not be recovered. The
  second half is documentation, easy to overlook, and is the part the reviewer
  phrased most pointedly.

## Block D — spatial dependence (2–3 days)

- **R1 item 4 / R2 major 2 — structure-aware resampling.** The current blocks are
  contiguous windows of sequence numbering; the reviewers want blocks defined by
  3D proximity. The site tables carry `resid_ext`/`resid_con`, which join to Cα
  coordinates in the packaged CIFs, so this is a short step: cluster sites by
  Cα distance, resample clusters, and report Moran's I on the residuals to
  show whether spatial dependence is present at all.

Reviewer 2 offers an explicit fallback: if the cluster resampling is not
feasible, state plainly in the Abstract and Conclusion that the intervals do not
account for spatial dependence. Reviewer 1 item 4 requires that wording change
regardless of whether the computation is done, so make it either way.

Worth doing after Block C, since the within-state baseline may change how the
residuals should be interpreted.

## Block E — operational (half a day)

- **R2 minor 3 — `run_check.py` has never been executed**, only syntax-checked.
  The reviewer asks for it to be run. Run it, fix whatever it surfaces, and
  record the output.
- **R2 minor 2 — duplicated Figure 3.** The submitted PDF has an overlapping
  duplicate of Figure 3 on a page labelled "Page 41 of 40". Fix in the Word file.
- **Do not commit the working-tree copies of
  `reproducibility_check/qc_output/R_afp.csv` and `R_diffocin.csv`** — they were
  overwritten by a post-verdict diagnostic run and hold GNM values around 1.3e9
  instead of ~3.5. The committed and v1.0.1 copies are correct. Restore them
  from git before any release.

---

## Suggested order

| Days | Work |
|---|---|
| 1–2 | Block A write-up; save the decision letter; open the deviation log |
| 3–7 | Block C (within-state baseline first, then sweeps and covariates) |
| 8–10 | Block D |
| 11–13 | Block B |
| 14–17 | Rewrite `word/Manuscript.docx` with changes highlighted; update tables with fixed-scale intervals |
| 18–19 | Response letter, point by point |
| 20–21 | Block E, release v1.1.0, repackage, resubmit |

The schedule is comfortable. The only item that could expand is Block C's
threshold sweep, if the domain-threshold sensitivity already recorded in the
pilot QC turns out to weaken the headline estimate — in which case the honest
move is to report it as a limitation rather than to search for a threshold that
preserves the result.
