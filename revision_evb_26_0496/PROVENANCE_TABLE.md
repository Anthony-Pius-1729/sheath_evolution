# Reproduced inputs versus unrecovered historical execution details

Answers the second half of Reviewer 1 item 10. Intended as a supplementary table.
Status as of 2026-12-07; "reproduced" means recomputed from the packaged coordinates
by `reproducibility_check/run_check.py`, executed on release v1.0.1.

## Reproduced from packaged inputs

| Item | Evidence | Agreement |
|---|---|---|
| Eligible structural site sets (84 Afp2, 82 Afp3, 58 diffocin) | `run_check_v1.0.1/run_report.json` | identical sets |
| Remodeling index R_i at every eligible site | same | max abs diff ≤ 8.3e-17 |
| Monomer RSA and WCN (state-averaged) | same | ≤ 2.2e-16 |
| Monomer GNM fluctuation, explicit zero-mode exclusion | same | ≤ 1.1e-13 |
| Reference-subunit selection (Afp2 C#1/A#2, Afp3 D#0/B#0, diffocin g/B) | same, `reconstructed_references.json` | selections reproduce retained measurements |
| Fitted site tables and primary regression coefficients | `revision_evb_26_0496/fitlib.py` validation | site tables rebuilt to ≤ 1.1e-13; OLS coefficients and intervals identical |
| Contact distances to 6.0 Å, hence the full cutoff × eligibility sweep | producer retains distances; `a2_definition_sweep.py` | primary definition reproduces R_i exactly |

## Retained but not recomputed

| Item | Status |
|---|---|
| Homolog retrieval, orthology screening, alignments | retained outputs and decision records; not rerun |
| IQ-TREE topologies and Rate4Site rates (scores and posterior SDs) | retained files, commands and logs; not rerun |
| Structural reconstructions of R2 pyocin and SalCIS | retained measurements only; not reconstructed |

## Not recovered

| Item | Consequence |
|---|---|
| Byte identity of the historical coordinate downloads | packaged mmCIF files are new retrievals; their agreement with the retained measurements is shown, not their identity with the historical bytes |
| Unlogged historical execution trail (candidate reference scores, tie handling, run order) | the reconstructed reference selection is one that reproduces the retained values; the original selection log does not exist |
| Representative monomer chain identities used historically for covariates | inferred from agreement, not from a record |
| Original contact tuples per residue | never serialized; R_i is reproduced from coordinates, not from stored tuples |
| Historical numerical backend (LAPACK build) behind the original GNM pseudoinverse | the explicit zero-mode treatment reproduces the values; the original backend is not identified |
| Complete original Python environment (statsmodels version unrecorded) | `requirements.txt` is a captured record, not a verified lockfile |
| Time-stamped evidence that the analysis plan preceded fitting | repository history begins 2026-10-13, after the fits; the plan is described as "documented", not "prespecified" |
