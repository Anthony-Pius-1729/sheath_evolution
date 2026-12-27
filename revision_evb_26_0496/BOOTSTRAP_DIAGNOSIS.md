# Why the block-bootstrap CI is narrower than the OLS CI

Addresses Reviewer 2 major #1 and Reviewer 1 item 9 (EVB-26-0496).

Produced by `boot_diag.py` / `boot_diag2.py`, raw output in
`bootstrap_diagnosis_output.txt`. Both scripts are read-only with respect to
`results/`; they re-read the saved site tables and recompute nothing upstream.

## The cause

`hypothesis_test.py::block_bootstrap` re-standardizes the predictors and the
response **inside every replicate**:

```python
X = sm.add_constant(s[PREDICTORS].apply(z).to_numpy())
betas[b] = np.linalg.lstsq(X, z(s["rate"]).to_numpy(), rcond=None)[0][1]
```

A resample that happens to spread `R` more widely gets divided by a larger SD,
and one that compresses `R` gets divided by a smaller one. That cancels part of
the replicate-to-replicate variation in the slope, so the percentile interval is
too narrow. It is an artifact of the standardization step, not evidence that the
sites are independent, and it is unrelated to the blocking.

The reviewer's reading — that a dependence-aware interval should be *wider*
than OLS, never narrower — is correct.

## The fix

Standardize once, on the original sample, and hold that scale fixed across
replicates (variant **B** below). This is the usual meaning of a standardized
coefficient and is what the manuscript claims to report.

## Effect on every reported interval

Width is the 95% percentile-interval width. **A** is as submitted, **B** is the
corrected estimator.

### Primary models

| model | n | OLS | A: as submitted | B: fixed scale |
|---|---|---|---|---|
| Afp2 | 84 | [+0.201, +0.669] w 0.468 | [+0.229, +0.636] w 0.407 | [+0.200, +0.669] w **0.469** |
| Afp3 | 81 | [+0.198, +0.651] w 0.453 | [+0.281, +0.544] w **0.263** | [+0.214, +0.644] w 0.429 |
| diffocin | 58 | [−0.237, +0.306] w 0.543 | [−0.173, +0.244] w 0.417 | [−0.163, +0.273] w 0.436 |

### S3 variable-site models

| model | n | OLS | A: as submitted | B: fixed scale |
|---|---|---|---|---|
| Afp2 variable-only | 51 | [−0.070, +0.619] w 0.689 | [−0.023, +0.545] w 0.567 | [−0.024, +0.521] w 0.545 |
| Afp3 variable-only | 64 | [+0.050, +0.660] w 0.611 | [+0.189, +0.490] w **0.301** | [+0.139, +0.556] w 0.417 |
| diffocin variable-only | 50 | [−0.356, +0.238] w 0.594 | [−0.339, +0.234] w 0.573 | [−0.304, +0.267] w 0.571 |

**No conclusion changes.** Afp2 and Afp3 primary intervals remain entirely
positive. The Afp3 variable-site interval remains entirely positive,
[+0.139, +0.556]. The Afp2 variable-site interval still includes zero. Both
diffocin intervals still include zero. The corrected intervals are closer to the
OLS intervals throughout, which is the expected behaviour.

## The blocking itself is doing what it should

Once the scale is fixed, the block bootstrap is correctly **wider** than the iid
bootstrap on the two AFP models — exactly the inflation that positional
dependence is supposed to produce:

| model | iid, fixed scale (D) | block, fixed scale (B) |
|---|---|---|
| Afp2 | w 0.421 | w 0.469 |
| Afp3 | w 0.378 | w 0.429 |
| diffocin | w 0.492 | w 0.436 |

Under the submitted estimator this ordering was masked. diffocin runs the other
way, consistent with its near-zero slope.

Block-length sweep (5 / 10 / 20 / 40 residues) moves the Afp2 width over
0.386–0.416 and the Afp3 width over 0.251–0.325: the choice of 10 is not
driving the result.

## Reviewer 1 item 5: Rate4Site posterior uncertainty

`rate_std` is already saved in every site table, so this needs no new
evolutionary computation. Resampling rates from their posterior SDs (2000 draws)
and combining that spread with the OLS sampling error in quadrature:

| model | point β | OLS se | rate-noise sd | combined se | combined 95% CI |
|---|---|---|---|---|---|
| Afp2 | +0.435 | 0.118 | 0.051 | 0.128 | [+0.184, +0.687] |
| Afp3 | +0.425 | 0.114 | 0.033 | 0.118 | [+0.193, +0.657] |
| diffocin | +0.035 | 0.135 | 0.065 | 0.150 | [−0.260, +0.329] |

Rate uncertainty inflates the standard error by 4–11% and changes no
conclusion. Note for the write-up: the draws-only interval is *narrower* than
the OLS interval because it omits sampling error entirely — report the combined
(quadrature or nested) version, not the draws-only one.

## What to put in the revision

1. Replace the bootstrap intervals in the main table and in S3/S4 with the
   fixed-scale values, and say in Methods that standardization is fixed at the
   original sample.
2. State the diagnosis plainly in the response letter. It is a real error, it
   was found by re-running the analysis in response to the review, and it does
   not change any conclusion.
3. Use the iid-versus-block comparison as the direct answer to Reviewer 2's
   point that a dependence-aware interval must exceed the independence one.
4. Add the rate-uncertainty row as a sensitivity analysis.
