# Structural reproduction for the three fitted proteins

Updated 2026-10-14. The supplied reconstruction covers AFP Afp2 and Afp3
(6RBN/6RC8) and diffocin (8V3X/8V3Y). R2 pyocin and SalCIS were not reconstructed.
No retained measurements, rates or regression models are replaced.

## Results and scope

Eligible-site sets agree: 84 Afp2, 82 Afp3 and 58 diffocin positions (224 total).
One eligible Afp3 position fails the primary occupancy criterion, leaving 223 fitted
positions. Remodeling, RSA and WCN agree to numerical precision in the initial
reconstruction. Initial GNM outputs differ substantially at every eligible position.
The supplied family-specific outputs with explicit zero-mode exclusion reproduce
retained GNM values with maximum absolute difference below 1.7e-13.

`verification_report.json` is the current saved-evidence validation report.
`reconstruction_comparison.csv` records the initial comparison, including the GNM
failure. `reconstruction_verdict.json` is the original explanatory report; its
historical numerical-backend interpretation is not established by these outputs.

A Kirchhoff matrix has a constant null mode for each connected component.
`covariates_zeromode_fix.py` excludes eigenvalues at or below 1e-10 times the
maximum before forming the pseudoinverse diagonal. The directly supported finding
is that this treatment reproduces the retained values; the historical LAPACK build
and its handling of small eigenvalues were not recovered. No claim of bitwise
identity across platforms is made. NumPy documents a default relative cutoff of
1e-15 for `pinv` when neither `rcond` nor `rtol` is supplied; the earlier report's
statement of max(M,N)*eps as that default is incorrect. See the
[official NumPy documentation](https://numpy.org/doc/stable/reference/generated/numpy.linalg.pinv.html).

## Verify the saved evidence without reconstructing structures

From the extracted project root:

```sh
python3 reproducibility_check/verify_package.py
```

This uses the Python standard library, verifies the package source/input hashes,
and compares the supplied CSVs against retained measurements. It writes only the
derived verification report. Original producer checksums match the historical
audit. No structure, contact, rate or model is recalculated by this command.

## Optional reconstruction command for independent reuse

```sh
python3 reproducibility_check/run_check.py
```

This requires the scientific dependencies recorded in the project requirements.
It checks the bundled coordinate/source hashes, runs only AFP and diffocin, applies
explicit zero-mode exclusion by default, records compact selected-subunit identifiers
and current Python/library versions, and writes a new directory under `reruns/`.
The preserved producer source is unchanged; the alternative GNM function is injected
only at runtime. No evolutionary pipeline is invoked. The updated wrapper was
inspected and syntax-checked during packaging; it was not executed to repeat the
closed structural reconstruction.

`--gnm-mode historical` instead uses the unmodified pseudoinverse implementation
and may fail the retained-value comparison in the current numerical environment.
`run_check_historical.py` preserves the initial runner verbatim for provenance; it
is not the supported package entry point and depends on the earlier manuscript folder.

## Which saved outputs to inspect

- `qc_output/R_afp.csv` and `qc_output/R_diffocin.csv`: saved reconstructed tables;
  their GNM columns agree with the explicitly corrected family-specific outputs.
- `qc_output_zeromode/R_afp_F1.csv`, `R_afp_F2.csv` and `R_diffocin_F1.csv`: the
  corrected eligible-site outputs used in the saved-evidence verification.
- The combined `R_afp.csv` and `R_diffocin.csv` under `qc_output_zeromode/` also
  agree with those corrected outputs. The initial failing GNM calculation is
  preserved in the comparison summary; a separate per-site copy of that failing
  output is not supplied. The verifier checks the saved tables and distinguishes
  them from the reported initial failure.
- `reconstructed_references.json`: compact E/C subunit keys, ring and azimuth.
- `recovered_identifiers.json`: original verbose selection records.
- `coordinate_inputs.json` and `structures/`: the exact reconstruction inputs,
  source URLs, sizes and SHA-256 hashes. These are newly retrieved coordinates,
  not verified historical download bytes.
- `FROZEN_ANALYSIS_original.md`: byte-identical original specification. The root
  specification appends dated retrospective notes without rewriting that text.
- `package_manifest.json`: checksums for the reconstruction package and its
  required root inputs; excludes itself and the derived verification report.

Reconstructed identifiers demonstrate a selection yielding agreement with retained
measurements. They do not recover the unlogged historical execution trail, candidate
tie scores, representative monomer identities or original contact tuples.

---

## Addendum, 2026-10-14 — why two output files changed after the verdict was written

`qc_output/R_afp.csv` and `qc_output/R_diffocin.csv` have timestamps later than
`reconstruction_verdict.json`, which the Word-package check noted as pre-existing
modifications. The cause is benign and is recorded here so the inconsistency is not
mistaken for tampering.

The cause is three **diagnostic runs of my own**, made after the verdict was written, while
investigating the GNM discrepancy and recovering the reference-subunit identifiers. They are
not part of the Word-package rebuild, whose own record correctly states that it repeated no
graph, eigenspectrum, structural or evolutionary calculation.

Each of the three called `sq.analyse_system(...)` for AFP and diffocin, and
`structural_qc.py` writes `OUT / f"R_{key}.csv"` on every such call (line 421). Two of them
set `sq.OUT` explicitly to `qc_output`; the last — the monomer-connectivity probe — set only
`sq.STRUCT`, leaving `sq.OUT` at the module default, which resolves to the same
`qc_output` directory. Either way the producer rewrote those two files in place. The final
writer ran with the **unmodified** `pinv` GNM, which is why the files still show the
as-written behaviour rather than the zero-mode-corrected values.

Re-checking them against the retained measurements confirms they carry exactly what the
verdict describes:

| | `R_i` max abs diff vs retained | `gnm` max abs diff vs retained |
|---|---|---|
| AFP F1 (Afp2) | 0.00e+00 | 1.319e+09 |
| AFP F2 (Afp3) | 0.00e+00 | 5.309e+10 |
| diffocin F1 | 0.00e+00 | 6.690e+07 |

`R_i` is bit-identical to the retained values and the GNM offsets are the same as-written
`pinv` magnitudes quoted in the verdict, so the archived comparison and the files on disk
agree. No conclusion depends on these two files: the comparison table was computed from the
producer's in-memory frames during the first pass.

---

## Update, 2026-12-07 — the runner has been executed

The statement above that `run_check.py` "was not executed" is superseded. On
2026-12-07 it was run unchanged on a clean `git archive` export of release v1.0.1
(Python 3.13.13, NumPy 2.4.6, pandas 2.3.3, Biopython 1.88). It passed with exit code 0:
identical eligible-site sets (84 / 82 / 58) and maximum absolute differences of
≤ 8.3e-17 (R_i), ≤ 8.3e-17 (RSA), ≤ 2.2e-16 (WCN) and ≤ 1.1e-13 (GNM). Its report and
producer log are archived in `revision_evb_26_0496/run_check_v1.0.1/`.

The working-tree copies of `qc_output/R_afp.csv` and `qc_output/R_diffocin.csv`
described in the addendum above were restored to their committed (manifest-matching)
versions on the same date. The overwritten copies are kept for the record in
`revision_evb_26_0496/overwritten_qc_output_backup/`.
