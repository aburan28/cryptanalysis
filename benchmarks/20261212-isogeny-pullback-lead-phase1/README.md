# Lead sweep phase 1: isogeny-pullback factor base vs the registry prime-abscissa baseline

Record: [`../records/20261212T2217Z-isogeny-pullback-lead-phase1.json`](../records/20261212T2217Z-isogeny-pullback-lead-phase1.json).
Study, protocol, seed manifest and the full class census: workspace
`docs/notes/isogeny-factor-base-yield-20261212/` (PR #733); instrument
cryptanalysis PR #2721 (`64b5c9ace`). Claim `PCC-20261212-161f75`
(recompute proof: [`validation/validator_report.json`](validation/validator_report.json),
written by an independent validator with its own code
[`validation/validate.py`](validation/validate.py); every headline
recomputed bit-identically). Standing: whatever `pcc standing` says; until
CI signs a verdict every number here is `[pcc:unverified]`.

| cell | m | S ratio baseline/lead (geomean, 95% CI, 6 pairs) | hit-rate ratio lead/baseline | lead S / rho | baseline S / rho |
|:--|--:|:--|:--|--:|--:|
| bench-prime-16 | 2 | 0.717 [0.692, 0.744] | 0.902 [0.824, 0.987] | 14.19 | 10.18 |
| bench-prime-16 | 3 | 0.590 [0.558, 0.625] | (m = 3 vs m = 2 oracle: not a yield reading) | 17.24 | 10.18 |
| bench-prime-18 | 2 | 0.784 [0.762, 0.804] | 0.937 [0.850, 1.029] | 16.26 | 12.75 |
| bench-prime-18 | 3 | 0.635 [0.612, 0.667] | (same) | 20.09 | 12.75 |

Registry gate: **FAIL** (no m beats the baseline on every instance). The
pulled-back base of the ℓ = 5 (16 bits) / ℓ = 7 (18 bits) neighbour costs
1600 / 3276 field multiplications and 80 / 126 inversions to build and
decomposes no better than the registry base; the transport-invariance
lemma (0 mismatches on 42 neighbours in the study) says it cannot.
Counted S, host this session's 4 vCPU container, no isolation tier; S
reproduces to 0.11% on replay because `ic bench` prices counters by a
per-run nanosecond calibration, every counter bitwise. Raw data S3 upload
blocked: no `aws` CLI in the container (sha256 pins in the record).

Files: `SUMMARY.md`, `verdict.json` (runner output), `lead-sweep-phase1.svg|png`
(paired repeats), `validation/` (validator report, script, byte-identical raw copies).
