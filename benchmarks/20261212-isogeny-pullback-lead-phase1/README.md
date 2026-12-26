# Lead sweep phase 1: isogeny-pullback factor base vs the registry prime-abscissa baseline

Record: [`../records/20261212T2217Z-isogeny-pullback-lead-phase1.json`](../records/20261212T2217Z-isogeny-pullback-lead-phase1.json).
Study, protocol, seed manifest and the full class census: workspace
`docs/notes/isogeny-factor-base-yield-20261212/` (PR #733); instrument
cryptanalysis PR #2721 (`64b5c9ace`). Claim `PCC-20261212-bfea54`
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

Coordinate-input evaluator (AGENTS.md §2): `validation/eval_point.py`
defines `eval_point(E, G, Q)` over `ic bench --prime-curve ... --target-point
QX,QY` (the runner plants nothing, accepts `k` only if `[k]G = Q`, and runs
the matched rho on that same `Q`), checks `[k]G = Q` again with its own
arithmetic, and `--exhaust` runs every nonzero scalar of the 10-bit
P-256-shaped control curve (p = 1019, n = 977, ℓ = 13, size 24, m = 2,
16 rho runs per query) through both arms: 976/976 scalars solved by each arm (0 failures); geometric-mean S 54.7 (baseline) vs 80.0 (lead), 15.9 vs 23.3 over the same-target matched rho, S ratio baseline/lead 0.683, hit rate 0.73 vs 0.69, 314 s wall, binary sha256 6a80f3b8…
(`validation/eval_point_exhaustive.json`). The claim `PCC-20261212-bfea54` pins this script and the exhaustive record
(attestation proofs) beside the validator report; it supersedes the
withdrawn, never-merged `PCC-20261212-161f75` / `-de86d1` (branch commit
`31bd6196b`; withdrawn with the owner's approval, 2026-12-12).

Files: `SUMMARY.md`, `verdict.json` (runner output), `lead-sweep-phase1.svg|png`
(paired repeats, PNG a 64-colour palette under the store threshold),
`validation/` (validator report, script, byte-identical raw copies,
`eval_point.py`, `eval_point_exhaustive.json`).
