# Reciprocal RREF normalization

Status: smoke complete; independent review cleared the full ladder. All empirical results are
`[pcc:unverified]`. Implementation commit: `9e7e5084b2042c32fb38b428f35e2f889b7d0e16`; draft PR #3699.

## Question and frozen experiment

Does assigning exact one at the known leading RREF pivot, instead of evaluating `pivot * inverse(pivot)`,
reduce charged scalar work while preserving RREF, rank, target recovery, and width-8 replay documents?
The baseline is D0BC/P8BC from the independently reviewed cancelling lane. D0BR/P8BR differ only at the
leading pivot assignment after computing the same charged inverse. Protocol and seeds are frozen here.

## Controls

All 16 focused quasilinear library tests, 21 end-to-end example tests, and 5 analysis tests pass. Explicit
controls cover pivots `1`, `-1`, generic nonunit pivots, dependent rows, and original/sparse/reduced/signed/
cancelling/reciprocal RREF differential equality. The pre-outcome controls corrected the savings rule:
`{1,-1}` already avoid self-products through existing shortcuts; other pivots save exactly one operation.
`AMENDMENT-20261226.md` records this correction before any experiment outcome.

The full repository clippy command failed on 41 existing warnings outside this change. The rustup shim and
Clippy component subsequently became unavailable. The release example built successfully with the installed
1.99.0 compiler; no scoped Clippy pass is claimed.

## Smoke result

The 12-bit four-arm smoke completed with two clean repeats per cell, exact baseline reproduction, exact
replay-document parity, correct targets, zero replay inversions, and no cap transitions.

| Matched comparison | Baseline work | Candidate work | Saved work | Ratio | Scalar ratio |
|---|---:|---:|---:|---:|---:|
| D0BR / D0BC | 146,435 | 146,430 | 5 | 0.9999658551575784 | 0.9993663667469269 |
| P8BR / P8BC | 383,504 | 383,496 | 8 | 0.9999791397221411 | 0.9995657601910655 |

Raw run: `research/reciprocal_rref_arithmetic_20261226/data/smoke-v1-20261226T125718Z`.
Remote archive: `gs://clyde-frog/artifacts/reciprocal-rref-arithmetic-20261226/v1/`.
The manifest binds 22 raw objects totaling 395,977 bytes; fresh readback passed all 23 objects including
the manifest, with zero failures. Manifest SHA-256 is
`d7159f87157e006c6a4249576867cbe0e2bf706b00af9e45e6e17b28463addb2`.
Analysis SHA-256 is `3d022cf93cb0b5759837884507b59d749d604ee58a6acc6cddeacb38dd11f82d`; raw rows SHA-256
is `91e97881f8367ef52d486e19b3583e5b5716c4f8e087da79f56a9e9f7f873f9b`.

This is one-cell scalar implementation evidence, not scaling evidence, an asymptotic result, a wall-time
result, or a sub-rho algorithm.

Independent agent-48 cleared the arithmetic and wiring, then identified missing-report suppression in the
analyzer. Symmetric candidate/baseline censoring fixes now preserve unrelated admitted comparisons. Seven
analysis tests pass, and the corrected analyzer reproduces the smoke analysis byte-for-byte. The same
reviewer explicitly cleared the full 96-cell ladder at `ee5281f9fa080d2f0378965053c9c07e703fd672`.
