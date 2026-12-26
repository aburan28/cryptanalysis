# Reciprocal RREF normalization

Status: full panel, analysis, remote readback, and independent full-panel audit complete.
All empirical results are `[pcc:unverified]`. Implementation commit:
`9e7e5084b2042c32fb38b428f35e2f889b7d0e16`; draft PR #3699.

## Question and frozen experiment

Does assigning exact one at the known leading RREF pivot, instead of evaluating `pivot * inverse(pivot)`,
reduce charged scalar work while preserving RREF, rank, target recovery, and width-8 replay documents?
D0BC/P8BC are the reviewed cancelling baselines. D0BR/P8BR compute the same charged inverse and differ only
by assigning exact one at the leading column. Public synthetic prime-field curves use 12–26-bit primes,
seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight 16, a 100,000,000 total-work cap, two
clean repeats, a 120-second CPU cap, and a 2-GiB memory cap. Protocol, seeds, and pre-outcome amendments
are frozen here.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0BC/P8BC baselines reproduce exactly. All 46 admitted baseline/reciprocal pairs have byte-identical
replay documents and identical independent-replay work. Admission is 24/22/24/22, with no transitions.

| Matched comparison | Wins | Median reciprocal/baseline | Range | Matched aggregate | Saved charged work | Scalar-op ratio | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|---:|
| D0BR / D0BC | 24/24 | 0.9999937762772406 | 0.9999388990723769–0.999998375927947 | 0.9999971043407175 | 1,228 | 0.9999560443194961 | 1.1920928955078125e-7 |
| P8BR / P8BC | 22/22 | 0.9999887859577472 | 0.9999384574599026–0.9999982072716102 | 0.9999964925349093 | 1,061 | 0.9999425336787306 | 4.76837158203125e-7 |

D0 scalar operations fall from 27,937,231 to 27,936,003 while producer work falls from 287,326,107 to
287,324,879. P8 scalar operations fall from 18,462,988 to 18,461,927 while producer work falls from
201,426,231 to 201,425,170. Independent replay is unchanged in every pair and has zero inversions. Every
total-work saving equals the scalar-operation saving exactly.

The four censored rows are P8BC/P8BR 126755949/126755794 (26-bit seed 23) and 102699051/102698890 (seed 37).
Descriptive finite fits give D0BC 1.9564701755471503, D0BR 1.9564822637272365, P8BC 1.829875141371551,
and P8BR 1.829886113576733. These fits establish no asymptotic result.

## Correctness and independent review

Explicit controls cover pivots `1`, `-1`, generic nonunit pivots, and dependent rows. Six-path RREF
differential controls compare original, sparse, reduced, signed, cancelling, and reciprocal pivots,
right-hand sides, independence, rank, and solutions. All 16 focused quasilinear library tests, 21 example
tests, and seven analysis tests pass. The end-to-end control requires byte-identical documents, equal scalar
and total-work savings, correct target recovery, 508 table additions, and zero replay inversions.

Pre-outcome controls corrected the savings rule: `{1,-1}` already avoid self-products through existing
unit and signed-negation paths; other independent pivots save exactly one operation. Independent agent-48
cleared the arithmetic and wiring, then required symmetric candidate/baseline missing-report censoring and
a collision-safe resume. The corrected analyzer reproduces the smoke analysis byte-for-byte.

The independent full-panel audit found no scoped blocker. It freshly replayed every primary document with
zero outcome or counter mismatches: 47,578 closed relations, 67,234 accounted partial candidates, 258,358
extra terms, 96 targets, and 48,768 = 96 × 508 actual width-8 table additions, with zero replay inversions.
It reproduced all admission, censoring, baseline, arithmetic-delta, paired-statistic, and interruption
checks and confirmed that every total-work saving equals the scalar-operation saving exactly.

The full repository clippy command failed on 41 existing warnings outside this change. The rustup shim and
Clippy component subsequently became unavailable. The release example built successfully with the installed
1.99.0 compiler; no scoped Clippy pass is claimed.

## Interruption and recovery

The initial outer task timed out after 90 complete cells and 180 complete invocations. One additional D0BR
cell had a complete first invocation but no repeat or row; five cells were unstarted. Its original log and
replay are preserved as `b26-s23-d0br.interrupted.{log,replay.json}` with SHA-256 bindings in
`INTERRUPTION.json`. Independent review verified those hashes and cleared a guarded resume. The resume
skipped only the 90 complete cells, refused every pending-file collision before manifest mutation, and ran
all six missing rows with two fresh invocations each. No completed row was overwritten.

## Evidence and interpretation

Raw run: `research/reciprocal_rref_arithmetic_20261226/data/ladder-v1-20261226T131218Z`.
Remote archive: `gs://clyde-frog/artifacts/reciprocal-rref-arithmetic-20261226/v1/`.
The manifest binds 393 raw objects totaling 188,405,374 bytes: the 390 full-panel objects plus the
interrupted log, replay, and interruption receipt. Fresh recursive readback checked all 394 objects
(including the manifest), with matching sizes and SHA-256 digests and zero failures; `data/GCS-READBACK.json`
is the receipt.

- Results SHA-256: `94ed01d414b04c9a00f2bf3b65dcaa18db9c27c4b64c798a7ede8acb337bcdad`.
- Raw rows SHA-256: `3e0ca49ba9e08e00e6593c994e976de9b8b324a66e025eda21bdd2538b7b7ee1`.
- Artifact manifest SHA-256: `3c1ca0af8fdf6117b79047cdae0a33b6707ed9e4787bf6137f6462b0ad20db85`.

This is a uniform toy scalar-implementation reduction with exact RREF and replay parity. It is not a novel
relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. Reciprocal pivot
assignment removes actual scalar multiplications and their charges; no work is moved to another counter.
