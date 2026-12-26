# Batched dense pair-table inversion

Status: full panel, analysis, remote readback, and independent full-panel audit complete.
All empirical results are `[pcc:unverified]`. Implementation commit:
`ac920382f589a8bc78f6e136b2002068815aacf0`; draft PR #3721.

## Question and frozen experiment

Does replacing per-pair affine inversions in dense 2-LP pair-table construction with two Montgomery
batches, one per sign, reduce charged work while preserving every point, replay document, rank, and target?
D0BR/P8BR are the reviewed reciprocal baselines. D0BT/P8BT batch generic distinct-x pairs and use the
original addition path for degenerate cases. Public synthetic prime-field curves use 12–26-bit primes,
seeds 11/23/37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, inversion weight 16, a 100,000,000 total-work cap, two
clean repeats, a 120-second CPU cap, and a 2-GiB memory cap. Protocol, seeds, and amendments are frozen.
This is an engineering transfer of an existing generic-pipeline technique, not a novelty claim.

## Results

All 96 cells and 192 invocation slots completed with identical repeat mathematical JSON and replay bytes.
All 48 D0BR/P8BR baselines reproduce exactly. All 46 mutually admitted baseline/batched pairs have
byte-identical replay documents and identical independent-replay work. Admission is 24/22/24/23 = 93.
P8BT is admitted at 26-bit seed 37 while P8BR is censored, one candidate-admitted transition; that cell is
excluded from matched ratios.

| Matched comparison | Wins | Median batched/baseline | Range | Matched aggregate | Saved charged work | Scalar-op ratio | Exact two-sided sign p |
|---|---:|---:|---:|---:|---:|---:|---:|
| D0BT / D0BR | 24/24 | 0.9500464191689258 | 0.896109516729635–0.9760295488280576 | 0.9227077444950098 | 32,778,240 | 1.0 | 1.1920928955078125e-7 |
| P8BT / P8BR | 22/22 | 0.9531253336387373 | 0.9178067620826342–0.9842293009575067 | 0.9338527714512789 | 20,009,312 | 1.0 | 4.76837158203125e-7 |

D0 producer work falls from 287,324,879 to 254,546,639 and field inversions from 8,538,868 to 6,490,228.
P8 paired producer work falls from 201,425,170 to 181,415,858 and field inversions from 6,000,775 to
4,750,193. Scalar operations and independent replay are unchanged in every pair and have zero inversions.

The three censored rows are P8BR/P8BT 126755794/119775666 (26-bit seed 23) and P8BR 102698890 (seed 37).
P8BT seed 37 is admitted at 96,910,090. Descriptive finite fits give D0BR 1.9564822637272365, D0BT
1.9404154901632182, P8BR 1.829886113576733, and P8BT 1.8353874915502517. The P8BT fit includes one
additional rung; all fits are descriptive and establish no asymptotic result.

At sensitivity 0, batching does not save work: removed inversions are free and the added Montgomery
multiplications remain. At sensitivity 32, each removed inversion saves 32 charged equivalents, doubling
the sensitivity-16 savings. Scalar-op ratios are exactly 1.0.

## Correctness and independent review

The exact batch differential covers ordinary distinct-x pairs, nonidentity equal-x inverses, doubling,
left/right infinity, a one-element generic batch, and an empty batch. All 22 end-to-end example tests and
seven analysis tests pass. The end-to-end control requires byte-identical documents, fewer field
inversions, more charged batch multiplications, correct target recovery, 508 table additions, and zero
replay inversions. Independent agent-48 reviewed the arithmetic, charged inversion accounting, insertion
order, arm wiring, and completed differentials before clearing the full ladder.

The independent full-panel audit found no numerical blocker. It freshly replayed every primary document
with zero mismatches: 47,578 relations, 67,234 accounted partial candidates, 258,358 extra terms, 96
targets, and 48,768 table additions, with zero inversions. It reproduced all paired statistics, admission,
the sole transition, and the ordering-control evidence. The report's admission total is 24+22+24+23 = 93.

The Clippy command reaches the library and fails on 42 existing warnings outside this change, including
`--no-deps`. No Clippy pass is claimed. The release example builds successfully with the installed stable
toolchain.

## Ordering failure retained

The first batched implementation inserted entries by sign and produced a two-partial ordering mismatch in
the end-to-end differential. Computing both sign batches before restoring the original `u,v,sv` insertion
order fixed it. The baseline, failed candidate, and corrected candidate documents are retained under
`data/debug-batched-table`; the corrected replay is byte-identical to baseline. All seven ordering-control
objects passed remote readback.

## Evidence and interpretation

Raw run: `research/batched_pair_table_20261226/data/ladder-v1-20261226T142639Z`.
Remote archive: `gs://clyde-frog/artifacts/batched-pair-table-20261226/v1/`.
The combined manifest binds 396 objects totaling 185,884,580 bytes: 390 full-panel objects and six
ordering-control objects. Fresh recursive readback checked all 397 objects including the manifest, with
matching sizes and SHA-256 digests and zero failures; `data/GCS-READBACK.json` is the receipt.

- Results SHA-256: `f85432f3c5fe42b5a3699b6c320eb1f040864fd63f74dafc2d7ebe3bb3a38094`.
- Raw rows SHA-256: `b1bb2ecdf859385ddad43064b2f0c3a3768780e0993226ac6041de9927041519`.
- Artifact manifest SHA-256: `0e5ffb808e08505ab312ed5aedc2265c25b87c8d8d263b6ebb2dd559b8c6ddf5`.

This is a uniform toy full-replay engineering reduction with exact points and replay parity. It is not a
novel relation collector, an asymptotic improvement, a wall-time result, or a sub-rho algorithm. Simultaneous
inversion replaces field inversions with charged multiplications; no setup or relation work is hidden.
