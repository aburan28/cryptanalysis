# Batched dense pair-table inversion

Status: smoke complete; independent review cleared the full ladder. All empirical results are
`[pcc:unverified]`. Implementation commit: `ac920382f589a8bc78f6e136b2002068815aacf0`; draft PR #3721.

## Question and frozen experiment

Does replacing per-pair affine inversions in dense 2-LP pair-table construction with two Montgomery
batches, one per sign, reduce charged work while preserving every point, replay document, rank, and target?
D0BR/P8BR are the reviewed reciprocal baselines. D0BT/P8BT batch generic distinct-x pairs and use the
original addition path for degenerate cases. The protocol, seeds, and pre-analysis hash amendment are
frozen here. This is an engineering transfer of an existing generic-pipeline technique, not a novelty
claim.

## Controls

The exact batch differential covers ordinary distinct-x pairs, nonidentity equal-x inverses, doubling,
left/right infinity, a one-element generic batch, and an empty batch. All 22 end-to-end example tests and
seven analysis tests pass. The end-to-end D0BR/D0BT
control requires byte-identical replay documents, fewer field inversions, more charged batch
multiplications, correct target recovery, 508 table additions, and zero replay inversions.

The Clippy command reaches the library and fails on 42 existing warnings outside this change, including
`--no-deps`. No Clippy pass is claimed. The release example builds successfully with the installed stable
toolchain.

## Smoke result

The 12-bit four-arm smoke completed with two clean repeats per cell, exact baseline reproduction, exact
replay-document parity, correct targets, zero replay inversions, and no cap transitions.

| Matched comparison | Baseline work | Candidate work | Saved work | Ratio | Scalar ratio |
|---|---:|---:|---:|---:|---:|
| D0BT / D0BR | 146,430 | 140,382 | 6,048 | 0.9586969883220652 | 1.0 |
| P8BT / P8BR | 383,496 | 377,448 | 6,048 | 0.9842293009575067 | 1.0 |

Both candidates replace 378 pair-table inversions with two charged batch inversions while adding the
required prefix/backward multiplications. Total savings are identical because D0 and P8 use the same pool.

Raw run: `research/batched_pair_table_20261226/data/smoke-v1-20261226T141209Z`.
Remote archive: `gs://clyde-frog/artifacts/batched-pair-table-20261226/v1/`.
The manifest binds 22 raw objects totaling 395,748 bytes; fresh readback passed all 23 objects including
the manifest, with zero failures.

- Analysis SHA-256: `0b5163b325e7a5158e1afb46833fa4859e74d810d9307d85e362651ec3d396d5`.
- Raw rows SHA-256: `3d0853d10a84426e9fbf7fcca0d897e1309512442646411623c33587c9947a23`.
- Artifact manifest SHA-256: `c35b65f1cba3d6318369d42fc311971b6d820dc11b3662d214b598b3f71dd90c`.

This is one-cell engineering evidence, not scaling evidence, an asymptotic result, a wall-time result, or
a sub-rho algorithm. Independent agent-48 reviewed the arithmetic, charged inversion accounting, insertion
order, arm wiring, and the completed inverse/singleton differentials, and explicitly cleared the full
96-cell ladder at `b68a92b9b419d81d82eec8b0a51c3c583709f8a3`.
