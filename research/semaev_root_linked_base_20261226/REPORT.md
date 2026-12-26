# Semaev root-linked factor base

Status: smoke complete; full ladder awaits independent algebra and replay review. All empirical results are
`[pcc:unverified]`. Implementation commit: `7f40f15520e15863ebe4a34dcac0261a66b92d17`; draft PR #3738.

## Question and frozen experiment

Does selecting factor-base points by Semaev root links improve full charged recovery against batched
D0BT/P8BT? Candidate points are the first 2B valid curve points. Each unordered pair contributes to scores
when a quadratic root remains inside that pool. The B highest-scoring points are selected with lower-x tie
breaks and ascending-x reconstruction. All S3 evaluation, discriminants, roots, denominator inversions,
scoring, and selection are charged. Target scalars and base logarithms are never used.

## Controls

The construction is deterministic, returns distinct on-curve points, and rebuilds a complete index. All 23
end-to-end example tests and seven analysis tests pass. Noncanonical bases and pools are ingested as
coordinates with on-curve and duplicate checks; canonical replay and its counters remain unchanged. Full
recovery and width-8 independent replay succeed with zero inversions and 508 table additions.

Clippy reaches the library and fails on existing warnings outside this change. No Clippy pass is claimed.
The release example builds successfully with the installed stable toolchain.

## Smoke result

The 12-bit four-arm smoke completed with two clean repeats per cell, exact baseline reproduction, full rank
and target recovery, and independent replay validity. The selected base changes relation coefficients and
independent-replay work, so baseline document identity is not required.

| Matched comparison | Baseline work | Candidate work | Ratio | Saved work | Scalar ratio |
|---|---:|---:|---:|---:|---:|
| D0BL / D0BT | 140,382 | 147,128 | 1.048054593893804 | -6,746 | 0.7769464874461071 |
| P8BL / P8BT | 377,448 | 187,986 | 0.4980447637820309 | 189,462 | 0.6797176215042086 |

D0BL is more expensive despite fewer scalar operations. P8BL recovers at approximately half the incumbent
work in this cell. This is one-cell evidence, not a uniform result or scaling claim.

Raw run: `research/semaev_root_linked_base_20261226/data/smoke-v1-20261226T152354Z`.
Remote archive: `gs://clyde-frog/artifacts/semaev-root-linked-base-20261226/v1/`.
The manifest binds 22 raw objects totaling 329,682 bytes; fresh readback passed all 23 objects including
the manifest, with zero failures.

- Analysis SHA-256: `174fe4229ccb36f8b2027019a7fef017b56d5472c6d650008a4fead61ab1d636`.
- Raw rows SHA-256: `8ed534fe9e7d8a2c268bc9e1d42e711628d4d0a21a645341d832a722912e824a`.
- Artifact manifest SHA-256: `9ea3ea113690f4a3b3a96c95fa45a9a512e95d30d01fc6b98e9e5c8392d3f0a4`.

The next gate is independent algebra and replay review before the full 96-cell ladder. No asymptotic,
wall-time, or sub-rho claim is made.
