# C4 / SUBEXP-3 result — scoped, blocked on an unpreserved relation matrix

**Experiment**: `C4-subexp3-correlated-la` (batch `mythos-rho-leads-20261220`)
**Scoping date**: 2026-12-21

## Question (pre-registered in PROTOCOL.md)

Correlated targets (R+jT generation) could give sub-quadratic linear algebra.
Recorded probe: structured Gaussian elimination vs Wiedemann and a
singular-value profile against an Erdos-Renyi null on existing 16-24-bit
relation sets; prior 0.0005; kill: all cells within [0.8, 1.25] x null with
controls detected.

## What exists

- The 16-24-bit relation sets live in the frozen m=2 linear ladder study
  `crypto:research/ic_m2_linear_ladder_20261024/` (rungs n = 17, 19, 23;
  deterministic seed 20261024, engine binary sha256
  `20748d6e12de89f883adc6498ad3e57e31beb74f54eda66743ca46722a17fdfe`,
  source `crypto:examples/ic_m2_linear.rs`).
- The rung JSONs record per-rung **cost summaries only** (ic_relations,
  ic_gauss_xors, timings). **The relation matrices were not preserved** —
  there is no matrix dump in raw/ or anywhere in the study tree.

## Obstruction (named)

The spectral/structured-LA probe needs the relation matrix (rows = relations,
columns = factor-base points). It is not stored; it must be regenerated. The
engine is deterministic under seed 20261024, so regeneration is possible, but
the example binary does not emit the matrix. Concretely, the missing pieces
are:

1. rebuild `ic_m2_linear` from `crypto:examples/ic_m2_linear.rs`
   (exp build), and
2. patch it (or a sibling example) to dump the relation matrix at the rung
   stop point, for n in {17, 19, 23} with seed 20261024, and
3. verify the regenerated rung reproduces the frozen summary (ic_relations,
   ic_gauss_xors counts from the rung JSONs) before trusting the matrix.

Only then can the structured-GE vs Wiedemann comparison and the singular-value
profile run (the LA engines themselves exist — "no new engine" holds for the
solvers, not for the matrix dump).

## Next action

Rebuild + patch + reproduce-summary + dump, then the recorded probe. Until the
dump exists, no kill screen has been exercised; the lead stays `unexamined`.

## Scope limits

- No measurement was run for this experiment on 2026-12-21; this is the scoping
  record required before the first run (corpus rule: claim/test/falsifier
  already on file in PROTOCOL.md).
- The "existing 16-24 bit relation sets" phrase in the heatmap record assumed
  preserved matrices; that assumption is false for this study tree (checked
  2026-12-21: raw/ holds only summaries, logs, run.sh, binary.sha256).