# L3 — Stride calculus: expander stride patterns for the IC relation matrix

**Lead**: house-lane L3 (answers/house-lane.md; 2026-12-20) — the one-month bet
**Fields mixed**: spectral graph theory (expansion / Cheeger gap of the
relation graph) x representation theory of Z/r (Paley/Singer difference sets as
explicit expander stride patterns; characters as the eigenbasis) x numerical/
commutative algebra (displacement rank; Wiedemann vs structured solvers).
**Status**: `open` — pre-registered, not run

## Claim

The relation matrix M (rows = collected relations over factor-base logs, plus
the target log k) is where m = 3 subexponential IC either wins or dies: the SCB
target (prior-batch Card A) needs quasi-linear LA at B ~ r^(1/4), and no
current lane has one. The stride pattern {(a_j,b_j)} of R_j = a_j P + b_j Q
controls two competing invariants of M: (i) additive structure — arithmetic-
progression strides (R_0 + jT, the SUBEXP-3 correlation) give near-low
displacement rank and fast structured solves; (ii) expansion — difference-set
strides (Singer (r^2+r+1, r+1, 1) sets for r = 2^k-1, Paley-type coset patterns
otherwise) make the target-difference multiset an expander in Z/r with every
nontrivial character sum O(sqrt r), by explicit construction and without Weil
input, keeping the relation hypergraph connected so rank grows to full at the
minimum query count (no stuck phase). The lead is the calculus: compute both
invariants across a family of stride patterns (AP, expander, random, hybrid
AP+expander) and find the pattern minimising collection + LA wall time.
Subsumes SUBEXP-3 (AP strides only) and promotes the stride to a controlled
variable. Barrier attacked: linear-algebra cost and the collection stuck phase.

## Cheapest discriminating test

Rust module `stride_calculus.rs` over the `ic_engine.rs`/`pollard_rho.rs`
harnesses. r ~ 2^20 prime-order curve (p scanned or ecdb), B = 2^10, m in
{2,3}; four arms: (A) AP stride R_0 + jT; (B) Singer/Paley expander stride;
(C) random stride; (D) 50/50 hybrid. Per arm: rank-growth curve; empirical
displacement rank of M (standard displacement operator); Wiedemann and
structured-solver wall time on the collected matrix. Controls: planted
log-aligned stride (positive control must fire); matched random null; seed
manifest per docs/experiment-seeds.md. <=16 GB, <=8 CPU-hours. Signal: some
hybrid arm dominates every pure arm by >=2x on the combined metric
(queries x LA time); if all arms sit within 10% on every invariant, stride is
not a lever and the LA cost is density-fixed — dead.

## Pre-registered falsifier

Displacement rank and rank-growth curves within 10% across all four arms on
>=2 curves => stride pattern does not control M's structure: dead (and
SUBEXP-3's premise is confirmed dead with it).

## Merge map

Subsumes correlated targets for sub-quadratic linear algebra (SUBEXP-3/C4):
arm A is its special case; arm D is the new hypothesis. Merges with
relation-graph rank accounting (LEAD-ICE-relation-graph-rank-large-prime, live
engineering): expander strides make per-query rank accounting predictable.

## Prior-art check

Heatmap: "displacement", "Toeplitz", "stride", "Krylov", "Wiedemann",
"minimal polynomial", "block Wiedemann": 0 hits (verified 2026-12-20).
SUBEXP-3 reuses existing 16-24-bit relation sets and never touches stride
design. Prior batch: MG M1/M2/M3 are walk-stage spectral analysis and lower
bounds, not the LA matrix; FA-3 (moment/Hankel correspondence) is extraction
from the walk operator — a different operator (note: FA-3's text names Krylov
methods explicitly; this lead is distinct — it controls the relation matrix,
not the walk operator). Difference sets appear nowhere (0 hits, verified).
Wiedemann appears in the prior batch only as solver-cost references, never as a
stride-design invariant.

## Cost and hardware

<=16 GB, <=8 CPU-hours, `exp compute`. Rust-first: new module under
`suite/src/cryptanalysis/` on the existing harnesses; difference-set
constructions and character-sum bounds are theorem-grade (Lean candidate).

## Launch

1. Weeks 1-2: Rust implementation + the four-arm panel at r = 2^20 (decision
   gate: any arm >=2x on the combined metric).
2. Weeks 3-4: scaling to r = 2^24 and the displacement-rank structured-solve
   arm.
3. Apply the two-sided falsifier; record nulls as closing SUBEXP-3 with a
   measured reason.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 3 + §3 (the one-month bet).
- RESULT.md (pending — create when run).
