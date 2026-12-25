# L6 — Orbit propagator: equivariant Macaulay CDCL propagator

**Lead**: house-lane L6 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: equivariant machine learning (learned solvers equivariant
under group actions) x representation theory of Z/r (regular representation;
orbit decomposition of clauses and monomials) x SAT/CDCL (clause learning,
propagation) x commutative algebra (Macaulay span).
**Status**: `open` — pre-registered, not run

## Claim

The PDP CNF of the m-term Semaev system over F_p carries a hidden Z/r symmetry:
relabelling the log coordinates permutes solutions, and the target k shifts the
system. The live C5 lead (Macaulay span as CDCL propagator, prior 0.005) learns
clauses over monomials of the Macaulay matrix. The equivariant version learns
clause orbits under the Z/r action: one orbit representative plus stabiliser
codes, shrinking the learned model by a factor of r and generalising across
targets at no extra per-conflict cost. The representation-theoretic constraint
is rigorous (the propagator commutes with the regular representation; orbit
computation is exact linear algebra over Z/r); the learning gain is heuristic.
Barrier attacked: setup cost (propagator construction) and PDP solving degree
(propagation strength per learned clause).

## Cheapest discriminating test

At the C5 kill-screen scale: m = 3 system, B = 8, D = 3; train two propagators
on identical training targets — the C5 baseline (plain Macaulay-span clauses)
and Orbit Propagator (orbit-clauses; orbit sizes from the exact Z/r action on
monomials); measure clauses fired per conflict and field ops per triple on
held-out planted + random targets, under the C5 kill gate (e lower CI >= 0.7,
or >=100x enumeration field ops per triple, kills both arms). Rust in
`suite/src/cryptanalysis/` (hooks into `sat.rs`/`sparse_macaulay.rs`), <=8 GB,
<=4 CPU-hours. Signal: the equivariant arm fires >=1.5x more clauses per
conflict at equal model size and passes the C5 gate => equivariance is a free
generalisation; otherwise the branch is dead.

## Pre-registered falsifier

The C5 recorded kill screen itself: if the equivariant propagator does not beat
the non-equivariant baseline at equal model size (or either arm hits e lower CI
>= 0.7), the whole branch is dead, C5 included.

## Merge map

Subsumes Macaulay span as CDCL propagator (C5/MOON-2): the equivariant
restriction is a strict generalisation at equal cost. Merges with F1 unsupervised
U2 character learning (MOON-8): the feature span is the U2 case; the orbit
propagator is its clause-level analogue.

## Prior-art check

Refuted: MOON-1 (ladder-CNF SAT + clause reuse — no equivariance), MOON-7 (BDD
compressibility), MOON-9 (physics solvers on Semaev QUBO — solver class, not
propagator). Unexamined: fec899 (CDCL slope on direct CNF — measures slope,
does not learn). Prior batch: CT-1 (coend resultant harvesting — algebraic, not
learned). Heatmap: "equivarian", "orbit clause": 0 hits (verified 2026-12-20).

## Cost and hardware

<=8 GB, <=4 CPU-hours, `exp compute`. Rust-first; equivariance constraint and
orbit computation are theorem-grade; the learning gain is heuristic (C5 prior
0.005; expected outcome null to marginal).

## Launch

1. Build at the C5 kill-screen scale; reuse the C5 harness and gate.
2. Train both arms on identical targets; measure per-conflict clause fire and
   field ops per triple.
3. Apply the C5 kill gate to both arms; record the verdict.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 6.
- RESULT.md (pending — create when run).
