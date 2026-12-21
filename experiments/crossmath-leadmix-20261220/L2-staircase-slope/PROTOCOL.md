# L2 — Staircase slope: tropical initial-ideal prediction of the fall-degree slope

**Lead**: house-lane L2 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: tropical geometry (initial ideals, Newton polytopes, weight-
vector LP) x commutative algebra (Hilbert-Poincare series, solving degree,
regularity) x convex optimisation (LP over tropical weight space).
**Status**: `open` — pre-registered, not run

## Claim

The live slope barrier (ENC-0.1 C-step law d_F = 4 + floor((t-2)/4), 0.125
bits/unknown vs the 0.017-0.066 bits parity band; A3/A4 memory-blocked cells)
has a rigorous invariant underneath: the Hilbert function of R/I_K for the
Kummer ideal I_K. Tropical deformation: for a weight vector w the initial ideal
in_w(I_K) is monomial, has the same Hilbert function, and is read off the
generators' Newton polytopes by LP, not by F4. The slope question becomes a
density question: the standard-monomial (staircase) density of in_w(I_K)
predicts the fall-degree. Payoffs: (i) if some w gives a sparse staircase, the
solving degree drops below the F4 wall — a genuine slope improvement; (ii) the
prediction costs less than the F4 solve it predicts (setup-cost attack). The
invariant also explains why presentation changes cannot move the slope:
bilinear section presentations, chained x-doubling and Macaulay
reparametrisations are invertible linear changes of the same ring, and the
Hilbert function is invariant.

## Cheapest discriminating test

Rust: extend `suite/src/cryptanalysis/f4_fp_tower.rs`/`pkm_criterion.rs` with
an initial-ideal mode (reuse the HornerQuad/QuotDiv reduction machinery to
monomial systems). Cells: the ENC-0.1 d_F ladder cells t = 1..6 already run
(Kummer g*mu_{2^t}, P-224-shape primes, 31-32-bit solving degrees — rerun at
the same cells with the tropical mode), plus the A1 radix-3 cell at |V| = 2^18
if it fits 44 GB. Per cell: (a) measured fall-degree slope (existing slope
tracking); (b) in_w(I_K) at degree-reverse-lex w via LP on the Newton
polytopes; (c) staircase density vs measured slope. <=20 GB, <=8 CPU-hours
under `exp compute`. Signal: staircase density tracks the measured slope within
10% across >=3 ladder levels => invariant real and prediction cheaper than
solve; >30% underprediction => the initial ideal does not capture F4 behaviour
and the lead downgrades to an obstruction.

## Pre-registered falsifier

At the largest runnable cell, computing in_w(I_K) (LP + staircase enumeration)
costs more than 2x the F4 solve time it predicts => the invariant is right but
unusable: dead on setup cost.

## Merge map

Subsumes the invariant role of Sherali-Adams level / MILP nodes (the staircase
is the exact algebraic invariant, read off the Newton polytope instead of
solved). Merges with the S3 no-wrap closedness screen (wrap events = staircase
closures). Makes bilinear section presentation and chained x-doubling base
corollaries (Hilbert invariance) — those two live leads lose their exponent
hope and keep their presentation role.

## Prior-art check

Prior batch: AG47 (sparse resultants — NO-GO on degrees), AG48 (multigraded
Hurwitz forms — NO-GO), CT-3 (norm functionals — different object),
structure-first B Card 2 (eliminant degrees). Heatmap refuted: 9067a2 (PC
refutation degree), 506334 (Nullstellensatz degree), 7b46cc (flattening-rank
floor), e064f5 (rank-drop locus) — all degree invariants; none a Hilbert
function or initial ideal. "tropical"/"initial ideal"/"staircase": 0 hits in
the 304 records and the random-math batch (verified 2026-12-20). The suite
tracks fall-degree slopes but never predicts them from an invariant.

## Cost and hardware

<=20 GB, <=8 CPU-hours, `exp compute`. Rust-first: initial-ideal mode in the
existing tower modules; Hilbert-function invariance under tropical deformation
is a Lean theorem candidate (standing owner rule: formalise when feasible).

## Launch

1. Reuse the ENC-0.1 ladder cells (same instances, same seeds discipline).
2. Implement in_w(I_K) by LP on Newton polytopes for the Kummer generators.
3. Report staircase density vs measured slope per level; apply the
   pre-registered decision.

## Artifacts and evidence

- `answers/house-lane.md` §Lead 2.
- RESULT.md (pending — create when run).
