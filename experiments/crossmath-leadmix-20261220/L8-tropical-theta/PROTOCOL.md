# L8 — Tropical theta: tropical certificate for the genus-four endpoint

**Lead**: house-lane L8 (answers/house-lane.md; 2026-12-20)
**Fields mixed**: tropical geometry (tropicalisation of theta divisors:
polyhedral complexes, LP) x algebraic geometry (theta multipliers, polarisation,
Schottky/Thomae relations) x convex optimisation.
**Status**: `open` — pre-registered, not run

## Claim

The lab's genus-four theta line — the HEC g4 theta input gate
(crypto:research/hec_g4_theta_admission_20261118; models p = 31/c16 and
p = 61/c2, F = x^9+x^3+cx+1; 11 admitted kernels; Thomae table (sum P^2, sum
P^4)) and the Kummer theta gate (crypto:research/kummer_theta_20261022) —
carries the standing endpoint/realisation obligation: prove the polarisation
descends through the realised intersection on the actual cover. The tropical
analogue of the theta divisor is a polyhedral complex computable by LP from the
source curve's defining equations; if the tropical theta satisfies the endpoint
parallelogram identity Q(f+g)+Q(f-g) = 2Q(f)+2Q(g) as a tropical divisor class —
a finite combinatorial check over the admitted kernels — the full geometric
endpoint inherits a conditional certificate, the missing piece for the ISO1
transport route (transporting factor-base logs along verified isogeny
morphisms). Barrier attacked: setup cost of the ISO1 route, and the lab's
standing endpoint obligation, where the tropical check is finite and the
geometric proof is not.

## Cheapest discriminating test

On the admission-gate models (p = 31, c = 16; p = 61, c = 2): tropicalise the
recorded Schottky/Thomae data into a tropical theta divisor; check the endpoint
parallelogram identity on the 11 admitted kernels (kernel ledger in
CONTROL.txt); report pass/fail per kernel and the exact obstruction class of
any failure, at the same arc-level granularity as the local probe audits. Lean +
native toolchain of the genus-four project, <=8 GB, <=4 CPU-hours + Lean build.
Signal: identity holds on all 11 kernels => the tropical route to the endpoint
is viable as a conditional certificate; any failing kernel isolates the
obstruction.

## Pre-registered falsifier

A single admitted kernel where the tropical parallelogram fails => the tropical
route is dead as a certificate (or the geometric identity must be repaired
first — a different obligation).

## Merge map

Merges the lab's genus-four theta endpoint project (standing obligation) with
the ISO1 transport route for prime-field IC; independent of L1-L7 (feeds them,
does not compete).

## Prior-art check

Prior batch: twist-covers (relation supply exhausted by the Prym tax;
polarisation transport is a different invariant); AG1 Card 9 (Beauville-Voisin/
CH0 vacuity over finite fields — different class); AG2 Card 18 (Hodge modules/
decomposition theorem — different). Heatmap: "tropical": 0 hits (verified
2026-12-20); the theta records are gate infrastructure (admission), not endpoint
proofs.

## Cost and hardware

<=8 GB, <=4 CPU-hours + Lean build, `exp build`/`exp compute`. The tropical
parallelogram is a conjecture; the endpoint is open; the connection to
prime-field IC complexity is indirect (ISO1 route only; the refuted
yield-invariance records still apply to transported bases).

## Launch

1. Pull the admission-gate records (p = 31/c16, p = 61/c2; 11 kernels).
2. Tropicalise; check the parallelogram identity per kernel at arc granularity.
3. Lean formalisation of any passing identity (standing owner rule).

## Artifacts and evidence

- `answers/house-lane.md` §Lead 8.
- RESULT.md (pending — create when run).
