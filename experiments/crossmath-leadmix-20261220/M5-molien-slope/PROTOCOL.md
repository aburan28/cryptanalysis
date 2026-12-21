# M5 — Symmetry/monodromy-reduced Semaev slope spectroscopy

**Lead**: Mythos v3 Lead 5 (answers/mythos-v3.md; claude-mythos-5-1) —
MOLIEN-SLOPE
**Fields mixed**: invariant theory (the group Gamma = S_m (semi)direct (E(F_p)[2]^m)_{sum=0}
acts on the fibre of the summation map; Molien series of the invariant ring give
the degree-by-degree size of the quotient system — FGHR did the binary case) x
commutative algebra (Bardet-Faugere-Salvy degree of regularity from Hilbert series;
Lazard: F4 cost is governed by the Castelnuovo-Mumford regularity of the Macaulay
matrices) x Galois/monodromy theory (the decomposition cover E^m -> A^m has
monodromy a subgroup of the wreath product modulo the group law; the first fall
degree is the smallest degree with a nontrivial Gamma-invariant syzygy).
**Status**: `open` — pre-registered, not run

## Claim

Attacks the slope barrier (0.125/bit) directly, in the only direction where
something could move: whether the slope is intrinsic or partly symmetry waste.
Prediction from the Molien/BFS calculation: dividing by |Gamma| lowers the
intercept of fall degree versus bits by ~ log|Gamma| but leaves the slope
unchanged, because the slope is carried by the number of bit variables, which
Gamma does not touch. If that prediction holds for generic j, j = 0, j = 1728, and
full rational E[2] (with Gamma-invariant factor bases built from I union tau(I)),
the lanes Semaev special-j IC, isogenous model with cheapest IC (cheapest =
maximal Gamma), chained x-doubling base (the [2]-quotient is the Gamma-quotient by
the 2-torsion part) and rho on E/Aut collapse to one known constant factor
sqrt(|Aut|)/|Gamma|. The non-zero chance: special-j curves where the monodromy
drops by a factor growing with m, which would show up as a slope change, i.e. a
genuine weak class.

## Cheapest discriminating test

ecdb curves with p from 2^8 to 2^24, four families (generic; j=0 with p == 1 mod
3; j=1728 with p == 1 mod 4; full E[2]), m = 3 and m = 4, bit-encoded interval
base, Gamma-invariant encoding in the Rust F4 tower with the existing fall-degree
slope tracker; also compute the Molien-predicted Hilbert series of the invariant
quotient in Macaulay2/Singular for m = 3 and compare predicted vs observed first
fall degree. Cost: ~ 10-20 core-hours total. Expected signal: intercept shift ~
log_2|Gamma| bits-equivalent, slope within 5% across families.

## Pre-registered falsifier

Slope difference < 5% between special and generic families at m = 3 and m = 4
kills the exponent hope and closes the five lanes to a constant-factor engineering
note. (Slope drop > 15% for any family: switch all compute here.)

## Merge map

Subsumes Semaev special-j IC, isogenous model with cheapest IC, chained x-doubling
base, rho on E/Aut, and provides the instrument for weak-class instrument
calibration and construction normal forms / instruments. Feeds M6 (same harness).

## Cross-references (house lane)

L2 Staircase slope attacks the same barrier by a different transformation (tropical
initial ideals / Hilbert-function invariance) and predicts a possible sparse
staircase; M5 predicts intercept-only shifts under symmetry quotienting. The two
are complementary slope-barrier probes: L2 vs M5 is the key discriminating pair —
if L2 finds a sparse staircase AND M5 confirms slope invariance, the improvement
comes from presentation, not symmetry; if both predict invariance, the barrier is
doubly confirmed and the compute moves to M6.

## Prior-art check

"molien": 0 hits in both corpora (verified 2026-12-21). FGHR (binary case) is
cited, not re-derived. The Gamma-action and invariance of S_{m+1}: theorem.
Molien/BFS prediction of intercept-only effect: heuristic (semi-regularity is not
proved for Semaev systems — that is the point of measuring). Monodromy <-> first
fall degree: conjecture, stated to be falsified. Probability of a slope change: a
few percent.

## Cost and hardware

~10-20 core-hours; `exp compute`. Rust-first: Gamma-invariant encoding in the
existing F4 tower + slope tracker; Macaulay2/Singular for the Hilbert-series
prediction is inherently-CAS work (labelled; the suite covers the measurement arm).

## Launch

1. ecdb lookup: the four j-family panels, m = 3, 4.
2. Run the slope tracker on both encodings; compare intercepts and slopes.
3. Molien-predicted Hilbert series vs observed first fall degree (m = 3).
4. Apply the pre-registered decision; close the five lanes or switch compute here.

## Artifacts and evidence

- `answers/mythos-v3.md` §Lead 5.
- RESULT.md (pending — create when run).
