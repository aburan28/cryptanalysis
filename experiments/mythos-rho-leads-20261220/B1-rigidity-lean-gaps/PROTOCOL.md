# B1 — SUBEXP-1 rigidity: close the recorded Lean gaps

**Lead**: B1 / `SUBEXP-1` (`LEADS.md` §B1; `LEDGER.md` §B1; heatmap record `unexamined` ->
resolved by mythos)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `proved + formalized` for the main statement; **open** for the recorded gaps

## Claim

"If a morphism E x E -> G over a finite field vanishes on all F_p-points and its degree is
below a bound, it is zero." Proved (desk note crypto#8052) and the counting engine formalized
in `CryptoLean.Polynomial.VanishingMorphism` (crypto-lean#56, commit 299e5d2df0): 11 theorems,
0 failing, 0 trusted, standard axioms only.

## Cheapest discriminating test

Close the three recorded Lean gaps:
1. the `modByMonic` division step;
2. the Theorem 2 anomaly assembly;
3. the sharp statement (line bundles / theorem of the cube / zero schemes / Hasse — absent
   from the pinned Mathlib).
Then: Conjecture A' (straight-line programs) remains open.

## Pre-registered falsifier

None (proof work): a gap that cannot be closed without new axioms or a new hypothesis is the
negative resolution; record it as such.

## Cost and hardware

Desk/Lean work. `lake build CryptoLean` + `lake env lean --run tools/AuditAxioms.lean
CryptoLean.Polynomial.VanishingMorphism` after each change.

## Launch

Work on branch `research/subexp-vanishing-morphism-lean-20261213` of crypto-lean (PR #56),
one gap per commit, audit after each.

## Artifacts and evidence

- `mythos-run-rho/LEDGER.md` §B1 (statement, audit command, recorded gaps §9 of the note).
- `crypto:research/subexp_vanishing_morphism_20261213/README.md` (crypto#8052).
