# B5 — Vélu isogeny tower: characterise ker(phi_6) and run the matched |V| = 64 comparison

**Lead**: B5 / `LEAD-SYN-S2` (`LEADS.md` §B5; `LEAD-B5-RESULT.md`; heatmap record `open`)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` — steps 1-3 run; blocker precisely named

## Claim

The Vélu 2-isogeny chain tower is a `SquareRule` tower (reducible leading form), but its
F_p alphabet collapses (4 vs Kummer's 64 at p = 1,000,193), so no weight-matched LFD
comparison exists without the torsion-coset membership encoding. The orbit-scan and
pullback-recursion characterisations of ker(phi_6) agree at k = 2 and diverge from k = 3;
the order-64 subgroup found is not the chain's kernel.

## Cheapest discriminating test

Characterise `ker(phi_6) ∩ E(F_p)` against a reference. Two options recorded in
`LEAD-B5-RESULT.md`:
1. implement the isogeny with explicit y-maps and verify phi_6(P) = O point by point on a
   small prime, then read off the kernel;
2. use the repo's `two_sylow_search` tower machinery (auxiliary curve + `build_tower`),
   which already produces V = x(R' + <Q>) without a hand-rolled chain — **shorter path,
   matches how ENC-0.2 is actually built**.
Then the same S_3 system on both arms at equal |V| = 64.

## Pre-registered falsifier

If no curve's chain kernel splits completely over F_p within a feasible search, the matched
|V| = 64 comparison stays impossible without the membership encoding; record the search
criterion and its negative scope.

## Cost and hardware

Small-prime compute (Python/Rust); the kernel search criterion ("require 32 kernel x-values")
is a scan over prime curves, cheap.

## Launch

1. Option 2: `exp build -- cargo build --release` the crypto crate if not built, then drive
   `two_sylow_search::build_tower` on the p = 131,713 curve (A0 = 3, B0 = 5394) and compare
   the kernel against the orbit scan.
2. Option 1 fallback: explicit y-maps, point-by-point phi_6(P) = O check.

## Artifacts and evidence

- `b5_kernel_search.py`, `b5_velu_representable.py`, `LEAD-B5-RESULT.md` (copied here).
- Correction log in `LEAD-B5-RESULT.md` (two bugs fixed: point counter, chain recursion order).
