# Pre-registered Predictions: LHW-POLYMEM-COLLISION-20261222

Frozen prior to implementation and measurement (`2026-12-22`). All quantitative expectations below are pre-registered hypotheses, not measurements.

## P1 — Exact Blind Recovery
All three solvers (`lhw_polymem_rho`, `lhw_mitm_reference`, `cyclefree_pollard_rho`) achieve `100%` exact blind recovery (`270/270` targets across the `9` cells, plus `30/30` A/A replicate targets).

## P2 — Falsifier Verdict (Expected: FALSIFIED)
In a constant-memory (`< 10` dynamic stored entries) Floyd collision walk over `L_0 = {[a]G : wt(a) = w_1}` and `L_1 = {Q - [b]G : wt(b) = w_2}`, each walk terminates at a birthday collision after `O(sqrt(|L_0| + |L_1|))` steps. Because `|L_0 ∩ L_1| = C(w, w_1)` is small relative to `|L_0| + |L_1|`, the vast majority of collisions are useless same-side collisions requiring a salt restart. Therefore:
- We predict `lhw_polymem_rho` **keeps `< 10` dynamic stored entries** across every cell,
- We predict `lhw_polymem_rho` **FAILS** the median step threshold `<= 2.5 * sqrt(C(m, w))` on the focal cells `(m, w) in {(20, 4), (20, 5), (24, 4), (24, 5)}`, showing a super-linear inflation ratio that grows with `m` and `w`.

## P3 — Low-Weight Advantage Over Generic Pollard Rho
Both `lhw_mitm_reference` and `lhw_polymem_rho` should use fewer median steps and fewer `F_p` operations than `cyclefree_pollard_rho` across all cells on `p >= 2^25` (where generic Pollard rho scales as `O(sqrt(r))` with `sqrt(r) ~ 5,793`), except possibly at the largest `(m=24, w=6)` cell where `lhw_polymem_rho`'s restart inflation may rival or exceed generic rho.

## P4 — MITM Memory vs Polymem Memory Tradeoff
`lhw_mitm_reference` achieves low step ratios near `sqrt(C(m, w))` (within a constant factor from random balanced partition trials `C(m, w) / (C(m/2, w_1) * C(m - m/2, w_2))`), at the cost of `C(floor(m/2), floor(w/2))` dynamic table entries (growing from `28` at `(16, 4)` to `220` at `(24, 6)`).

## P5 — A/A Replicate Determinism
Re-running `(m=20, w=5)` with the identical seed schedule produces zero differences in recovered scalars, step counts, restarts, same-side collisions, peak memory entries, and `F_p` op counts.

## P6 — Formal Lean 4 Bounds
Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proves `[pcc:unverified]`:
1. Split-weight binomial bound: `C(m_1, w_1) * C(m_2, w_2) <= C(m_1 + m_2, w_1 + w_2)` (instantiated to `m_1 = m / 2`, `m_2 = m - m / 2`, `w_1 + w_2 = w`).
2. Exact representation count of additive decompositions of a weight-`w` subset into disjoint weight-`w_1` and weight-`w_2` subsets equals `C(w, w_1)`.
