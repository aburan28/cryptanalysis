# ECC2K-130 L[1/2] real prefix recovery blocked by explicit System height

- **Status:** `open`
- **Kind:** implementation gap; resource limit (explicit-matrix infeasibility)
- **Affected work:** PR #2959 (`opencode/ecdlp-l12-rust-20261215`), the
  `docs/ACTIVE.md` task "Implement the elliptic-net/theta L[1/2] ECDLP
  approach (Zhang 2026 preprint)", and the loop state at
  `/tmp/opencode/ecdlp-l12-loop/STATE.md`. Lean side:
  `certified/ECSolve/HeightControl.lean` (`Degree.netBudget`),
  `certified/ECSolve/DegreeFamily.lean` (`Degree.order`), and the Rust mirror
  `ecc2k130_degree_order_bound` in `suite/src/cryptanalysis/ecc2k130_l12_cost.rs`.
- **Next action owner:** OpenCode loop (this branch)
- **Last updated:** 2026-12-20

## Problem

We cannot yet recover the order and least discrete logarithm for the real
ECC2K-130 instance (`F_{2^131}`, subgroup order
`r = 680564733841876926932320129493409985129`) through the Section 5.3/6/7
prefix-oracle path, because the explicit `Degree.System.evaluate` recovery
matrix demanded by the Lean height bound is astronomically large at the real
profile parameters.

The Lean bound `Degree.order B d L = (L + 1) * (4*d + d*B^2)` with the net
budget `Degree.netBudget B d = cap(4*(3*d-1)+6)`, `cap n = 16^(n+1)`, at
`d = 4`, `B = 2^34 + 1` gives a 391-bit net budget and a 461-bit order
bound (exact values pinned by `ecc2k130_degree_order_bound`). Evaluating the
explicit System would need roughly `2^s0*(2k+1)` rows and `2*(k+1)*2^s0`
columns with `k ~ order_bound` (461-bit), which no current code path can
allocate or solve. Scaled Section 5.3 order-5 edge boxes additionally need
large rational height (degree >= 35 at length 50 for `n = 2`; >= 49 for
`n = 3`), while small truncation heights give insufficient precision.

This blocks only the *real-instance* recovery claim. The full driver, oracle,
CRT/Section 6/7 bridge, and coordinate-only recovery machinery are implemented
and verified on scaled and Koblitz controls (see the verified state list).

## Evidence and uncertainty

- **Observed:**
  - Scaled order-1 edge boxes: System matches Project at `(n,k) = (2,3)`,
    `(3,5)`, `(4,9)`; order-5 edge box `n = 2` agrees with
    `project_recover_at_one` at degree 35, length 71 (diagnostic ~100 s
    debug, reverted); order-5 `n = 3` degree >= 49 at length 50.
  - Low-truncation order-5 point evaluations at indices `0..5` gave
    arbitrary nonzero values `89,95,7,184,218,107`; low-length point
    evaluation is not sufficient.
  - Real-profile resource accounting (`profile_box_resource`): real `N = 1`
    box volumes `min = 1048576`, `max = 45671925834283717188679288422016086387458048000`,
    max axis `17179869185`; `RealProfilePrefixEvaluator::try_prefix`
    explicitly rejects oversized real boxes.
  - Full audit logs: `/tmp/lean-check-hasse.log` (Lean, 2026-12-20) and the
    mini-harness sweeps (157 passed, 1 known harness-stub failure) in
    `/tmp/full-sweep2.log`.
- **Derived or proved:** the 391/461-bit figures are exact (Rust mirror of
  the Lean definitions, `ecc2k130_degree_order_bound`, covered by the cost
  module test). The Lean cut-quotient and Hasse-bound lemmas
  (`cut_quotient_eq_zero_iff`, `cut_quotient_eq_iff`, `hasse_two_pow`) are
  audited with no extra axioms.
  **Certificate decomposition (added 2026-12-20):** by
  `ECSolve.QuotientHalve.common`/`common_powers`, the recovered denominator
  is `D = D0^(8*H^2)` where `D0` is the common denominator of the
  `13 * 3^(r-1) = 767637` *short* net values (one axis in `[-6, 6]`, the
  others in `[-1, 1]`, `r = 3*d - 1 = 11`), whose degree bound
  `2 * cap(4*r+6) * 13 * 3^(r-1)` (≈ 2^224 bits) is independent of the
  radius `H = radius(B,d)+1`. The flat bound factors as
  `net_budget == d0_degree_bound * (8*H^2)`; the Rust mirror
  `ecc2k130_degree_budget_structure` in `ecc2k130_l12_cost.rs`
  (commit `924491fe34`) pins the decomposition and the identity. So the
  wall is the explicit construction of `D0` over 767,637 short entries at
  degree bound ≈ 2^224, not the 461-bit order figure alone.
- **Suspected explanation:** the barrier is the *explicit dense matrix*
  realization of the System, not the mathematics: the exponent forms have
  structured (digit-chain) support, so a sparse or streamed realization might
  reduce the feasible height even though the dense bound stays the same.
- **Missing capability:** an explicit construction of the short-entry common
  denominator `D0` (degree bound ≈ 2^224 over 767,637 entries), e.g. via a
  structured factorization of `D0` into low-degree chart-type factors instead
  of generic degree-2^224 polynomials; or an alternative verified edge-term
  recovery that avoids the explicit height matrix (for example the certified
  Section 6/7 box path driven directly by digit boxes, as in
  `PackedDigitBoxPrefixOracle`).
- **What this evidence does not establish:** that real recovery is impossible.
  Only the explicit dense-matrix path is infeasible at current scale; a
  sparse realization, a height-reducing reformulation, or a different
  verified recovery route remains open.

## What would unblock it

- [ ] A sparse or streamed realization of the System solve that recovers
      order + least log on a scaled instance whose height exceeds the current
      order-1 boxes (`(n,k) = (4,9)`), verified against the Project reference,
      with exact rational arithmetic and a replayable receipt.
- [ ] Alternatively, a verified edge-term recovery route (e.g. the
      Section 6/7 certified box path) that produces the real-profile prefix
      values for at least one real `N = 1` box within the
      `profile_box_resource` envelope, checked against an independent direct
      evaluation on a scaled analogue.

Meeting either condition would establish a real-instance prefix evaluation;
full order/log recovery would still require the complete digit-box partition
and the order/log drivers over it. Neither condition is necessary for the
scaled controls already verified.

## Next discriminating step

- **Action or proof obligation (primary):** investigate the factorization
  structure of the short-entry common denominator `D0`: on a scaled instance
  (order-1 edge boxes, `(n,k) = (4,9)`, which System already matches
  Project), compute `D0` explicitly and compare its true degree and factor
  structure against the Lean bound `2 * d * 13 * 3^(r-1)`. A product of
  low-degree chart-type factors would make the real construction tractable;
  a generic irreducible degree-≈2^224 factor would confirm the barrier is
  intrinsic to this certificate route.
- **Action or proof obligation (secondary):** measure the cost of a
  sparse/streamed System solve at the scaled order-5 height (`degree 35`,
  `length 71`, `n = 2`) and determine whether streamed row/column generation
  keeps memory under the `experiments-compute` cap.
- **Inputs and controls:** the existing order-5 edge-box construction in
  `suite/src/cryptanalysis/ecc2k130_l12_edges.rs`; control against the
  reverted ~100 s diagnostic agreement with `project_recover_at_one`; the
  Rust structural mirror `ecc2k130_degree_budget_structure`
  (`ecc2k130_l12_cost.rs`, commit `924491fe34`) for the exact degree
  bounds.
- **Execution limits and stop condition:** `exp compute` envelope (44 G RAM
  cap, CPUs 4-31,36-63); stop if a single row/column generation exceeds
  10^7 rational operations in debug.
- **Outcomes and next actions:** success -> port to `n = 3` and re-estimate
  the real profile within resource; bounded negative -> record the per-row
  cost and reconsider the Section 6/7 direct-box route; inconclusive ->
  keep the barrier open with the new measurement.
- **Recheck trigger:** any change to `Degree.order`/`Degree.netBudget`, a new
  Lean height-reduction lemma, or completion of the sparse solver above.

## Resolution and history

- 2026-12-20: record created from the loop's repeated blocker evidence
  (STATE.md "Exact scalable-recovery blocker evidence"). Real-instance
  recovery remains unclaimed; scaled and Koblitz coordinate-only recovery
  controls verified through commit `66f215e4fd`.
- 2026-12-20 (update): refined the obstruction via the Lean
  `QuotientHalve.common` certificate decomposition `D = D0^(8*H^2)`; the
  wall is the explicit construction of the short-entry common denominator
  `D0` (degree bound ≈ 2^224 over 767,637 entries), pinned in Rust by
  `ecc2k130_degree_budget_structure` (commit `924491fe34`). Added the D0
  factorization investigation as the primary next step.