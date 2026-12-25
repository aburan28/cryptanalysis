# Pre-registered Predictions: `STRUCTURED-FB-2CORE-20261222`

**Status:** Frozen (Commit 1) — do not modify after freeze.

## Predictions

1. **P1 (Null yield for structured FBs):** Under blind `m=2` relation collection on ordinary prime-order curves (`j != 0, 1728`) at `p = 20` bits, `fb_scalar_ap`, `fb_x_window`, and `fb_doubling_chain` will all exhibit `yield_per_probe` within `[0.80x, 1.25x]` of `fb_random` on both `stream_a` and `stream_a_prime`.
2. **P2 (Null `2`-core collapse and cold `ops30`):** All three structured factor bases will exhibit cold blind `total_ops30` within `[0.80x, 1.25x]` of `fb_random` on both `stream_a` and `stream_a_prime` at `p = 20` bits.
3. **P3 (Positive control triggers detector):** `control_planted_linear` will achieve `yield_ratio >= 1.25x` and `ops30_ratio <= 0.80x` vs `fb_random` on both `stream_a` and `stream_a_prime` at `p = 20` bits.
4. **P4 (Verification completeness):** `100%` of cold blind solves across all arms, bit sizes, and streams will satisfy `[x]G == Q`.
5. **P5 (Comparison to `cyclefree_pollard_rho`):** All factor-base `2`-core + `1LP` arms will incur higher `total_ops30` than `cyclefree_pollard_rho` (`W=16`) at `p = 20` bits (`rho_ratio > 1.0x`), or be within a small constant factor determined by the `O(K)` per-probe scan cost.
6. **P6 (Lean 4 formalization):** Core Lean 4 proofs of the AP collapse identity, doubling-chain collapse identity, and `m=2` pair-sum counting bound will compile cleanly on `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only.
