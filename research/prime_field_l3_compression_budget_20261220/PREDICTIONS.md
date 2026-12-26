# Pre-Registered Predictions (`L3-COMPRESSION-20261220`)

Frozen before any measurement on branch `research/prime-l3-compression-budget-20261220` `[pcc:unverified]`.

- **P1 (multiplicity and Corollary 1.2 compression budget):** Across all `(p, curve_idx, m)` cells (`p in {100003, 131071}`, `curve_idx in {0, 1}`, `m in {3, 4}`) on asymmetric factor bases `V_asym`:
  - Effective representation multiplicity `|V^m| / |S_m|` stays close to `m!` (within `[0.65 * m!, 1.25 * m!]`, accounting for finite-`B` diagonal multisets at `m = 4`), and distinct-tuple multiplicity `|V^{\underline{m}}| / |S_m^{dist}|` lies within `[0.95 * m!, 1.20 * m!]` `[pcc:unverified]`.
  - The exact injective compression budget `C_inj = r / |S_m|` stays within Corollary 1.2's `[1, m!]` bound (and `L_eff / (r / m!)` for random hash labels tracks the size-matched random-subset control `R` with no hidden symmetry compression beyond `m!`) `[pcc:unverified]`.
- **P2 (negation-closed factor base sign symmetry):** On negation-closed factor bases `V_sym` (`|V_sym| = 2 * round(B / 2)`), `S_m` is strictly negation-closed (`Q in S_m <=> -Q in S_m`), so the x-coordinate map exhibits exact `2x` sign compression on `S_m \ {O}` (`|S_m \ {O}| / |x(S_m \ {O})| == 2.000000`) and no further compression beyond `2 * m!` `[pcc:unverified]`.
- **P3 (controls and invariants):** Sum-conservation holds with `0` errors, brute-force cross-check at `p = 1009` has `0` mismatches, pigeonhole inequality `|A| <= k_max * L` has `0` violations, and `S_m` random-hash collision rates match the size-matched random-subset control `R` within `<= 2%` relative difference across all `L` `[pcc:unverified]`.

## Falsifier

If the empirical compression budget exceeds `m!` by `>= 2x` on `V_asym` (or exceeds `2 * m!` by `>= 2x` on x-coordinates of `V_sym`) with all controls passing, the falsifier fires: name the compressing symmetry and flag as an **OPEN BREAKTHROUGH LEAD**.
