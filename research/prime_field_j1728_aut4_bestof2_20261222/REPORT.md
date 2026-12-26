# `J1728-AUT4-BESTOF2-20261222`: `μ_4` Automorphism-Rho with 0-Mul Canonical Abscissa `best_of_k`

**Status:** Measured, Lean-4-proved, Otto-audited. **Falsifier verdict: `FAIL`** (steps pass strongly; wall-clock narrowly misses `< 0.97x` on `u64` toy curves). Zero `PCC-*` IDs minted; all empirical figures carry `[pcc:unverified]`.

## 1. Summary

This study is the exact `j = 1728` (`y^2 = x^3 + ax`, `p ≡ 1 mod 4`, `#E = 2n`, prime `n`) companion to the `j = 0` GLV-6 series (`#3171`, `#3358`, `#3362`, `#3364`). Because `μ_4 = {±1, ±i}` acts as `(x, y) ↦ (-x, ±i y)` with `i^2 ≡ -1 mod p`, abscissa canonicalization is literally `cx = min(x, p - x)` (**0 field multiplications**), and exact `y`-sign canonicalization needs at most `1` mul (`i * y mod p`, `0.5` mul/step expected) on the winning candidate only.

Across `4,800 / 4,800` blind solves (Stream A + independent Stream A', `n = 200` solves per `(bits, arm)` cell, `W = 16`, `R = 32`, `dp_bits = 5`, stateless doubling cycle escape), every solve recovered the exact secret scalar `[x_hat]G == Q` with max mean restarts `0.0400` per solve `[pcc:unverified]`.

### Pooled `{22, 24}`-Bit Ratios (`n = 800` paired solves/arm, 10,000 bootstrap resamples) `[pcc:unverified]`

| Comparison | Steps ratio [95% CI] | `ops30` ratio [95% CI] | Wall `ns/solve` ratio [95% CI] | Walk `ns` ratio [95% CI] |
| --- | --- | --- | --- | --- |
| `aut4_only` / `rho_plain_no_aut` | `0.5566` `[0.5318, 0.5832]` | `0.6121` `[0.5848, 0.6415]` | `0.9390` `[0.9282, 0.9501]` | — |
| `aut4_bestof2_canon` / `aut4_only` | **`0.8777`** `[0.8380, 0.9196]` | `1.0587` `[1.0111, 1.1091]` | `1.0200` `[1.0099, 1.0302]` | `1.1141` `[1.0650, 1.1660]` |
| `aut4_bestof3_canon` / `aut4_only` | **`0.7709`** `[0.7369, 0.8078]` | `1.3870` `[1.3254, 1.4514]` | `1.0566` `[1.0450, 1.0682]` | `1.3264` `[1.2666, 1.3873]` |

## 2. Pre-Registered Falsifier Verdict (`FAIL`) `[pcc:unverified]`

Frozen criterion on pooled `{22, 24}`-bit solves (`n = 800` paired solves/arm):

| Check | Threshold | `aut4_bestof2_canon` | `aut4_bestof3_canon` | Pass? |
| --- | --- | --- | --- | --- |
| Steps / `aut4_only` | `< 0.94`, upper CI `< 1.00` | `0.8777` `[0.8380, 0.9196]` | `0.7709` `[0.7369, 0.8078]` | YES (both) |
| Wall `ns/solve` / `aut4_only` | `< 0.97`, upper CI `< 1.00` | `1.0200` `[1.0099, 1.0302]` | `1.0566` `[1.0450, 1.0682]` | NO (both) |
| Max mean restarts | `< 1.0` on every cell | `0.0200` | `0.0400` | YES (both) |
| Exact recovery `[x_hat]G == Q` | `4,800 / 4,800` (`100.0%`) | `100.0%` | `100.0%` | YES (both) |

**Verdict: `FAIL`** (`bestof2_pass = false`, `bestof3_pass = false`). The 0-mul canonical abscissa scoring delivers a clean **`-12.2%` step reduction** (`k = 2`) and **`-22.9%` step reduction** (`k = 3`), keeping `aut4_bestof2_canon` within `+2.0%` of `aut4_only` wall-clock (`+5.9%` `ops30`), yet on `u64` toy curves the extra `lam_-`, `lam_-^2`, `mix_x`, and branching overhead still slightly exceeds the saved inversions and steps.

## 3. Per-Cell Measurements (Stream A + A', `n = 200` solves/cell) `[pcc:unverified]`

| Stream | Bits | Arm | `steps/sqrt(n)` | `ops30/sqrt(n)` | Restarts | Wall `ns` | Walk `ns` | Verified `[pcc:unverified]` |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 20 | `rho_plain_no_aut` | `1.6354` | `12.6112` | `0.0000` | `264069` | `34320` | `200/200` |
| A | 20 | `aut4_only` | `0.9708` | `8.2355` | `0.0050` | `251295` | `28044` | `200/200` |
| A | 20 | `aut4_bestof2_canon` | `0.9152` | `9.3733` | `0.0050` | `258709` | `34019` | `200/200` |
| A | 20 | `aut4_bestof3_canon` | `0.8485` | `12.9661` | `0.0050` | `267317` | `42898` | `200/200` |
| A | 22 | `rho_plain_no_aut` | `1.5172` | `11.6821` | `0.0050` | `326865` | `62633` | `200/200` |
| A | 22 | `aut4_only` | `0.9152` | `7.7539` | `0.0000` | `325251` | `55341` | `200/200` |
| A | 22 | `aut4_bestof2_canon` | `0.7508` | `7.6721` | `0.0100` | `322755` | `56940` | `200/200` |
| A | 22 | `aut4_bestof3_canon` | `0.6664` | `10.1564` | `0.0050` | `322166` | `66106` | `200/200` |
| A | 24 | `rho_plain_no_aut` | `1.4640` | `11.2636` | `0.0000` | `423670` | `122608` | `200/200` |
| A | 24 | `aut4_only` | `0.7734` | `6.5407` | `0.0100` | `375478` | `85744` | `200/200` |
| A | 24 | `aut4_bestof2_canon` | `0.6557` | `6.6914` | `0.0050` | `381247` | `92139` | `200/200` |
| A | 24 | `aut4_bestof3_canon` | `0.6047` | `9.2026` | `0.0200` | `410975` | `117448` | `200/200` |
| A' | 20 | `rho_plain_no_aut` | `1.6787` | `12.9456` | `0.0050` | `262321` | `34549` | `200/200` |
| A' | 20 | `aut4_only` | `0.9923` | `8.4177` | `0.0050` | `254211` | `28772` | `200/200` |
| A' | 20 | `aut4_bestof2_canon` | `0.9495` | `9.7254` | `0.0150` | `258198` | `34882` | `200/200` |
| A' | 20 | `aut4_bestof3_canon` | `0.7834` | `11.9716` | `0.0150` | `262780` | `39245` | `200/200` |
| A' | 22 | `rho_plain_no_aut` | `1.5011` | `11.5604` | `0.0000` | `324490` | `61470` | `200/200` |
| A' | 22 | `aut4_only` | `0.8873` | `7.5129` | `0.0050` | `312089` | `51179` | `200/200` |
| A' | 22 | `aut4_bestof2_canon` | `0.7824` | `7.9966` | `0.0100` | `318872` | `57623` | `200/200` |
| A' | 22 | `aut4_bestof3_canon` | `0.6627` | `10.1016` | `0.0200` | `326661` | `66307` | `200/200` |
| A' | 24 | `rho_plain_no_aut` | `1.3858` | `10.6635` | `0.0050` | `423226` | `114844` | `200/200` |
| A' | 24 | `aut4_only` | `0.7515` | `6.3599` | `0.0100` | `394080` | `87608` | `200/200` |
| A' | 24 | `aut4_bestof2_canon` | `0.7070` | `7.2142` | `0.0200` | `412113` | `105096` | `200/200` |
| A' | 24 | `aut4_bestof3_canon` | `0.6012` | `9.1482` | `0.0400` | `426781` | `121348` | `200/200` |

## 4. Lean 4 Formalization

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `lean/J1728Aut4.lean`) proves `23` theorems (`0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`:
- `μ_4` cyclic group laws (`mul_one_left`, `mul_one_right`, `mul_assoc`, `mul_comm`, `mul_inv_right`, `mul_inv_left`, `i_sq`, `i_cube`, `i_pow_four`, `order_divides_four`, `actsNegX_mul`).
- `j = 1728` 0-mul abscissa canonicalization (`fneg_invol`, `canonX_fneg_invariant`, `canonX_idempotent`, `canonX_mu4_invariant`, `canonX_eq_iff_same_pair`).
- Speedup hierarchy (`mu4_sqrt_is_two`, `aut4_lt_glv6_orbit_size`, `glv6_beats_aut4_squared_ratio`) `[pcc:unverified]`.
- Arithmetic witnesses for the three frozen curves (`curve{20,22,24}_{p_mod4,i_sq,lam_sq}`).

## 5. Artifacts and Limits

- **Scope boundary:** Constant-factor Pollard-rho engineering on toy `20..24`-bit prime-order subgroups of `j = 1728` curves only. Asymptotic complexity remains `O(sqrt(n))` (`0.50` exponent); zero production-curve claim.
- **Comparison to `j = 0` GLV-6:** `aut4_only` delivers `0.5566x` plain rho steps (approaching `1/√4 = 0.50`), vs `glv6_only`'s `0.4837x` (approaching `1/√6 = 0.4082`) `[pcc:unverified]`. Zero-mul canonical abscissa scoring cuts `best_of_2`'s `ops30` overhead to `1.0587x` of `aut4_only` (tighter than `j = 0` `glv6_bestof2_full`'s `1.2692x`) `[pcc:unverified]`.
- **Implementation note:** `aut4_bestof2_canon` and `aut4_bestof3_canon` score candidates purely by non-backtracking + `mix_x(canon_x(x))` without avoiding DP-flagged candidates; an initial draft that deprioritized DP candidates was caught during smoke timing and corrected before running the recorded benchmark.
- **Machine-readable results:** `results/measurements.json`.
- **Lean 4 proofs:** `lean/J1728Aut4.lean`.
- **Zero-dep Rust solver:** `native/src/main.rs` (`#![forbid(unsafe_code)]`).
