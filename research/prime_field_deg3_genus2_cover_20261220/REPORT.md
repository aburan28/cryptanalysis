# Explicit Non-Galois Degree-3 Genus-2 Cover `pi: C -> E` over Prime Fields (`NON-GALOIS-DEG3-COVER-20261220`)

- **Study ID:** `NON-GALOIS-DEG3-COVER-20261220`
- **Branch:** `research/prime-deg3-genus2-cover-20261220`
- **Origin:** Open items in `research/prime_ecdlp_random_math_ideas_20261218/twist-covers/SOURCE_REVIEW.md` §3 and §5.3.
- **Standing:** Public synthetic toy prime fields (`p in {131, 257, 509, 1009}`). Every empirical number and claim below carries `[pcc:unverified]`. No `PCC-*` identifier is minted.
- **Decision:** **Negative local evidence (neither falsifier fired)** `[pcc:unverified]`.

## 1. Executive Summary

We constructed and tested Kuhn's explicit strictly non-Galois degree-3 genus-2 cover `pi: C_{w,s} -> E_{w,s}` of `(3, 3)`-split Jacobians `J(C) ~ E x E'` across `p in {131, 257, 509, 1009}` `[pcc:unverified]`.

1. **Exact algebraic construction & Lean 4 proof:** Exhaustive evaluation over all `C(F_p)` points finds `0` exceptions to `pi(C(F_p)) subset E(F_p)` at every prime (`p = 131, 257, 509, 1009`), and direct `#C(F_{p^2})` counting confirms the exact `(3, 3)` Weil polynomial splitting `a_2(C) = 2p + a_E a_{E'}` at `p = 131, 257` `[pcc:unverified]`. Core Lean 4 (`lean/Deg3Cover.lean`, `leanprover/lean4:v4.34.1`, zero external dependencies) proves the universal cleared-denominator identity, modular-field morphism corollary, ramification derivative identity, and unramified fiber above `O_E` with `0 sorry` and standard axioms only (`[propext, Classical.choice, Quot.sound]`).
2. **Part 1 (Relation-harvest yield & Prym tax):** Across `40,000` trials per prime (`2` seeds x `20,000`), pushed-forward principal-divisor relations from `C_{w,s}` satisfy the norm identity with `0` violations across all `1,080` harvested relations, suffer a raw-hit Prym suppression ratio `|direct| / |pushed|` of `7.25x` (`p = 131`), `8.96x` (`p = 257`), `33.02x` (`p = 509`), and `11.77x` (`p = 1009`), and cost **`4.66x` to `13.37x` more** charged `F_p` field operations (`mul + sqr + 10*inv`) per independent relation than direct `E(F_p)` forcing `[pcc:unverified]`. Note honestly that P1's pre-registered `>= 10x` raw-hit suppression threshold held at `p = 509` and `p = 1009` and landed slightly below `10x` at `p = 257` (`8.96x`, where split-fiber enrichment gave `|F_C| = 36` over `|F_E| = 20`), while ops per independent relation was strictly worse at every prime `[pcc:unverified]`. Matched `(2, 2)` bielliptic covers showed the same genus-2 Prym suppression (`6.87x` to `16.03x`) `[pcc:unverified]`.
3. **Part 2 (`msolve` 0.11.0 `m = 2` polynomial-system width):** Pulling back the `m = 2` Semaev decomposition system for `|V| in {4, 8, 16}` on `p in {131, 257}` **never** lowers first-GB solving degree `D_max` or max F4 matrix columns below direct `E`: at `|V| = 16`, direct `E` has `D_max = 19` and `max_cols = 93`, whereas `deg3-direct-rat` requires `D_max = 30..33` and `max_cols = 287..321` (`3.1x..3.5x` wider), `deg3-coupled-rat` requires `max_cols = 743..1273` (`8.0x..13.7x` wider), and `deg3-coupled-alg` requires `max_cols = 2437..3545` (`26.2x..38.1x` wider) `[pcc:unverified]`.
4. **Otto harness audit:** Independent A/B + A/A evaluation in `otto_lab` at `p = 257` (6 seeds per arm, 18/18 completed runs) judged the `>= 50%` speedup hypothesis **`refuted`** (`-567.85%` decrease = `6.68x` slowdown, A/A control drift `0.05%` vs `20.0%` bound), and `otto audit` passed (`21` entries, chain intact, every decision re-derived) `[pcc:unverified]`.

## 2. Explicit Mathematical Construction & Controls

For prime `p >= 5` and `(w, s) in F_p^* x F_p`:

- `E_{w,s}: V^2 = (U - s)(U^2 + (2w + 4) U + w(4w^2 - 11w + 16))`
- `C_{w,s}: y^2 = w (w x^2 + (4 - 2w) x + w)(w x^3 - s x^2 + w(4 - w) x + w^2)`
- `pi(x, y) = (w(x^3 + (4 - w) x + w)/x^2, y(x^2 + 2x + w)/x^3)` for `x != 0`, and `pi(inf_C) = pi(0, +-w^2) = O_E`.

Because the cubic `w x^3 - U x^2 + w(4 - w) x + w^2 = 0` has discriminant `4 w^2 U^3 + O(U^2)` (odd degree 3 in `U`, non-square in `F_p(U)`), `Gal(F_p(C)/F_p(E)) = S_3` and `Aut(C/E) = {id}` (strictly non-Galois).

| `p` | `(w, s)` | `ell` (`#E/2`) | `#C(F_p)` | `#E'(F_p)` | `pi` exc. | Weil `(3,3)` split | Planted | Neg. ctrl | Coord. `eval_point` |
|---:|:---|---:|---:|---:|---:|:---:|:---:|:---:|:---:|
| 131 | `(2, 2)` | 71 | 146 | 136 | 0 | exact (`F_{p^2}`) | pass | pass | pass |
| 257 | `(4, 47)` | 131 | 254 | 250 | 0 | exact (`F_{p^2}`) | pass | pass | pass |
| 509 | `(3, 5)` | 269 | 536 | 508 | 0 | n/a (`p > 257`) | pass | pass | pass |
| 1009 | `(12, 16)` | 479 | 948 | 1000 | 0 | n/a (`p > 257`) | pass | pass | pass |

All four controls pass across every prime `[pcc:unverified]`.

## 3. Part 1: Relation-Harvest Yield & Prym Tax (`40,000` Trials/Prime)

| `p` | `B` | `|F_C|` | Direct raw / indep | Deg-3 raw / indep | Biell. raw / indep | Prym supp. (`|dir|/|deg3|`) | Direct ops/indep | Deg-3 ops/indep | Deg-3 / Direct ops | Norm viol. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 131 | 16 | 22 | 4615 / 14 | 637 / 4 | 672 / 14 | 7.25x | 103,119.6 | 1,174,881.5 | 11.39x | 0 |
| 257 | 20 | 36 | 2205 / 18 | 246 / 10 | 264 / 18 | 8.96x | 81,493.8 | 543,850.6 | 6.67x | 0 |
| 509 | 28 | 50 | 2212 / 26 | 67 / 8 | 138 / 26 | 33.02x | 57,477.4 | 768,657.3 | 13.37x | 0 |
| 1009 | 40 | 86 | 1530 / 38 | 130 / 34 | 142 / 38 | 11.77x | 39,814.8 | 185,708.4 | 4.66x | 0 |

All ops are exact `mul_equiv = mul + sqr + 10*inv` charged across all `40,000` trials including failed trials, Lagrange interpolation, polynomial division, Tonelli–Shanks square roots, morphism evaluation, and norm verification `[pcc:unverified]`. Notice also that at `p = 131, 257, 509`, `deg3_indep` is strictly smaller than `direct_indep` (`4/14`, `10/18`, `8/26`) because the principal-divisor constraint on `C` restricts the support of smooth splits, further amplifying the ops-per-independent-relation penalty `[pcc:unverified]`.

## 4. Part 2: `msolve` 0.11.0 Pulled-Back `m = 2` Polynomial Systems

Representative `target_idx = 0` (planted `R = P_0 + P_1`) and `target_idx = 1` (generic `R`) results from `/home/adamburan/.local/bin/msolve -g 2 -v 2` `[pcc:unverified]`:

| `p` | `|V|` | Direct `E` (`D_max` / `max_cols`) | `deg3-direct-rat` (`deg`, `D_max` / `max_cols`) | `deg3-coupled-rat` (`D_max` / `max_cols`) | `deg3-coupled-alg` (`deg`, `D_max` / `max_cols`) | Min pulled/direct cols ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 131 | 4 | 7 / 21 | `6`, 13 / 49 | 8 / 75 | `12`, 14 / 193 | 2.33x |
| 131 | 8 | 11 / 45 | `11`, 18 / 119 | 13 / 175..178 | `24`, 26 / 775..835 | 2.64x |
| 131 | 16 | 19 / 93 | `23`, 30 / 287 | 25 / 990..1273 | `48`, 50 / 2439..3439 | 3.09x |
| 257 | 4 | 7 / 21 | `6`, 13 / 48 | 8 / 69 | `12`, 14 / 191 | 2.29x |
| 257 | 8 | 11 / 45 | `12`, 19 / 125 | 14 / 189 | `24`, 26 / 821 | 2.78x |
| 257 | 16 | 19 / 93 | `26`, 33 / 321 | 28 / 743..1099 | `48`, 50 / 2437..3545 | 3.45x |

Across all `48` `msolve` runs (`2` primes x `3` factor-base sizes x `2` targets x `4` formulations), every pulled-back system on `C` has strictly higher `D_max` and at least `2.29x` to `38.1x` more F4 matrix columns than direct `E` `[pcc:unverified]`.

## 5. Formal Verification, Otto Audit & Scope

- **Lean 4 (`lean/Deg3Cover.lean`):** Compiles cleanly under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only (`[propext, Classical.choice, Quot.sound]`), certifying `quad_pullback_factorization`, `kuhn_deg3_morphism_cleared`, `kuhn_deg3_morphism_mod`, `ramification_derivative_identity`, and `fiber_above_infinity_x0`.
- **Rust crate (`native/`):** Zero external dependencies, `#![forbid(unsafe_code)]`, `cargo test --release` (`4/4` pass) and `cargo clippy --all-targets -- -D warnings` clean.
- **Otto harness (`otto_lab/`):** `21` ledger entries, hypothesis `661cc07a34c5` judged **`refuted`** (`-567.85%` ops decrease, A/A control `0.05%`), `otto audit` passed `[pcc:unverified]`.
- **Scope boundary (per `SOURCE_REVIEW.md` §3):** These measurements establish negative local evidence for Kuhn's explicit non-Galois degree-3 genus-2 cover under principal-divisor quadratic forcing and pulled-back `m = 2` Semaev Gröbner systems over `F_p` `[pcc:unverified]`. They do not claim a universal impossibility theorem for all higher-genus covers or all algebraic decomposition algorithms.
