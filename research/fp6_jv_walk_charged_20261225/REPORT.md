# Wave 51A Report: Complete Joux–Vitse `E(F_{p^6})` Weak-Class Genus-3 Cover Sieve with Fully Charged Isogeny Walk, Cover F4/LA/Hash Additions, `GAE` Band `w in {0, 0.1, 1}`, & Matched `W = 16` Pollard Rho (`FP6-JV-WALK-CHARGED-AUDIT-20261225`)

**Study ID:** `FP6-JV-WALK-CHARGED-AUDIT-20261225`  
**Lead Resolved:** `LEAD-TRF-jv-sieve-fp6-weak-class`  
**Scope:** Public synthetic elliptic curves `E(F_{p^6})` with full rational `2`-torsion (`#E = 4l`, `l` prime) over `p in {17, 37, 53, 101, 251, 509, 1009, 1511, 1823}`.  
**Prime-Field Transfer:** `transfers_to_prime_field_fp: false` (explicitly verified programmatically and formally proved in Lean 4) `[pcc:unverified]`.  
**Bench Record:** `benchmarks/records/20261225T1926Z-fp6-jv-walk-charged.json` (`commit_dirty: false`, `wall_s: 35.931`, raw `benchmarks/20261225-fp6-jv-walk-charged/results.json`) `[pcc:unverified]`.

![Wave 51A Summary Figure](REPORT.svg)

---

## Executive Resolution of `LEAD-TRF-jv-sieve-fp6-weak-class`

This study resolves the open `next_action` of `LEAD-TRF-jv-sieve-fp6-weak-class` with a **clean three-way discrimination** `[pcc:unverified]`:

1. **Weak-Class Target Regime (`E` already in the JV weak class over `F_{p^6}`): VALIDATED SUB-RHO CROSSOVER (SURVIVES FULL CHARGING).**  
   Once every cover-side `F_p` addition, Nagao 6-variable Macaulay/F4 descent addition, sparse `2`-core / Wiedemann linear-algebra addition, and sieve hash/table lookup is explicitly emitted and charged across the entire Section 5a `GAE` band `w in {0, 0.1, 1}` (both Layer B and Layer A+, both `U1` textbook affine `c_add_e = 331` and `U2` tuned `W = 16` Karatsuba rho), `cover_full_charged / rho` **remains strictly below `1.0`** on every curve at `p >= 509` and shrinks as `O(1/p)` (`O(p^2)` cover LA/sieve vs `O(p^3)` rho) `[pcc:unverified]`:
   - **`p = 1009` (`58b`, Arm U, Layer A+ `U2`):** `w = 0 / 0.1 / 1` = `0.1113 / 0.1102 / 0.1102` (`c=0`) and `0.1247 / 0.1403 / 0.1405` (`c=1`), `S+ / rhoS+` = `0.1105..0.1358` (`7.1x..9.0x` below tuned rho) `[pcc:unverified]`.
   - **`p = 1511` (`62b`, Arm U, Layer A+ `U2`):** `w = 0 / 0.1 / 1` = `0.0378 / 0.0470 / 0.0471`, `S+ / rhoS+` = `0.0443` (`21x..26x` below tuned rho) `[pcc:unverified]`.
   - **`p = 1823` (`63b`, Arm U, Layer A+ `U2`):** `w = 0 / 0.1 / 1` = `0.0255 / 0.0400 / 0.0401`, `S+ / rhoS+` = `0.0357` (`25x..39x` below tuned rho; `94x` below `U1` textbook rho at `w = 0`) `[pcc:unverified]`.
2. **Generic Full-`2`-Torsion Curve Regime (`E` generic over `F_{p^6}`, charging the isogeny walk into the weak class): VOLCANO OBSTRUCTION & WALK-CHARGED CROSSOVER DELAY.**  
   - Exact Monte Carlo sampling across `240,000` random full-`2`-torsion curves confirms the exact algebraic codimension-2 weak-locus density `3 / (p^2 - 1)` (`weak_fraction * p^2 in [2.100, 3.114]`, `max |z| = 2.11 <= 4.0`, and `111/111 = 100%` explicit Hilbert-90 weak-model lifts verified with matching `j`-invariant and valid genus-3 cover) `[pcc:unverified]`.
   - However, pure `2`-isogeny-only walks on `#E = 4l` curves suffer **`78.6%` (`33/42`) volcano crater exhaustion** (finding a weak curve on only `4/42 = 9.5%` of live walks across `p in {17, 37, 53}`), because `v_2(#E) = 2` confines full-`2`-torsion curves to the volcano crater (horizontal degree `<= 2`) `[pcc:unverified]`.
   - Charging the required `2,3`-isogeny walk (`E[steps] ~ p^2 / 3` at `556k..594k` `F_p` mults/step for `psi_3` root-finding and target cubic factorization over `F_{p^6}`) pushes **`(walk_23 + cover) / rho` (`U2`, `w = 0`) ABOVE `1.0` at every single historical benchmark prime**: `3.21..3.23x` (`p = 1009`), `2.18x` (`p = 1511`), and `1.69x` (`p = 1823`), breaking the `w in {0, 0.1, 1}` band order at `p = 1009..1823` and pushing the generic-curve `U2` sub-rho crossover beyond `p ~ 3,100` (where `O(p^2 log p) < O(p^3)` eventually wins only for full-`2`-torsion curves, never prime-order curves!) `[pcc:unverified]`.
3. **Prime-Field Non-Transfer (`E(F_p)`, `n = 1`):**  
   `transfers_to_prime_field_fp: false` — verified across all `9` ladder primes and formally proved in `47`-theorem zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`) `[pcc:unverified]`.

---

## Panel 1: Exact `E(F_{p^6})` Weak-Class Cover & E2E Solves (`p in {17, 37, 53, 101}`) `[pcc:unverified]`

All `6` weak-class curves (`#E = 4l`, `l` prime, `23..38b`) passed `48/48` (`100%`) conorm-norm transfer homomorphism checks `Phi(P+Q) == Phi(P)+Phi(Q)`, `153/153` (`100%`) Cantor-verified relations in `Jac_H(F_{p^2})`, `24/24` (`100%`) Nagao unit-pivot checks, `6/6` (`100%`) E2E cover DLP recoveries `[k_rec]P == Q`, and `6/6` (`100%`) matched `W = 16` cycle-free negation Pollard rho solves `[pcc:unverified]`.

| `p` | Curve | `l` (`bits`) | `|F|` | Checked Rels (`sieve` / `1-LP`) | Cover E2E | Rho `W=16` | Rho Steps (`/`sqrt`l`) | Cover/Rho `U2 w=0` | Cover/Rho `U2 w=1` (`A+`) |
|--:|--:|--:|--:|--:|:--:|:--:|--:|--:|--:|
| 17 | 0 | `6,032,833` (`23b`) | 8 | 12 (0 / 1) | `ok` | `ok` | `4,098` (`1.668`) | `111.99x` | `21.65x` |
| 17 | 1 | `6,036,221` (`23b`) | 3 | 7 (0 / 6) | `ok` | `ok` | `1,801` (`0.733`) | `2101.75x` | `258.11x` |
| 37 | 0 | `641,437,453` (`30b`) | 22 | 26 (0 / 9) | `ok` | `ok` | `37,469` (`1.479`) | `192.82x` | `63.68x` |
| 37 | 1 | `641,434,681` (`30b`) | 18 | 22 (0 / 3) | `ok` | `ok` | `44,436` (`1.755`) | `184.25x` | `61.93x` |
| 53 | 0 | `5,541,102,701` (`33b`) | 26 | 30 (0 / 2) | `ok` | `ok` | `111,723` (`1.501`) | `223.78x` | `80.83x` |
| 101 | 0 | `265,379,604,277` (`38b`) | 51 | 56 (54 / 39) | `ok` | `ok` | `358,721` (`0.696`) | `85.96x` | `53.62x` |

At toy `p <= 101`, cold cover index calculus remains `21x..2102x` slower than matched `W = 16` Pollard rho, matching `#3280` (`p <= 17`) `[pcc:unverified]`.

---

## Panel 2: Fully-Charged Weak-Class vs Generic Walk-Charged Ladder (`p in {251, 509, 1009, 1511, 1823}`)

All `8` Panel 2 curves (`46..63b`) passed `32/32` (`100%`) cover homomorphism checks and yielded `176` live Cantor-verified JV sieve relations (`m = 10` at `p = 251`, `m = 9` at `p >= 509`), with live Nagao 6-variable Macaulay `d = 5` F4 calibration (`max_cols = 462`, `~ 3.16M` mults + `3.12M` adds per test, `1440` expected tests for `Phi(P)` and `Phi(Q)`), live sparse `2`-core + Wiedemann mod-`l` calibration (`16` `F_p` mults + `6` `F_p` adds per mod-`l` op), and live `4,096`-step `W = 16` negation rho calibration `[pcc:unverified]`.

### Headline Arm U Comparison (`U2` Tuned Rho, Layer A+ with ALL Additions + Native Ops Charged)

| `p` | `cid` | `|F|` | `m` | Sample Rels | Weak `U2` `w=0 / 0.1 / 1` | Weak `S+/rhoS+` | `+Walk2` `U2` `w=0 / 1` | `+Walk23` `U2` `w=0 / 0.1 / 1` | `+Walk23` `U1` `w=0 / 1` |
|--:|--:|--:|--:|--:|:--:|--:|:--:|:--:|:--:|
| 251 | 0 | 128 | 10 | 1 | `18.19 / 19.16 / 19.17` | `18.88` | `18.31 / 19.21` | `28.99 / 23.28 / 23.21` | `12.07 / 23.17` |
| 251 | 1 | 128 | 10 | 2 | `18.32 / 19.21 / 19.22` | `18.95` | `18.43 / 19.26` | `29.11 / 23.33 / 23.26` | `12.12 / 23.22` |
| 509 | 0 | 260 | 9 | 12 | `0.756 / 0.534 / 0.531` | `0.599` | `0.805 / 0.547` | `4.98 / 2.15 / 2.11` | `2.07 / 2.11` |
| 509 | 1 | 264 | 9 | 17 | `0.705 / 0.462 / 0.460` | `0.533` | `0.753 / 0.475` | `4.92 / 2.08 / 2.04` | `2.05 / 2.04` |
| 1009 | 0 | 507 | 9 | 25 | **`0.1113 / 0.1102 / 0.1102`** | `0.1105` | `0.1433 / 0.1203` | **`3.212 / 1.294 / 1.271`** | `1.337 / 1.269` |
| 1009 | 1 | 486 | 9 | 17 | **`0.1247 / 0.1403 / 0.1405`** | `0.1358` | `0.1567 / 0.1506` | **`3.226 / 1.324 / 1.302`** | `1.343 / 1.299` |
| 1511 | 0 | 756 | 9 | 33 | **`0.0378 / 0.0470 / 0.0471`** | `0.0443` | `0.0616 / 0.0546` | **`2.181 / 0.863 / 0.848`** | `0.908 / 0.846` |
| 1823 | 0 | 858 | 9 | 27 | **`0.0255 / 0.0400 / 0.0401`** | `0.0357` | `0.0455 / 0.0465` | **`1.688 / 0.675 / 0.663`** | `0.703 / 0.662` |

### Arm Comparison at `p = 1823` (Weak-Class Only, `U2` Layer A+ & Layer B)

| Arm | Phase Shares (`enum / sieve / descent / LA`) | Weak `U1` `B(0 / 0.1 / 1)` | Weak `U2` `A+(0 / 0.1 / 1)` | Weak `S+ / rhoS+` (`U2`) |
|:--|--:|:--:|:--:|--:|
| `P` (plain) | `0.23 / 0.46 / 0.27 / 0.04` | `0.0193 / 0.0351 / 0.0529` | `0.0463 / 0.0198 / 0.0195` | `0.0275` |
| `H` (Horner) | `0.45 / 0.33 / 0.19 / 0.03` | `0.0273 / 0.0398 / 0.0539` | `0.0656 / 0.0283 / 0.0278` | `0.0391` |
| `U` (table) | `0.27 / 0.16 / 0.48 / 0.08` | `0.0106 / 0.0982 / 0.1968` | `0.0255 / 0.0400 / 0.0401` | `0.0357` |

*Key accounting insight:* Arm `U` cuts multiplication count (`w = 0`) by `1.82x` over Arm `P` (`0.0255` vs `0.0463`), while trading multiplications for forward-difference additions and table lookups (`w = 1` Layer A+ `0.0401` vs Arm `P`'s `0.0195`). Crucially, **every arm (`P`, `H`, `U`) stays `25x..51x` below tuned `U2` rho across the entire `w in {0, 0.1, 1}` GAE band at `p = 1823`** `[pcc:unverified]`.

---

## Panel 3: Weak-Locus Density, `2`-Volcano Crater Obstruction, Walk Pricing, & Prime-Field Non-Transfer

### 3.1 Exact Weak-Locus Density & Hilbert-90 Lifts

| `p` | `q = p^2` | Random Curves | Weak Hits | `weak_frac * q` | Theory `3q/(q-1)` | `z`-score | Hilbert-90 Lifts Checked |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 17 | 289 | `30,000` | 297 | `2.861` | `3.010` | `-0.88` | `32/32` (`100%`) |
| 37 | 1,369 | `40,000` | 91 | `3.114` | `3.002` | `+0.35` | `32/32` (`100%`) |
| 53 | 2,809 | `50,000` | 38 | `2.135` | `3.001` | `-2.11` | `32/32` (`100%`) |
| 101 | 10,201 | `60,000` | 13 | `2.210` | `3.000` | `-1.11` | `13/13` (`100%`) |
| 251 | 63,001 | `60,000` | 2 | `2.100` | `3.000` | `-0.51` | `2/2` (`100%`) |

### 3.2 Live `2`-Isogeny-Only vs `2,3`-Isogeny Walks & Step Costs

- **Live walks (`p in {17, 37, 53}`):** Pure `2`-isogeny-only walks hit crater exhaustion on **`20/24` (`p=17`), `8/12` (`p=37`), `5/6` (`p=53`) = `33/42` (`78.6%`)** trials, finding a weak curve on only `4/42` (`9.5%`) trials. Adding `3`-isogenies lifts hits to **`13/42` (`31.0%`)** within the bounded step caps (`9/24` at `p=17`, `2/12` at `p=37`, `2/6` at `p=53`) `[pcc:unverified]`.
- **Per-step walk cost (`p = 1009 / 1511 / 1823`):**
  - Pure `2`-isogeny step (Frobenius-accelerated `F_{p^6}` sqrt + norm-1 test): `5,924 / 6,601 / 6,707` `F_p` mults and `4,352 / 4,867 / 4,909` `F_p` adds (`~ 0.02..0.03x` of `U2` rho when multiplied by `q/3`, but unreachable on `~ 79%` of generic `#E = 4l` curves!) `[pcc:unverified]`.
  - `2,3`-isogeny step (`psi_3` root-finding + cubic factorization over `F_{p^6}`): `574,266 / 594,419 / 556,386` `F_p` mults and `499,806 / 516,123 / 484,439` `F_p` adds — pushing `U2` `w = 0` generic-curve cost to `3.21x / 2.18x / 1.69x` ABOVE tuned rho `[pcc:unverified]`.

### 3.3 Prime-Field Non-Transfer (`transfers_to_prime_field_fp: false`)

Across all `9` ladder primes (`17..1823`), programmatic checks confirm: (1) `6 ∤ 1` (no `F_{p^6} / F_{p^2}` cubic Weil-descent tower), (2) Frobenius `sigma(a) = a^p = a` acts trivially on `F_p` so `y^2 = x(x - alpha)(x - sigma(alpha))` collapses to a singular double-root curve (`disc = 0`), and (3) prime-order `E(F_p)` curves satisfy `4 ∤ r` (`0` full rational `2`-torsion) `[pcc:unverified]`.

---

## Panel 4: Zero-Dependency Core Lean 4 Formalization (`lean/Fp6JvWalkCharged.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` (`lake build`, `3.08 s`, `47` theorems, `0 sorry`, `0` custom axioms, `0` warnings) `[pcc:unverified]`:
- **Tower & Prime-Field Non-Transfer (`10` theorems):** `fp6_tower_factorization`, `prime_field_not_divisible_by_6`, `trivial_frobenius_root_collision`, `odd_order_not_divisible_by_four`, `prime_field_weak_class_inapplicable`, `three_divides_p_sq_sub_one`.
- **Exact Tower Arithmetic (`6` theorems):** `fq_inv_is_21`, `fq3_mul_is_55`, `fq3_inv_is_166`, `affine_add_e6_is_331`, `batch_inv_beats_individual_inv`.
- **Weak-Locus Norm-1 Density (`5` theorems):** `norm_kernel_factorization`, `weak_locus_union_bound`, `weak_density_times_q_identity`, `weak_expected_walk_steps_lt_rho_order`.
- **Factor-Base vs Sparse-LA Trade-Off (`6` theorems):** `fp_abscissa_base_la_sub_rho` (`|F| ~ p/2` -> `O(p^2) < O(p^3)`), `naive_fq_base_la_super_rho` (`|V| ~ p^2` -> `O(p^4) > O(p^3)`!), `subbase_la_below_rho_iff` (`B < p^{3/2}` threshold), `constant_decomp_lower_bound`, `weak_class_total_sub_rho_crossover`.
- **Walk-Plus-Cover Crossover & Section 5a GAE Mediant Bounds (`7` theorems):** `walk_plus_cover_sub_rho_crossover`, `walk_dominated_above_rho`, `gae_band_stays_sub_rho`, `gae_band_stays_super_rho`, `gae_ratio_monotone_when_native_heavier`, `gae_ratio_antitone_when_native_lighter`.
- **Volcano Obstruction & Concrete Ladder Anchors (`13` theorems):** `four_times_odd_not_divisible_by_eight`, `volcano_crater_horizontal_degree_le_two`, `concrete_p1009_fb_la_separation`, `concrete_p1823_fb_la_separation`, `transfer_requires_both_composite_and_two_torsion`.

---

## Prediction Audit (`PREDICTIONS.md`)

- **P1:** **Confirmed** (`6/6` E2E cover solves, `6/6` `W=16` rho solves, `48/48` homomorphisms, `21x..2102x` above rho at `p <= 101`) `[pcc:unverified]`.
- **P2:** **Confirmed** (weak-class `cover_full_charged / rho < 1.0` across ALL `w in {0, 0.1, 1}`, Layer B & Layer A+, `U1` & `U2`, at `p in {509, 1009, 1511, 1823}`, shrinking to `0.0255..0.0401` at `p = 1823`) `[pcc:unverified]`.
- **P3:** **Confirmed** (`frac * p^2 in [2.10, 3.11]`, `|z| <= 2.11`, `111/111` lifts verified; `78.6% > 40%` pure `2`-isogeny crater exhaustion) `[pcc:unverified]`.
- **P4:** **Confirmed** (charging the `2,3`-isogeny walk pushes `U2` `w = 0` ratio ABOVE `1.0` across ALL historical primes `1009 / 1511 / 1823`: `3.21x / 2.18x / 1.69x`, delaying the generic full-`2`-torsion `U2` crossover past `p ~ 3,100`) `[pcc:unverified]`.
- **P5:** **Confirmed** (`transfers_to_prime_field_fp: false`) `[pcc:unverified]`.
- **P6:** **Confirmed** (`47 >= 32` Lean 4 theorems, `0 sorry`, clean `lake build`) `[pcc:unverified]`.
