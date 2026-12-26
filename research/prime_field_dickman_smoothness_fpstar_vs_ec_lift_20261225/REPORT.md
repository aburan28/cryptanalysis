# Wave 70C Report: Prime-Field `F_p^*` Dickman–de Bruijn `rho(u)` Smoothness & Subexponential `L_p[1/2]` Index Calculus vs `E(F_p)` Non-Homomorphic Lift Obstruction (`PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225`) [pcc:unverified]

- **Study ID:** `PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225` (`EXP-PDSF-001`)
- **Bench Record:** `20261226T0439Z-prime-dickman-smoothness-fpstar-vs-ec-lift` (`commit_dirty: false`, `wall_s: 2.539 s`, `commit: 8f5ce7f635`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-dickman-smoothness-fpstar-vs-ec-lift/results.json` (`25,730 B`, SHA-256 `d39583591e1401560c936943cfc71082a98711166b33449c0863e0644d6b3f79`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/DickmanSmoothnessFpstarVsEcLift.lean` (`leanprover/lean4:v4.34.1`, `106` constructive proved theorems, `0 sorry`, standard axioms only, fresh `lake build` `5.449 s`) [pcc:unverified]

---

## Executive Summary

This study isolates and proves—empirically across `14..34b` safe primes `p = 2q + 1` and matched prime-order curves `E(F_p)` over the **exact same primes `p`**, and formally in `106` zero-`sorry` core Lean 4 theorems—the **exact missing structural axiom** separating subexponential `L_p[1/2]` index calculus in `F_p^*` from the `Omega(N^{2/3})` barrier on prime-field `E(F_p)` [pcc:unverified]:

1. **Panel 1 — Positive Control: Zero-Dep `F_p^*` `L_p[1/2]` Index Calculus Shatters `F_p^*` Pollard Rho (`18..34b`):**
   - Across `9` safe primes (`18..34b`, `36` independent targets per solver = `108/108` live solves), **`100.0%`** verify `g^{k_rec} == h mod p` [pcc:unverified].
   - Both cold single-target `L_p[1/2]` index-calculus solvers (with zero amortization across targets!) bend sharply below `0.50`: textbook Adleman `fpstar_ic_direct` (`1LP` + sparse Markowitz LA `mod q`) achieves OLS slope **`0.2892 +/- 0.0162`** (`4.87x` faster at `30b`, **`13.37x`** faster at `34b`), and half-GCD rational-reconstruction `fpstar_ic_ratrec` achieves OLS slope **`0.2629 +/- 0.0158`** (**`12.75x`** faster at `30b`, **`24.35x`** faster in ops and **`1.16x`** faster in live wall-clock time at `34b`: `652 us` vs `754 us`), while matched cold `W = 16` `F_p^*` Pollard rho tracks **`0.4875 +/- 0.0194`** [pcc:unverified].
2. **Panel 2 — Dickman `rho(u)` Smoothness vs Coordinate-Factoring Mirage vs True `E(F_p)` Group Smoothness (`16..28b`):**
   - Over `7` matched `(F_p^*, E(F_p))` pairs (`50,000` samples per prime = `350,000` samples per group across `u in {2, 3, 4}`), `x([k]G)` integer factoring in `Z` hits the **exact same Dickman `rho(u)` density** as `g^k mod p` (`mean ratio = 1.0026`, `max |Z| = 2.30`, identical finite-`p` slopes `-0.0125/-0.0129`, `-0.0502/-0.0512`, `-0.1248/-0.1247`) [pcc:unverified].
   - Yet across **`140,000` random triples `(P, Q, P+Q)`**, `F_p^*` exhibits **`140,000/140,000` (`100.000%`)** exact multiplicative homomorphism (and `25,106/25,106` = `100.000%` valid `u=3` smooth-factorization lifts), whereas `E(F_p)` exhibits **`0/140,000` (`0.000000%`)** multiplicative consistency, **`1/140,000` (`0.000714%`)** additive consistency (pure `1/p` coincidence), and exact random `1/ell` prime-divisor independence (`ell = 2: 0.5007`, `ell = 3: 0.3432`, `ell = 5: 0.1945`) [pcc:unverified].
   - Stripped of a homomorphic lift from `Z`, true `E(F_p)` `m = 2` group smoothness (`P = P_1 + P_2`, `x(P_i) <= p^{1/u}`) decays exponentially in `log_2 p`: existential `m = 2` density slopes **`-0.3259`** (`u = 3`, theory `-1/3`, already **`56.8x`** below `rho(3)` at `28b`) and **`-0.4853`** (`u = 4`, theory `-1/2`, already **`139.3x`** below `rho(4)` at `28b`), matched `L_p[1/2]` factor-base density drops to **`2.28e-5`** at `28b`, and random-pair `m = 2` split density `(|FB|/N)^2 / 2` matches exact `-(2 - 2/u)` slopes (`-0.9941`, `-1.3234`, `-1.4778`) [pcc:unverified].
3. **Panel 3 — Unified 4-Way Live Verified Crossover (`14..34b`, `106/106` Verified) [pcc:unverified]:**
   - One apples-to-apples chart cleanly separates the three complexity tiers (`ops30` OLS slopes): `F_p^*` `L_p[1/2]` IC (**`0.2067`** ratrec / **`0.2688`** direct, beating `F_p^*` rho by **`21.87x`** at `34b`) `<` `F_p^*` `W = 16` Pollard rho (**`0.4816`**) & `E(F_p)` `W = 16` Pollard rho (**`0.4911`** `ops30`, **`0.5029`** `group_ops`) `<` `E(F_p)` `m = 2` table IC (`14..30b`, **`0.6575`** `ops30`, **`0.6277`** `group_ops`, losing to `E(F_p)` rho on every bit size `14..30b` and **`26.93x`** slower in group ops / **`24.54x`** slower in `ops30` / **`29.5x`** slower in wall time at `30b`) [pcc:unverified].
4. **Panel 4 — Zero-Dep Core Lean 4 Formalization (`106` Theorems, `0 sorry`):**
   - `lean/DickmanSmoothnessFpstarVsEcLift.lean` builds cleanly from scratch in `5.449 s` under `leanprover/lean4:v4.34.1` with `106` proved theorems, `0 sorry`, standard axioms only, certifying multiplicative relation lifting, safe-prime sign cancellation, individual-log descent, explicit `E(F_11)`/`E(F_17)`/`E(Q)` non-multiplicativity counterexamples, universal Dickman vs polynomial `E(F_p)` density separation, the exact `4 * (K^3 + N)^3 >= 27 * K^3 * N^2` `m = 2` AM-GM lower bound, and the strict 3-tier `L_p[1/2] < O(p^{1/2}) < Omega(p^{2/3})` hierarchy [pcc:unverified].

---

## 1. Panel 1: Live `F_p^*` `L_p[1/2]` Index Calculus vs `F_p^*` `W = 16` Pollard Rho (`18..34b`)

All values tagged `[pcc:unverified]` (`4` fresh unamortized cold solves per bit size, `36/36` verified for each arm):

| `b` | Safe Prime `p = 2q + 1` | Direct `\|FB\|` | Direct IC Ops | RatRec `\|FB\|` | RatRec IC Ops | `F_p^*` Rho Ops | Direct Ratio | RatRec Ratio | RatRec Wall (`us`) | Rho Wall (`us`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | `245,639` | 13 | `606.0` | 10 | `403.0` | `680.5` | `1.12x` | `1.69x` | 34 | 18 |
| 20 | `985,463` | 16 | `903.8` | 13 | `628.0` | `1,163.2` | `1.29x` | `1.85x` | 51 | 19 |
| 22 | `3,350,027` | 20 | `1,797.8` | 16 | `810.0` | `2,228.5` | `1.24x` | `2.75x` | 68 | 23 |
| 24 | `13,824,659` | 25 | `1,606.2` | 20 | `884.5` | `4,631.5` | `2.88x` | `5.24x` | 72 | 36 |
| 26 | `37,093,403` | 32 | `2,204.2` | 25 | `1,243.8` | `6,112.8` | `2.77x` | `4.91x` | 100 | 38 |
| 28 | `185,934,803` | 40 | `4,352.8` | 31 | `1,890.2` | `14,568.2` | `3.35x` | `7.71x` | 170 | 77 |
| 30 | `1,030,256,807` | 48 | `7,529.2` | 38 | `2,879.0` | `36,701.0` | `4.87x` | **`12.75x`** | 444 | 175 |
| 32 | `2,675,149,259` | 58 | `10,258.5` | 45 | `5,457.0` | `39,542.2` | `3.85x` | `7.25x` | 398 | 175 |
| **34** | **`14,257,520,819`** | **68** | **`13,590.0`** | **54** | **`7,462.8`** | **`181,708.8`** | **`13.37x`** | **`24.35x`** | **652** | **754** |

- **OLS Scaling Slopes (`d log_2(ops) / d log_2(q)` across `18..34b`):** `fpstar_ic_direct = 0.2892 +/- 0.0162`, `fpstar_ic_ratrec = 0.2629 +/- 0.0158` (`26..34b` late slope `0.3144`), vs `fpstar_rho_w16 = 0.4875 +/- 0.0194` [pcc:unverified].

---

## 2. Panel 2: Dickman `rho(u)` Smoothness vs Coordinate-Factoring Mirage vs True `E(F_p)` Group Smoothness (`16..28b`)

### 2.1 Smoothness Density Comparison Across `u in {2, 3, 4}` (`B = floor(p^{1/u})`)

All values tagged `[pcc:unverified]` (`50,000` samples per prime for `F_p^*` and `x([k]G)`):

| `b` | `u` | `B` | Dickman `rho(u)` | `F_p^*` `Z`-Smooth | `E(F_p)` `x([k]G)` Mirage | Ratio (`x/F_p^*`) | `Z`-Score | `\|FB_EC\|` | True `E(F_p)` `m=2` Exist. (Emp / Th) | `rho(u) / m=2` Gap | Random-Pair `m=2` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|
| 16 | 2 | 246 | 0.30685 | 0.36634 | 0.36574 | 0.998 | -0.20 | 236 | `0.3975 / 0.3687` | `0.8x` | `7.54e-6` |
| 16 | 3 | 39 | 0.04861 | 0.09076 | 0.08980 | 0.989 | -0.53 | 34 | `0.0103 / 0.0097` | `5.0x` | `1.56e-7` |
| 16 | 4 | 15 | 0.00491 | 0.02666 | 0.02526 | 0.947 | -1.39 | 12 | `0.0008 / 0.0013` | `3.8x` | `1.95e-8` |
| 22 | 3 | 149 | 0.04861 | 0.06594 | 0.06948 | 1.054 | +2.23 | 152 | `0.0025 / 0.0035` | `14.0x` | `1.03e-9` |
| 22 | 4 | 42 | 0.00491 | 0.01286 | 0.01330 | 1.034 | +0.61 | 46 | `0.0000 / 0.0003` | `15.2x` | `9.40e-11` |
| 26 | 3 | 333 | 0.04861 | 0.06308 | 0.06242 | 0.990 | -0.43 | 342 | `0.0010 / 0.0016` | `30.8x` | `4.20e-11` |
| 26 | 4 | 78 | 0.00491 | 0.01066 | 0.01080 | 1.013 | +0.21 | 88 | `0.0000 / 0.0001` | `46.5x` | `3.00e-12` |
| 28 | 2 | 13,635 | 0.30685 | 0.33132 | 0.32784 | 0.989 | -1.17 | 13,736 | `0.3600 / 0.3979` | `0.8x` | `2.73e-9` |
| **28** | **3** | **570** | **0.04861** | **0.06182** | **0.05950** | **0.962** | **-1.54** | **564** | **`0.00050 / 0.00086`** | **`56.8x`** | **`5.00e-12`** |
| **28** | **4** | **116** | **0.00491** | **0.01038** | **0.00994** | **0.958** | **-0.69** | **114** | **`0.00000 / 0.00004`** | **`139.3x`** | **`< 1e-12`** |

- **Note on `u = 2` existential `E(F_p)` density (`~ 0.398`):** At `u = 2`, `B = sqrt(p)` gives `|FB_EC| ~ sqrt(p)`, which is ALREADY as large as Pollard rho (`|FB|^2 ~ p` linear-algebra/table cost!). For every sub-rho factor base (`u >= 3`), true `E(F_p)` `m = 2` group smoothness decays exponentially (`OLS slope = -0.3259` at `u = 3`, `-0.4853` at `u = 4`), and at the matched `L_p[1/2]` factor-base size at `28b` (`92` signed points) drops to **`2.28e-5`** [pcc:unverified].
- **Note on finite-`p` Dickman convergence:** Both `F_p^*` and `x([k]G)` approach `rho(u)` from above with the classical `1 + O(1 / ln p)` finite-`p` correction (`u = 2`: `-0.0125` vs `-0.0129`, `u = 3`: `-0.0502` vs `-0.0512`, `u = 4`: `-0.1248` vs `-0.1247`), matching each other to `1.0026x` across all `21` cells (`max |Z| = 2.30`) [pcc:unverified].

### 2.2 Homomorphism & Prime-Divisor Inheritance Audit (`140,000` Triples Across `16..28b`)

All values tagged `[pcc:unverified]`:

| Structural Property | Observed Rate | Theoretical / Null Expectation | Verdict |
|:---|---:|---:|:---|
| `F_p^*` multiplicative homomorphism `(g^a mod p)(g^b mod p) == g^{a+b} mod p` | **`140,000 / 140,000` (`100.000%`)** | `100.000%` | **Exact homomorphism** |
| `F_p^*` `u = 3` smooth `Z`-factorization lift `prod p_i^{e_i} == g^k mod p` | **`25,106 / 25,106` (`100.000%`)** | `100.000%` | **100% valid relations** |
| `E(F_p)` multiplicative consistency `x(P + Q) == x(P) * x(Q) mod p` | **`0 / 140,000` (`0.000000%`)** | `~ 1/p` (`~ 0.0003%`) | **ZERO relations** |
| `E(F_p)` additive consistency `x(P + Q) == (x(P) + x(Q)) mod p` | **`1 / 140,000` (`0.000714%`)** | `~ 1/p` (`~ 0.0003%`) | **Random coincidence only** |
| `E(F_p)` prime-divisor survival `Pr(ell \| x(P+Q) \| ell \| gcd(x(P), x(Q)))` (`ell = 2, 3, 5`) | **`50.07%`, `34.32%`, `19.45%`** | `50.00%`, `33.33%`, `20.00%` | **Exact random independence** |

---

## 3. Panel 3: Unified 4-Way Live Verified Crossover (`14..34b`, `106/106` Verified) [pcc:unverified]

All values tagged `[pcc:unverified]` (`2` targets per bit size across `11` matched safe-prime / prime-order-curve pairs; `100.0%` verified `g^{k_rec} == h mod p` and `[k_rec]G == Q`):

| `b` | `F_p^*` Direct IC `ops30` | `F_p^*` RatRec IC `ops30` | `F_p^*` Rho `ops30` | `E(F_p)` Rho `group_ops` | `E(F_p)` Rho `ops30` | `E(F_p)` `m=2` IC `group_ops` | `E(F_p)` `m=2` IC `ops30` | `m=2 / E(F_p)` Rho (`group_ops`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 416.5 | 435.0 | 154.0 | 358.0 | 3,150.5 | 1,348.0 | 6,502.5 | `3.8x` |
| 16 | 542.5 | 398.5 | 194.0 | 304.0 | 2,788.0 | 2,522.0 | 14,352.5 | `8.3x` |
| 18 | 902.5 | 671.5 | 512.0 | 586.0 | 5,008.5 | 4,850.0 | 29,862.5 | `8.3x` |
| 20 | 1,074.0 | 809.0 | 1,348.5 | 2,172.0 | 17,253.5 | 12,224.0 | 81,210.0 | `5.6x` |
| 22 | 1,851.0 | 983.5 | 1,926.5 | 2,318.0 | 18,428.5 | 27,816.0 | 190,592.0 | `12.0x` |
| 24 | 2,378.5 | 1,450.0 | 5,826.0 | 5,448.0 | 42,543.0 | 72,480.0 | 505,239.0 | `13.3x` |
| 26 | 3,291.0 | 1,948.5 | 6,741.5 | 11,154.0 | 86,460.5 | 134,206.0 | 935,939.5 | `12.0x` |
| 28 | 5,515.0 | 5,375.5 | 17,516.0 | 15,428.0 | 119,369.5 | 401,256.0 | 2,814,904.5 | `26.0x` |
| **30** | **6,654.0** | **3,408.0** | **14,273.0** | **46,342.0** | **357,073.5** | **1,248,008.0** | **8,762,958.0** | **`26.9x`** |
| 32 | 8,998.5 | 3,913.5 | 56,129.5 | 92,360.0 | 710,889.5 | — | — | — |
| **34** | **19,045.5** | **5,292.0** | **115,712.0** | **297,194.0** | **2,285,603.5** | — | — | — |

- **Unified OLS Slopes (`ops30`):** `F_p^*` RatRec IC **`0.2067`** `<` `F_p^*` Direct IC **`0.2688`** `<<` `F_p^*` Rho **`0.4816`** `~` `E(F_p)` Rho **`0.4911`** (`group_ops` **`0.5029`**) `<<` `E(F_p)` `m = 2` IC **`0.6575`** (`group_ops` **`0.6277`**) [pcc:unverified].

---

## 4. Panel 4: Zero-Dep Core Lean 4 Formalization (`106` Theorems, `0 sorry`)

File: [`lean/DickmanSmoothnessFpstarVsEcLift.lean`](lean/DickmanSmoothnessFpstarVsEcLift.lean) (`leanprover/lean4:v4.34.1`, fresh `lake build` `5.449 s`, `106` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:
- **Section 1 (`Z -> F_p^*` Multiplicative Homomorphism & Relation Lifting):** `prodPow_congr_g_pow_sumWeightedLog`, `relation_lift_mod_q`, `prodPow_sq_congr_g_pow_two_sum`, `neg_one_sq_mod_p`, `two_mul_cancel_mod_odd`, `safe_prime_sign_vanishes_mod_q`, `ratrec_relation_lift_mod_q`, `one_lp_merge_cancel`.
- **Section 2 (Descent & Verification Soundness):** `descent_exact_mod_q`, `ratrec_descent_exact_mod_q`, `recover_k_from_shifted_sum`, `verify_dlog_sound`, `verify_dlog_unique_lt`, `pollard_rho_collision_sound`, `fpstar_homomorphism_universal`.
- **Section 3 (Short-Weierstrass `x(P + Q)` Non-Multiplicativity & Non-Additivity Obstruction):** Certified chord-law witnesses on `E(F_11)` (`(2,4)+(3,5)=(7,2)`, `7 != 2*3`, `7 != 2+3`), `E(F_17)` (`(5,1)+(6,3)=(10,6)`, `10 != 13, 11`), and rational Bachet curve `E(Q): y^2 = x^3 - 2` (`2*(3,5) = (129/100, -383/1000)`), proving `no_multiplicative_x_hom_on_ec_f11` and `no_additive_x_hom_on_ec_f11`.
- **Section 4 (Dickman Constant vs Polynomial `E(F_p)` Group-Smoothness Asymptotic Separation):** `ec_m2_u3_strictly_below_dickman_rho3`, `ec_m2_u4_strictly_below_dickman_rho4`, `ec_general_m_u_below_any_const`, `exists_threshold_ec_m_below_const`, `ec_random_pair_below_any_const`, `exists_unbounded_density_chasm`.
- **Section 5 (Exact `L_p[1/2] < O(p^{1/2}) < Omega(p^{2/3})` Hierarchy):** `am_gm_three_nat`, `ec_m2_table_ic_two_thirds_lb` (`27 * K^3 * N^2 <= 4 * (K^3 + N)^3`), `ec_m2_cost_cubed_ge_n_sq`, `two_thirds_strictly_exceeds_sqrt`, `subexp_lp_half_with_log_beats_rho`, `complexity_hierarchy_three_tier`, `complexity_hierarchy_pow2_three_tier`, plus signed Union-Find and Montgomery batching exactness invariants.

---

## 5. Preregistered Prediction Scorecard

- **P1.1 / P1.2 / P1.3:** **Confirmed** (`108/108` verified; direct slope `0.2892`, ratrec slope `0.2629` vs rho `0.4875`; `34b` speedups `13.37x` direct and `24.35x` ratrec in ops, `1.16x` in live wall time) [pcc:unverified].
- **P2.1 / P2.2 / P2.3:** **Confirmed** (`x([k]G)` vs `F_p^*` mean ratio `1.0026`, `max |Z| = 2.30`; homomorphism `140,000/140,000` vs `0/140,000` mul and `1/140,000` add; prime-divisor survival exact `1/ell`; existential `m = 2` decay slopes `-0.3259` and `-0.4853` hitting `56.8x` and `139.3x` below `rho(u)` at `28b`; random-pair slopes `-0.9941, -1.3234, -1.4778` matching `-(2 - 2/u)`) [pcc:unverified].
- **P3.1:** **Confirmed** (`106/106` live verified solves cleanly separating `0.207..0.269 < 0.482..0.491 < 0.658`, with `E(F_p)` `m = 2` IC `26.93x` slower than `E(F_p)` rho at `30b`) [pcc:unverified].
- **P4.1:** **Confirmed** (`106` Lean 4 theorems `>= 65`, `0 sorry`, standard axioms only, `5.449 s` fresh build) [pcc:unverified].
