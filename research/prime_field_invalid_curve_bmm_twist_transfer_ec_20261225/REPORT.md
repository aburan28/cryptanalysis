# Wave 103C Report: Prime-Field `E(F_p)` Biehl–Meyer–Müller Invalid-Curve CRT & Active `x`-Only Twist Transfer vs the Cold `(G, Q)` Wall

- **Campaign Slug:** `PRIME-INVALID-CURVE-BIEHL-MEYER-MULLER-TWIST-TRANSFER-EC-WALL-20261225`
- **Experiment ID:** `EXP-PBMM-001`
- **Branch:** `research/prime-invalid-curve-bmm-twist-transfer-ec-20261225`
- **Benchrec Record:** `20261226T1556Z-prime-invalid-curve-bmm-twist-transfer-ec` (`commit_dirty: false`, `wall_s: 0.460 s`) `[pcc:unverified]`
- **Raw Evidence:** `benchmarks/20261225-prime-invalid-curve-bmm-twist-transfer-ec/results.json` (`sha256: b834d944b884c1ab22ca6f829d4ab6d244b4251245e473425a00602d598cb2c1`) `[pcc:unverified]`
- **Formalization:** `lean/InvalidCurveBmmTwistTransferEcWall.lean` (`240` constructive public theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `[propext, Quot.sound]` only, `lake build` `1.135 s`) `[pcc:unverified]`
- **Verdict:** **ACTIVE-ORACLE-BREAK-CERTIFIED / COLD-PRIME-FIELD-WALL-CERTIFIED** (`transfers_to_cold_prime_field_fp: false`) `[pcc:unverified]`

## 1. Executive Summary

Short-Weierstrass elliptic-curve addition and doubling formulas over `F_p` never reference the constant term `b`, and unvalidated Brier–Joye `x`-only scalar multiplication never checks whether `x^3 + a*x + b` is a quadratic residue. Under an **active oracle** computing `[k]P'` on attacker-supplied inputs `P'`, both flaws allow secret-key recovery on prime-order `E(F_p)` in `O(log N)` time `[pcc:unverified]`. In contrast, under the **cold `(G, Q)` prime-field ECDLP model**, both techniques collapse completely to zero advantage, zero curve-to-twist homomorphism, zero perturbed-`b'` leakage, and zero hardness degradation even on curves whose quadratic twist `#E^d` is `19`-smooth `[pcc:unverified]`.

| Panel | Target Cohort / Threat Model | Exact Recoveries | Scaling Slope (`ops30`) | Key Separation Metric | Verdict |
|---|---|---:|---:|---|---|
| **Panel 1 (Active Control A)** | `24` prime-order curves (`12..22b`), `b`-free oracle + BMM CRT `[pcc:unverified]` | `24/24` (`100.0%`) `[pcc:unverified]` | `0.0855` attacker / `0.1677` total vs `0.4783` rho `[pcc:unverified]` | **`260.92x`** attacker / **`33.40x`** total speedup over `W=16` rho at `22b` `[pcc:unverified]` | Active `O(log N)` break confirmed `[pcc:unverified]` |
| **Panel 2 (Active Control B)** | `16` `19`-smooth-twist prime-order curves (`14..22b`), `x`-only oracle + twist PH `[pcc:unverified]` | `16/16` (`100.0%`) `[pcc:unverified]` | `0.1138` attacker / `0.1118` total vs `0.4953` rho `[pcc:unverified]` | **`9.08x`** attacker / **`8.38x`** total speedup over `W=16` rho at `20..22b` `[pcc:unverified]` | Active `O(log N)` twist break confirmed `[pcc:unverified]` |
| **Panel 3A (Cold Fiber & Coprimality Wall)** | `28` matched cold curves (`14` `19`-smooth-twist + `14` hard-twist, `12..18b`) `[pcc:unverified]` | `0/28` cold perturbed solves `[pcc:unverified]` | N/A (algebraic wall) | `28/28` `gcd(N,#E^d)=1`, `28,000/28,000` on unique `b`-fiber, `0/28` leaks (`AUC 0.4977`, `MI_bc 0.0013` bits, `max |Z| 3.07 < 3.5`) `[pcc:unverified]` | Cold zero-leakage & zero-homomorphism wall confirmed `[pcc:unverified]` |
| **Panel 3B (Cold Twist-Smoothness Invariance)** | Same `28` cold curves × `4` targets/curve (`56` smooth-twist + `56` hard-twist) `[pcc:unverified]` | `112/112` (`100.0%`) `W=16` rho `[pcc:unverified]` | `0.5078` pooled (`[0.4054, 0.6101]`) `[pcc:unverified]` | `1.905*sqrt(N)` smooth vs `2.354*sqrt(N)` hard, **`Welch Z = -1.814`** (`|Z| < 2.0`), `800 B` RAM `[pcc:unverified]` | Twist-smoothness invariance confirmed `[pcc:unverified]` |
| **Panel 5 (Core Lean 4)** | `InvalidCurveBmmTwistTransferEcWall.lean` (`v4.34.1`, zero Mathlib) `[pcc:unverified]` | `240` public theorems (`0 sorry`) `[pcc:unverified]` | `1.135 s` `lake build` `[pcc:unverified]` | `[propext, Quot.sound]` only; `unique_b_fiber_disjoint`, `twist_coprime_of_prime_non_supersingular`, `Hom = {0}`, exact `secp256k1` certification `[pcc:unverified]` | Constructively certified `[pcc:unverified]` |

![Wave 103C Four-Panel Summary](REPORT.svg)

## 2. Panel 1: Positive Control A — Live Biehl–Meyer–Müller `b`-Free Invalid-Curve CRT Attack

Our zero-dependency `#![forbid(unsafe_code)]` Rust engine implements `b_free_add(a, p, P1, P2)`, `b_free_double(a, p, P1)`, and `b_free_scalar_mul(a, p, P, k)`, whose signatures literally omit the curve constant `b`. Across `24` deterministic prime-order non-supersingular curves (`12..22b`) seeded from `SEEDS.json`, the attacker locates `5..7` distinct small prime-order points `P_i` (`q_i <= 47`, `prod q_i > N`) on invalid curves `E_{a, b_i}` (`b_i != b`), queries `[k]P_i` on the `b`-free oracle, solves each small subgroup discrete log via BSGS, and reconstructs `k_rec` by exact CRT.

- **Exact Recovery:** `24/24` (`100.0%`) exact `k_bmm == k` and `[k_bmm]G == Q` recoveries; matched `W = 16` negation Pollard rho verifies `24/24` (`100.0%`) on the identical curves and targets `[pcc:unverified]`.
- **Log-Log Scaling (`ops30` vs `log2(N)`):**
  - BMM attacker-side DLP + CRT: slope **`0.0855`** (`95% CI [0.0391, 0.1318]`, `R^2 = 0.3728`), strictly sub-rho (`<< 0.50`) `[pcc:unverified]`.
  - BMM total (attacker + oracle scalar mults): slope **`0.1677`** (`95% CI [0.1416, 0.1938]`, `R^2 = 0.8780`), strictly sub-rho (`<< 0.50`) `[pcc:unverified]`.
  - Matched `W = 16` negation Pollard rho: slope **`0.4783`** (`95% CI [0.3675, 0.5890]`, `R^2 = 0.7650`) `[pcc:unverified]`.
- **22-Bit Speedup (`3` curves at `22b`):** BMM beats matched `W = 16` negation Pollard rho by **`260.92x`** mean (`80.15x`, `240.98x`, `461.65x`) in attacker `ops30` and **`33.40x`** mean (`11.42x`, `28.89x`, `59.89x`) in total `ops30` including oracle work `[pcc:unverified]`.

| Curve Bits | Prime Order `N` | Invalid Curves `m` | Max Prime `q_max` | BMM Attacker `ops30` | BMM Total `ops30` | `W=16` Rho `ops30` | Ratio (Att / Tot) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `20b` `[pcc:unverified]` | `694339` `[pcc:unverified]` | `7` `[pcc:unverified]` | `31` `[pcc:unverified]` | `688` `[pcc:unverified]` | `8394` `[pcc:unverified]` | `114018` `[pcc:unverified]` | `165.72x` / `13.58x` `[pcc:unverified]` |
| `21b` `[pcc:unverified]` | `1121221` `[pcc:unverified]` | `7` `[pcc:unverified]` | `31` `[pcc:unverified]` | `822` `[pcc:unverified]` | `9122` `[pcc:unverified]` | `47872` `[pcc:unverified]` | `58.24x` / `5.25x` `[pcc:unverified]` |
| `22b` `[pcc:unverified]` | `3988151` `[pcc:unverified]` | `6` `[pcc:unverified]` | `47` `[pcc:unverified]` | `1448` `[pcc:unverified]` | `10162` `[pcc:unverified]` | `116056` `[pcc:unverified]` | `80.15x` / `11.42x` `[pcc:unverified]` |
| `22b` `[pcc:unverified]` | `2969009` `[pcc:unverified]` | `6` `[pcc:unverified]` | `47` `[pcc:unverified]` | `982` `[pcc:unverified]` | `8190` `[pcc:unverified]` | `236640` `[pcc:unverified]` | `240.98x` / `28.89x` `[pcc:unverified]` |
| `22b` `[pcc:unverified]` | `3278371` `[pcc:unverified]` | `7` `[pcc:unverified]` | `31` `[pcc:unverified]` | `1460` `[pcc:unverified]` | `11254` `[pcc:unverified]` | `674002` `[pcc:unverified]` | `461.65x` / `59.89x` `[pcc:unverified]` |

## 3. Panel 2: Positive Control B — Live Active `x`-Only Twist-Transfer Oracle Recovery `[pcc:unverified]`

We constructed `16` prime-order curves (`14..22b`) whose quadratic twist `E^d(F_p)` (`#E^d = 2p + 2 - N`) is `19`-smooth (`max_twist_prime_factor = 19` across all `16` curves) `[pcc:unverified]`. Passing an unvalidated twist coordinate `x_T` (where `(x_T^3 + a x_T + b / p) = -1`) to the projective Brier–Joye `x`-only Montgomery ladder `x_only_scalar_mul(a, b, p, x_T, k)` produces `x([k]P_T)`, which lifts to `E^d(F_p)` for exact Pohlig–Hellman recovery of `+- k mod ord(P_T)` followed by candidate disambiguation on `E(F_p)`.

- **Exact Recovery:** `16/16` (`100.0%`) exact `k_twist == k` and `[k_twist]G == Q` recoveries; matched `W = 16` negation Pollard rho verifies `16/16` (`100.0%`) `[pcc:unverified]`.
- **Log-Log Scaling (`ops30` vs `log2(N)`):**
  - Active `x`-only twist PH (attacker): slope **`0.1138`** (`95% CI [0.0286, 0.1990]`, `< 0.15 << 0.50`) `[pcc:unverified]`.
  - Active `x`-only twist PH (total incl. oracle): slope **`0.1118`** (`95% CI [0.0313, 0.1922]`, `< 0.15 << 0.50`) `[pcc:unverified]`.
  - Matched `W = 16` negation Pollard rho: slope **`0.4953`** (`95% CI [0.3241, 0.6665]`, `R^2 = 0.6966`) `[pcc:unverified]`.
- **20..22-Bit Speedup:** Mean speedup over matched `W = 16` Pollard rho across `20..22b` (`4` curves) is **`9.08x`** attacker / **`8.38x`** total (reaching **`12.48x`** attacker at `22b`: `13,978` vs `174,492` `ops30`) `[pcc:unverified]`.

## 4. Panel 3A & 3B: The Cold `(G, Q)` Wall & Exact Twist-Smoothness Invariance

Across `28` fresh matched cold prime-order curves (`12..18b`: **`14` `19`-smooth-twist curves** vs **`14` hard-twist curves** whose `#E^d` has a prime factor `> sqrt(p)`), we tested every algebraic and statistical route by which invalid-curve or twist structure could transfer into cold `(G, Q)` ECDLP.

### Panel 3A: Algebraic Disjointness, Coprimality, & Perturbed-`b'` Null
1. **Exact Twist-Coprimality Wall:** **`28/28` (`100.0%`)** curves satisfy `gcd(N, #E^d) = 1`, proving `Hom(E(F_p), E^d(F_p)) = {0}` unconditionally — no non-trivial homomorphism can map a cold target `Q in E(F_p)` onto a smooth twist `E^d(F_p)` `[pcc:unverified]`.
2. **Exact `b`-Fiber Disjointness:** Across `1,000` cold targets `Q = [k]G` per curve (**`28,000` total targets**), **`28,000/28,000` (`100.0%`)** satisfy `y(Q)^2 - x(Q)^3 - a*x(Q) == b (mod p)` and **`0/28,000` (`0.0%`)** lie on any invalid curve `E_{b'}` with `b' != b` `[pcc:unverified]`.
3. **Perturbed-`b'` Non-Transfer & Non-Leakage:** Perturbing every cold target `Q = (x_Q, y_Q)` to `Q' = (x_Q, (y_Q + 1) mod p)` on `E_{b'}` (`b' = b + 2*y_Q + 1 mod p`) yields **`0/28` leaking curves** across all `84` `(curve, feature)` tests against `k & 1` and **`0/28` cold solves** `[pcc:unverified]`:
   - `f_bprime` (`b' / p`): mean ROC-AUC = `0.5007`, max `|Z| = 2.5356` `[pcc:unverified]`.
   - `f_order` (`#E_{b'} / (p + 1)`): mean ROC-AUC = `0.4968`, max `|Z| = 2.1423` `[pcc:unverified]`.
   - `f_smooth_proj` (`19`-smooth subgroup `x`-projection of `Q'` on `E_{b'}`): mean ROC-AUC = `0.4955`, max `|Z| = 3.0651` `[pcc:unverified]`.
   - Grand pooled across all `84` tests: mean ROC-AUC = **`0.4977`**, mean Miller–Madow `MI_bc` = **`0.00127` bits**, global `max |Z|` = **`3.0651 < 3.5`** `[pcc:unverified]`.

### Panel 3B: Exact Twist-Smoothness Invariance (`112` Cold Pollard Rho Solves)
Running `W = 16` negation Pollard rho (`O(1)` RAM, Brent cycle detection, stateless 2-cycle escape) across `4` independent cold targets per curve (`56` smooth-twist + `56` hard-twist = `112` targets):
- **Verification:** **`112/112` (`100.0%`)** exact `[k_rec]G == Q` cold recoveries, peak walk memory **`800 B`** (`< 2 KiB`) `[pcc:unverified]`.
- **Pooled Scaling:** OLS `ops30` slope = **`0.5078`** (`95% CI [0.4054, 0.6101]`, `R^2 = 0.7843`) `[pcc:unverified]`.
- **Cohort Comparison (`19`-Smooth Twist vs Hard Twist):**
  - Smooth-twist cohort (`n = 56`): mean normalized `curve_ops / sqrt(N)` = `1.9047` (cohort slope `0.4351 [0.2665, 0.6038]`) `[pcc:unverified]`.
  - Hard-twist cohort (`n = 56`): mean normalized `curve_ops / sqrt(N)` = `2.3544` (cohort slope `0.5831 [0.4985, 0.6678]`) `[pcc:unverified]`.
  - **Two-Sample Welch Test:** **`Welch Z = -1.8139`** (`curve_ops / sqrt(N)`) and **`Welch Z = -1.8103`** (`ops30 / sqrt(N)`), both satisfying `|Welch Z| < 2.0` — zero statistically significant hardness difference between `19`-smooth-twist and hard-twist cold prime-order curves `[pcc:unverified]`.

## 5. Panel 4: End-to-End Head-to-Head Summary

| Solver / Attack | Threat Model | Exact Recoveries | OLS `ops30` Slope | Peak RAM | Cold `(G, Q)` Status |
|---|---|---:|---:|---:|---|
| **`pollard_rho_w16`** | Cold `(G, Q)` | `112/112` (P3B), `24/24` (P1), `16/16` (P2) `[pcc:unverified]` | `0.5078` (P3B), `0.4783` (P1), `0.4953` (P2) `[pcc:unverified]` | `800 B` (`O(1)`) `[pcc:unverified]` | Optimal `O(1)`-RAM cold baseline; twist-cohort invariant `[pcc:unverified]` |
| **`bmm_invalid_curve_crt`** | Active `b`-free oracle vs Cold `(G, Q)` | `24/24` active / `0/28` cold `[pcc:unverified]` | `0.0855` att / `0.1677` tot (active) `[pcc:unverified]` | `O(log N)` `[pcc:unverified]` | Blocked by unique `b`-fiber disjointness + missing active oracle `[pcc:unverified]` |
| **`xonly_twist_transfer_ph`** | Active `x`-only oracle vs Cold `(G, Q)` | `16/16` active / `0/28` cold `[pcc:unverified]` | `0.1138` att / `0.1118` tot (active) `[pcc:unverified]` | `O(log N)` `[pcc:unverified]` | Blocked by `gcd(N, #E^d) = 1` & `Hom(E, E^d) = {0}` `[pcc:unverified]` |
| **`cold_perturbed_bprime_probe`** | Cold `(G, Q)` | `0/28` cold solves, `0/28` leaks `[pcc:unverified]` | N/A | `O(1)` | Indistinguishable from null (`AUC 0.4977`, `MI_bc 0.0013` bits) `[pcc:unverified]` |

## 6. Panel 5: Core Lean 4 Formalization (`lean/InvalidCurveBmmTwistTransferEcWall.lean`)

Our standalone Core Lean 4 formalization (`leanprover/lean4:v4.34.1`, zero Mathlib) compiles cleanly in **`1.135 s`** with **`240` public constructive `theorem`s**, **`0 sorry`**, **`0` custom axioms**, **`0 native_decide`**, and standard axioms **`[propext, Quot.sound]` only** (verified via `#print axioms`, with zero `Classical.choice`) `[pcc:unverified]`:

1. **Unique `b`-Fiber Partition (`unique_b_fiber_disjoint`, `unique_b_fiber_partition_card_one`, `unit_perturbation_leaves_fiber`):** Every affine point `(x, y) in F_p^2` determines a unique `b = (y^2 - x^3 - a*x) mod p`, so `E_{a, b_1}(F_p)` and `E_{a, b_2}(F_p)` are strictly disjoint for `b_1 != b_2`, and perturbing `y -> y + 1` leaves `E_{a,b}` whenever `p nmid (2y + 1)` `[pcc:unverified]`.
2. **Exact Twist-Coprimality & Homomorphism Vanishing (`twist_coprime_of_prime_non_supersingular`, `hom_trivial_of_coprime_orders`, `curve_to_twist_hom_vanishing`):** From `#E + #E^d = 2p + 2` with prime `N > 3`, `N != p + 1`, and Hasse lower bound `p + 1 < 2*N` (automatic for `p >= 17`), we prove `Nat.gcd N M = 1` and constructively construct Bézout witnesses (`bezout_exists_of_gcd_one_nat`) forcing every group homomorphism `φ : E(F_p) -> E^d(F_p)` to vanish identically (`Hom(E, E^d) = {0}`) `[pcc:unverified]`.
3. **Active Oracle Soundness (`b_free_add_invariant`, `b_free_dbl_invariant`, `bmm_crt_unique_recovery`, `xonly_dbl_twist_ratio_cross_mul`, `xonly_twist_sign_ambiguity_four_candidates`):** Certifies exact `b`-invariance of Weierstrass slopes, exact CRT uniqueness when `N <= prod q_i`, exact `d`-scaling twist equivariance of Brier–Joye `x`-only doubling and differential addition, and the 4-candidate reconstruction bound under `N < 2*M` `[pcc:unverified]`.
4. **Concrete `secp256k1` Certification (`secp256k1_twist_gcd_one`, `secp256k1_hom_to_twist_vanishing`, `secp256k1_generator_unique_fiber_7`, `secp256k1_rho_work_ge_2pow128`, `secp256k1_cold_wall_certificate`):** Proves `Nat.gcd secp256k1_N secp256k1_M = 1` via exact verified 256-bit Bézout identity (`u * N = v * M + 1`), proves `Hom(secp256k1, twist) = {0}` with **zero axioms**, verifies `secp256k1` generator membership on unique fiber `b = 7`, and certifies `W^2 >= secp256k1_N -> W >= 2^{128}` `[pcc:unverified]`.

## 7. Preregistered Prediction Audit & Limitations

All six preregistered predictions (`P1`–`P6` in `PREDICTIONS.md`) passed without post-hoc adjustment (`total_wall_s = 0.458 s` native / `0.460 s` `benchrec`, `commit_dirty: false`) `[pcc:unverified]`.

- **Scope & Limitations:** Our active-oracle positive controls operate on prime-order short-Weierstrass curves over `12..22b` prime fields and our cold cohort benchmark spans `12..18b` (`28,000` fiber/perturbation targets and `112` Pollard rho solves). While the empirical measurements are finite-bit instances (`[pcc:unverified]`), the algebraic obstructions — unique `b`-fiber disjointness, `gcd(N, #E^d) = 1`, and `Hom(E(F_p), E^d(F_p)) = {0}` — are proved unconditionally for all non-supersingular prime-order curves (and specifically for `secp256k1`) in Panel 5.
- **Implication for Cryptographic Practice:** Point-on-curve validation (`y^2 == x^3 + a*x + b mod p`) completely defeats both active `BMM` invalid-curve attacks and active `x`-only twist attacks. In the cold `(G, Q)` prime-field ECDLP model, twist smoothness (even `19`-smooth `#E^d`) provides zero cryptanalytic leverage against prime-order `E(F_p)`.
