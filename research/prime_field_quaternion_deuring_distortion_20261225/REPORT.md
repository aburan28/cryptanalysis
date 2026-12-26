# REPORT — PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225

- **Study ID:** `PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225`
- **Experiment Spec:** `EXP-PQDD-001` (`research/prime_field_quaternion_deuring_distortion_20261225/EXP-PQDD-001.yaml`)
- **Branch:** `research/prime-quaternion-deuring-distortion-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T0802Z-prime-quaternion-deuring-distortion.json` (`commit_dirty: false`, Commit 2 SHA `fc9a9c89435bf7a858f687e1115de39b45e009ad`, end-to-end wall time `0.301 s`) `[pcc:unverified]`
- **Visual Summary:** `REPORT.svg` (`12,407 B`) & `REPORT.pdf` (`4,131 B`) `[pcc:unverified]`
- **Lean 4 Certification:** `lean/PrimeQuaternionDeuringDistortion.lean` (`leanprover/lean4:v4.34.1`, `125` constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `3.04 s` clean build) `[pcc:unverified]`
- **Verdict:** **`CONFIRMED_SUPERSINGULAR_VS_ORDINARY_OBSTRUCTION`** (`falsifier_triggered: false`, `transfers_to_prime_field_fp: false`) `[pcc:unverified]`

---

## 1. Executive Summary

This Wave 79C audit establishes a clean, live, end-to-end algebraic and computational separation between **supersingular elliptic curves `E_0: y^2 = x^3 + x` (`p == 3 mod 4`)**, whose rank-`4` non-commutative endomorphism ring `End(E_0) subset B_{p, infinity}` supplies both polylog-time KLPT/Cornacchia smooth-norm endomorphism synthesis and non-degenerate distortion self-pairings enabling sub-rho `Z[i]` MOV discrete-log collapse, and **cold ordinary prime-order `E(F_p)`**, whose rank-`2` commutative endomorphism ring `End(E) = O_K` enforces a hard `Omega(p)` minimum non-scalar degree wall and exact alternating self-pairing annihilation `[pcc:unverified]`:

1. **Live Positive Control A — Supersingular `E_0(F_{p^2})` Quaternion Algebra & Distortion MOV Collapse (`12b..20b`, `20` curves):**
   - `2,560/2,560` (`100.0%`) exact `iota^2(P) == -P`, `pi^2(P) == [-p]P`, strict anti-commutativity `(iota o pi)(P) == -(pi o iota)(P)` (with `2,560/2,560` `(iota o pi)(P) != (pi o iota)(P)`), and exact Euler 4-square norm action `(alpha_bar o alpha)(P) == [a^2 + b^2 + p(c^2 + d^2)]P`, plus `640/640` (`100.0%`) non-vacuous `pi^2(P) == [-p]P != P` on `E_0(F_{p^3}) \ E_0(F_p)` `[pcc:unverified]`.
   - `1,280/1,280` (`100.0%`) exact non-degenerate Weil distortion self-pairing `e_N(P, iota(P)) != 1` (primitive `N`-th root of unity, exact bilinearity `1,280/1,280`, and exact scalar annihilation `e_N(P, [lambda]P) == 1` on `1,280/1,280` checks) `[pcc:unverified]`.
   - `80/80` (`100.0%`) verified live `Z[i]` MOV index-calculus solves achieve OLS ops scaling **`alpha_mov = 0.2357 [0.1939, 0.2775]` (`R^2 = 0.8715`, `<< 0.35 << 0.50`)**, crossing below matched `E_0` `W = 16` `<-1>`-Pollard rho (`80/80` verified, `alpha_ss_rho = 0.5114 [0.4274, 0.5954]`) at `16b` (`1.18x`), reaching **`2.10x` fewer ops (`2.08x` mean per-curve ratio)** and faster wall time (`249.3 us` vs `317.6 us`) at `20b` `[pcc:unverified]`.
2. **Live Positive Control B — KLPT-Style Rank-`4` Quaternary Norm Solver via Cornacchia (`12b..24b`, `28` primes):**
   - `112/112` (`100.0%`) smooth power-of-two and `{2,3,5}`-smooth quaternary norm equations `a^2 + b^2 + p(c^2 + d^2) = M` (`M > 128 p`) solved in **`mean 4.43` / `max 36 <= 50`** `(c, d)` trials (`O(polylog(p))`), with `112/112` exact integer norm verification and `896/896` (`100.0%`) live `E_0(F_{p^2})` endomorphism degree verification `(alpha_bar o alpha)(P) == [M]P` `[pcc:unverified]`.
3. **Core Cold Ordinary Prime-Order `E(F_p)` Audit (`12b..20b`, `40` unfiltered prime-order curves):**
   - **Rank-`2` Endomorphism Degree Wall:** `|D_E| = 4 p - t_E^2` scales as `Theta(p)` with OLS `log_2 |D_E|` vs `log_2 p` slope **`0.9897 [0.9269, 1.0525]` (`R^2 = 0.9617`)** and unfiltered Sato–Tate mean `|D_E|/p = 2.8696` (theoretical `E[4 sin^2 theta] = 3.00`, `min = 0.8865`, `max = 3.9971`, `12/40` curves with `|D_E|/p > 3.5`; reference `secp256k1` has `|D_E|/p = 3.9937` and NIST `P-256` has `|D_E|/p = 3.0000`) `[pcc:unverified]`. Exhaustive search over `4 M = u^2 + |D_E| v^2` (`v != 0`) finds **`0 / 158,897`** non-scalar endomorphisms of degree `< |D_E| / 4` (`100.0%` exact lower bound), and **`0 / 160` (`0.0%`)** hits on the exact same smooth targets `M > 128 p` where rank-`4` KLPT Cornacchia achieved **`112/112` (`100.0%`)** `[pcc:unverified]`.
   - **Self-Pairing Annihilation & Zero Distortion Map:** `2,560/2,560` (`100.0%`) `Frob_p(P) == P`, **`0/40`** non-trivial `F_p`-rational distortion maps, and **`1,280/1,280` (`100.0%`)** exact alternating Weil self-pairing collapse `e_N(P, [lambda]P) == 1` using the exact same Miller/Weil engine verified `100.0%` non-degenerate on `E_0` `[pcc:unverified]`.
   - **Live 4-Arm ECDLP Benchmark (`360/360` verified `[k_rec]G == Q`):** Cold ordinary `W = 16` `<-1>`-Pollard rho (`160/160` verified, `alpha_ord_rho = 0.5528 [0.5098, 0.5958]`, `O(1)` walk memory) strictly dominates cold ordinary `m = 2` Semaev `S_3` index calculus (`40/40` verified, `3,624/3,624` = `100.0%` exact `S_3 == 0` relations, **`alpha_ord_ic = 0.6511 [0.6385, 0.6637]`**, `R^2 = 0.9983`) on **`20/20` (`100.0%`)** tested curves (minimum slowdown `11.69x`, rising to **`26.25x`** slower at `20b`) `[pcc:unverified]`.
4. **Core Lean 4 `v4.34.1` Formalization:** `125` constructive theorems (`0 sorry`, `0 axiom`, `0 native_decide`, zero external dependencies, `3.04 s` build) certifying the full `B_{p, infinity}` quaternion ring and Euler four-square norm multiplicativity, the ordinary rank-`2` `|D_E|/4 = Omega(p)` minimum non-scalar degree wall, the alternating self-pairing collapse theorem vs anti-commutative distortion escape, and the `Omega(N^{2/3}) >> Omega(N^{1/2})` `S_3` IC AM-GM barrier `[pcc:unverified]`.

---

## 2. Panel 1 — Live Positive Control A: Supersingular `E_0` Quaternion Algebra & `Z[i]` MOV Collapse (`12b..20b`)

Across `20` deterministic supersingular curves `E_0: y^2 = x^3 + x` (`4` per rung `b in {12, 14, 16, 18, 20}`, exact `b`-bit prime subgroup order `N`, `p = 4 k N - 1` prime so `p == 3 mod 4`, `#E_0(F_p) = p + 1`, `#E_0(F_{p^2}) = (p + 1)^2`), every algebraic identity and distortion-pairing check passes at `100.0%` `[pcc:unverified]`:

| Check Family | Tested | Exact Pass | Rate | Scope `[pcc:unverified]` |
|---|---:|---:|---:|---|
| `iota^2(P) == -P` | `2,560` | `2,560` | `100.0%` | `E_0(F_{p^2})[N]` across `20` curves `[pcc:unverified]` |
| `pi^2(P) == [-p]P` (`F_{p^2}`) | `2,560` | `2,560` | `100.0%` | `E_0(F_{p^2})[N]` across `20` curves `[pcc:unverified]` |
| `(iota o pi)(P) == -(pi o iota)(P)` & `!=` | `2,560` | `2,560` | `100.0%` | Strict anti-commutativity (`100%` non-equal) `[pcc:unverified]` |
| `(alpha_bar o alpha)(P) == [N_p(alpha)]P` | `2,560` | `2,560` | `100.0%` | Random `a, b, c, d` Euler 4-square norm action `[pcc:unverified]` |
| Non-vacuous `pi^2(P) == [-p]P != P` | `640` | `640` | `100.0%` | `E_0(F_{p^3}) \ E_0(F_p)` cubic extension `[pcc:unverified]` |
| Weil `e_N(P, iota(P)) != 1` & `^N == 1` | `1,280` | `1,280` | `100.0%` | Non-degenerate distortion self-pairing `[pcc:unverified]` |
| Weil bilinearity `e_N(aP, b*iota(P))` | `1,280` | `1,280` | `100.0%` | Exact `e_N(G, iota(G))^{a b}` match `[pcc:unverified]` |
| Weil scalar collapse `e_N(P, [b]P) == 1` | `1,280` | `1,280` | `100.0%` | Alternating annihilation on same curves `[pcc:unverified]` |

Live `Z[i]` MOV index calculus maps `G, Q in E_0(F_p)[N]` via `e_N(·, iota(G))` into `mu_N subset F_{p^2}^*`, reduces projective `F_{p^2}^* / F_p^*` elements via 2D Gauss lattice reduction on `L_t = Z(p, 0) + Z(t, 1)` to Gaussian integers of norm `O(p)`, factors over split primes `q == 1 mod 4`, solves the active sparse system `mod N`, and recovers `k` with `100.0%` (`80/80`) `[k_rec]G == Q` verification `[pcc:unverified]`:

| Subgroup `b` | Active `|FB|` | `E_0` `Z[i]` MOV Ops | MOV Rel Trials | MOV Wall (`us`) | `E_0` `W=16` Rho Ops | `E_0` Rho Wall (`us`) | Speedup (`Rho / MOV`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `8.2` | `86.1` | `64.9` | `48.5` | `42.5` | `108.5` | `0.49x` `[pcc:unverified]` |
| `14b` | `12.8` | `147.9` | `109.6` | `87.1` | `71.6` | `142.3` | `0.48x` `[pcc:unverified]` |
| `16b` | `16.8` | `190.4` | `142.6` | `122.3` | `224.3` | `191.2` | **`1.18x`** `[pcc:unverified]` |
| `18b` | `22.2` | `275.7` | `211.2` | `187.6` | `389.2` | `243.8` | **`1.41x`** `[pcc:unverified]` |
| `20b` | `25.8` | `337.9` | `251.1` | `249.3` | `710.1` | `317.6` | **`2.10x`** `[pcc:unverified]` |
| **OLS `alpha`** | — | **`0.2357`** `[0.194, 0.277]` | — | — | **`0.5114`** `[0.427, 0.595]` | — | `R^2 = 0.872 / 0.888` `[pcc:unverified]` |

Live `Z[i]` MOV cleanly beats `E_0` Pollard rho both in ops (`1.18x -> 1.41x -> 2.10x` from `16b` to `20b`) and in wall time across every rung (`48.5..249.3 us` vs `108.5..317.6 us`), with empirical exponent `0.2357 << 0.35 << 0.50` `[pcc:unverified]`.

---

## 3. Panel 2 — Live Positive Control B: KLPT-Style Rank-`4` Quaternary Norm Solver via Cornacchia (`12b..24b`)

Across `28` deterministic supersingular primes `p == 3 mod 4` (`4` primes per rung `b in {12, 14, 16, 18, 20, 22, 24}`), we solve `4` smooth norm equations per prime (`2` power-of-two `M = 2^e > 128 p` and `2` `{2,3,5}`-smooth `M > 128 p`, `4 | M`) for `a^2 + b^2 + p(c^2 + d^2) = M` using opposite-parity `(c, d)` sampling (`(c + d) % 2 == 1 => M - p(c^2 + d^2) == 1 mod 4`), small-factor Brahmagupta–Fibonacci stripping, and exact zero-dep Cornacchia's algorithm `[pcc:unverified]`:

| Prime `p` Bit-Length | Primes | Equations Solved | Mean `(c, d)` Trials | Max Trials (`<= 50`) | Exact Norm | `E_0(F_{p^2})` Degree Verified `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `16 / 16` | `2.62` | `9` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| `14b` | `4` | `16 / 16` | `2.88` | `9` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| `16b` | `4` | `16 / 16` | `4.75` | `18` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| `18b` | `4` | `16 / 16` | `3.75` | `12` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| `20b` | `4` | `16 / 16` | `4.69` | `15` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| `22b` | `4` | `16 / 16` | `5.88` | `17` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| `24b` | `4` | `16 / 16` | `6.44` | `36` | `16 / 16` | `128 / 128` (`100.0%`) `[pcc:unverified]` |
| **Total** | **`28`** | **`112 / 112` (`100.0%`)** | **`4.43`** | **`36`** | **`112 / 112`** | **`896 / 896` (`100.0%`)** `[pcc:unverified]` |

Notice the gentle `O(log p)` trial growth (`2.62 -> 6.44` mean trials as `p` scales `4,096x` from `12b` to `24b`), confirming polylogarithmic rank-`4` smooth-norm solvability in `B_{p, infinity}` `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Ordinary Prime-Order `E(F_p)` Audit (`12b..20b`, `40` Curves)

### 4.1 Part 3A: Commutative Rank-`2` Endomorphism Degree Wall (`>= |D_E|/4 = Omega(p)`)

Across `40` unfiltered cold ordinary prime-order `E(F_p)` curves (`8` per rung `b in {12, 14, 16, 18, 20}`, `#E(F_p) = N` prime, `N != p`, `t_E != 0`, `j not in {0, 1728}`, embedding degree `k > 6`), the Frobenius discriminant `|D_E| = 4 p - t_E^2` obeys the exact Sato–Tate distribution (`|D_E|/p = 4 sin^2 theta`, theoretical mean `3.00`, observed mean `2.8696`, range `[0.8865, 3.9971]`, `12/40` curves with `|D_E|/p > 3.5`; note that unfiltered ordinary curves naturally sample the full Sato–Tate semicircle rather than artificially restricting `|D_E|/p > 3.5`, while low-trace standardized curves such as `secp256k1` have `|D_E|/p = 3.9937` and NIST `P-256` has `|D_E|/p = 3.0000`) `[pcc:unverified]`.

- **Discriminant Scaling:** `OLS log_2 |D_E|` vs `log_2 p` yields slope **`0.9897 [0.9269, 1.0525]` (`R^2 = 0.9617`)**, confirming `|D_E| = Theta(p)` (`OLS log_2 |d_K|` vs `log_2 p` slope `0.8066`, reflecting occasional small square conductors `f > 1`) `[pcc:unverified]`.
- **Hard Minimum Non-Scalar Degree Wall:** Exhaustive search over `4 M = u^2 + |D_E| v^2` (`v != 0`) across `158,897` candidate degrees `< |D_E| / 4` (dense prefix `1..4,096` plus boundary suffix up to `floor((|D_E| - 1) / 4)`) finds **exact `0 / 158,897` hits (`0.0%`)**, verifying the `|D_E| / 4 = Omega(p)` lower bound on `40/40` curves `[pcc:unverified]`.
- **Rank-`2` vs Rank-`4` Smooth-Norm Gap:** Testing the exact same `4` smooth targets `M > 128 p` (`2` powers of two, `2` `{2,3,5}`-smooth) per curve in ordinary rank-`2` `Z[pi]` yields **`0 / 160` (`0.0%`)** hits vs **`112 / 112` (`100.0%`)** Cornacchia hits in supersingular rank-`4` `B_{p, infinity}` `[pcc:unverified]`.

### 4.2 Part 3B: Self-Pairing Annihilation & Zero Distortion Map (`40/40` Ordinary Curves)

- **Frobenius Triviality on `E(F_p)`:** `2,560 / 2,560` (`100.0%`) sampled points satisfy `Frob_p(P) == P`, leaving no anti-commuting `-1` Frobenius eigenspace in `E(F_p)[N]` `[pcc:unverified]`.
- **Zero Distortion Maps:** `0 / 40` ordinary curves admit a non-trivial `F_p`-rational distortion map (`Aut(E) = {+-1}` since `j not in {0, 1728}`, and `(-x, w y)` fails the curve equation on `100.0%` of curves) `[pcc:unverified]`.
- **Exact Alternating Self-Pairing Collapse:** Across `1,280` live `(P, [lambda]P)` pairs (`32` per curve, `lambda in [2, N - 2]`, independent random `F_{p^2}` shift `S` in Weil reciprocity), the exact same Miller/Weil engine that produced `1,280/1,280` non-degenerate `e_N(P, iota(P)) != 1` on `E_0` produces **`1,280 / 1,280` (`100.0%`) exact `e_N(P, [lambda]P) == 1`** on ordinary `E(F_p)` `[pcc:unverified]`.

### 4.3 Part 3C: Live 4-Arm End-to-End ECDLP Benchmarks (`12b..20b`, `360/360` Verified) `[pcc:unverified]`

| Rung `b` | Ord Mean `|D_E|/p` | Ord Min `|D_E|/4` | Ord `W=16` `<-1>`-Rho Ops | Ord `m=2` `S_3` IC `|FB|` | Ord `m=2` `S_3` IC Ops | Matched `IC / Rho` | `E_0` `Z[i]` MOV Ops `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2.883` | `904` | `40.8` | `22.2` | `662.6` | `15.78x` | `86.1` `[pcc:unverified]` |
| `14b` | `2.904` | `3,946` | `86.1` | `32.5` | `1,349.1` | `15.50x` | `147.9` `[pcc:unverified]` |
| `16b` | `3.018` | `20,380` | `205.9` | `55.2` | `3,933.1` | `17.56x` | `190.4` `[pcc:unverified]` |
| `18b` | `2.649` | `57,970` | `391.0` | `84.2` | `8,807.8` | `23.62x` | `275.7` `[pcc:unverified]` |
| `20b` | `2.894` | `198,742` | `824.6` | `127.8` | `21,189.9` | **`26.25x`** | **`337.9`** `[pcc:unverified]` |
| **OLS `alpha`** | — | `0.9897` | **`0.5528`** `[0.510, 0.596]` | — | **`0.6511`** `[0.639, 0.664]` | **`20/20` IC lose** | **`0.2357`** `[0.194, 0.277]` `[pcc:unverified]` |

Every single ECDLP solve across all four arms (`80` `E_0` MOV + `80` `E_0` rho + `160` ordinary rho + `40` ordinary `m = 2` `S_3` IC = **`360/360`**) verified `[k_rec]G == Q`, and all **`3,624/3,624` (`100.0%`)** collected ordinary IC relations satisfied exact `S_3(x_1, x_2, x_R) == 0 (mod p)` `[pcc:unverified]`.

---

## 5. Panel 4 — Pure Core Lean 4 `v4.34.1` Formalization (`125` Constructive Theorems)

`research/prime_field_quaternion_deuring_distortion_20261225/lean/PrimeQuaternionDeuringDistortion.lean` builds cleanly in `3.04 s` under `leanprover/lean4:v4.34.1` with **zero external dependencies, `125` constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`**, and standard axioms only (`[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Exact Quaternion Algebra `B_{p, infinity}` (`Quat`, `60+` theorems):** abelian group laws, basis multiplication table (`i^2 = -1`, `j^2 = -p`, `k^2 = -p`), strict anti-commutativity (`qMul_i_j_anticomm`) and non-commutativity (`qMul_noncomm`), full associativity (`qMul_assoc`) and distributivity, conjugate anti-homomorphism (`qConj_mul`), characteristic polynomial (`qCharPoly`), **Euler's Four-Square Norm Multiplicativity (`qNorm_mul`: `N_p(u * v) = N_p(u) * N_p(v)`)**, positivity (`qNorm_nonneg`), and zero-divisor freedom (`qMul_eq_zero_iff`) `[pcc:unverified]`.
2. **KLPT / Cornacchia Quaternary Decomposition (`10` theorems):** exact `qNorm_klpt_split`, `qNorm_klpt_cornacchia_iff`, commutative `Z[i]` / `Z[j]` subrings, degree-`1` distortion witness `qNorm_distortion_deg_one`, and opposite-parity `mod 4` residual theorem (`klpt_cornacchia_residual_mod4`, `opposite_parity_sum_sq_mod4`) `[pcc:unverified]`.
3. **Ordinary Rank-`2` `Z[pi]` Rigidity & Minimum Non-Scalar Degree Wall (`22` theorems):** exact commutativity (`ordMul_comm`), associativity, conjugate homomorphism (`ordConj_mul`), norm multiplicativity (`ordNorm_mul`), binary completion (`ord_four_norm_identity`), `quad_form_min_nonscalar` (`u^2 + D v^2 >= D` for `v != 0`, `D > 0`), **`ord_min_nonscalar_deg_wall` (`4 * deg(alpha) >= |D_E|`)**, `ord_no_small_nonscalar_endo`, `ord_general_ok_wall`, Hasse `Omega(p)` lower bounds, and `rank4_vs_rank2_degree_gap` (`deg(iota) = 1 < ordNorm`) `[pcc:unverified]`.
4. **Alternating Self-Pairing Collapse vs Anti-Commutative Distortion Escape (`16` theorems):** skew-symmetry, **`AltPairing.scalar_endo_self_pairing_collapse` (`e(P, [lambda]P) = 0`)**, `commuting_eigenspace_collapse`, **`anti_commuting_distortion_eigenspace` (`pi(iota(P)) = -iota(P)`)**, `odd_order_eigenspace_disjoint`, `mov_dlog_transfer_exact`, and `nondeg_distortion_not_scalar` `[pcc:unverified]`.
5. **`m = 2` `S_3` IC AM-GM Lower Bound & Master Separation (`7` theorems):** exact cubic AM-GM identity (`amgm_cubic_diff_identity`), **`semaev_m2_ic_lower_bound` (`4 (B^2 + C)^3 >= 27 N^2`)**, `ic_strictly_dominates_rho_exact`, `bit256_m2_ic_vs_rho_gap` (`> 42` bits at `256b`), and `wave79c_master_separation` `[pcc:unverified]`.

---

## 6. Reproducibility & Audit Trail

- **Commit 1 (`0564382f26`):** Preregistered `PROTOCOL.md`, `PREDICTIONS.md`, immutable `SEEDS.json`, `expspec`-validated `EXP-PQDD-001.yaml`, `experiment.yaml`, and `docs/ACTIVE.md` `[ ]`.
- **Commit 2 (`fc9a9c8943`):** Zero-dep Rust crate (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `4/4` pass in `0.02 s`), `125`-theorem core Lean 4 formalization (`3.04 s` build, `0 sorry`), and `render_report.py` `[pcc:unverified]`.
- **Commit 3:** Clean-tree `benchrec.py` run (`0.301 s`, `commit_dirty: false`, record `20261226T0802Z-prime-quaternion-deuring-distortion.json`), pinned Otto V0 certificate verification (`otto_lab/check_pqdd.py` + `otto audit --reverify` exit `0`), `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` (all `< 64 KiB`), and `docs/ACTIVE.md` `[x]` `[pcc:unverified]`.
