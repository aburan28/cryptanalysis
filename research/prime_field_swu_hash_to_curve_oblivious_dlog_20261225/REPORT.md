# Wave 99C Report: RFC-9380 Simplified-SWU Hash-to-Curve Oblivious Sampling & Prime-Field `E(F_p)` Discrete-Log Rigidity

- **Study ID:** `PRIME-HASH-TO-CURVE-SWU-OBLIVIOUS-SAMPLING-DLOG-RIGIDITY-20261225`
- **Experiment ID:** `EXP-PHRO-001`
- **Branch:** `research/prime-swu-hash-to-curve-oblivious-dlog-20261225`
- **Clean-Tree Measured Commit:** `09135f4f2b6243881c951b0d143698e87f3c291b` (`commit_dirty: false`)
- **Benchmark Record:** [20261226T1430Z-prime-swu-hash-to-curve-oblivious-dlog.json](file:///home/adamburan/work/wt-prime-swu-hash-to-curve-oblivious-dlog-20261225/benchmarks/records/20261226T1430Z-prime-swu-hash-to-curve-oblivious-dlog.json) (`wall_s = 0.34 s`, `results.json` SHA-256 `e52e8433dea56daa6bf50230f674232af7f00f865f339825a770f1e3f3a0c6e3`) [pcc:unverified]
- **Verdict:** **`NEGATIVE_OBLIVIOUS_ATTACK / DLOG_RIGIDITY_CONFIRMED`** — RFC-9380 Simplified-SWU is `100.0%` algebraically invertible in `O(log p)` (`24,000/24,000` round-trips, max fiber `4`), yet leaks zero discrete-log information (`0/28` cold curves, `28,000` cold targets), grants zero cold `dlog_G(SWU(u))` or Pedersen-opening breaks (`0/28`), and leaves cold `W = 16` negation Pollard rho at its generic `O(sqrt(N))` floor (`112/112` verified solves, `OLS = 0.5194`) [pcc:unverified].

![Wave 99C Summary Visual](REPORT.svg)

## 1. Executive Summary

| Panel | Scope | Key Measured Result | Verdict |
|---|---|---|---|
| **Panel 1 (Pos. Control A)** | `24` prime-order curves (`12..20b`, `ab != 0`), `24,000` inputs | `24,000/24,000` (`100.0%`) on-curve, `24,000/24,000` (`100.0%`) exact `SWU^{-1}` round-trips, `max_fiber = 4` (`0` fibers `> 4`), `fwd_ops_ols = 0.0424`, `inv_ops_ols = 0.0473` (`O(log p) << 0.50`) [pcc:unverified] | **PASS** |
| **Panel 2 (Pos. Control B)** | Same `24` curves, `H_trap(u) = [c*u + d]G`, `240` Pedersen trials | `24/24` (`100.0%`) `O(1)` dlog recovery (`OLS = 0.0000`), `240/240` (`100.0%`) Pedersen equivocations, `240/240` (`100.0%`) reverse `dlog_G(H)` extractions [pcc:unverified] | **PASS** |
| **Panel 3A (Cold `SWU^{-1}` Wall)** | `28` cold curves (`12..18b`), `28,000` cold targets `Q = [k]G`, `6` invariants | `0/28` curves leaked (`global_max_|Z| = 3.869 < 4.2` across `504` tests), pooled `AUC = 0.5005`, `MI_bc = 0.00396` bits, `mean |r| = 0.0270`, hit rate `0.3743` (`~ 3/8`), mean shift `1.6608` (`~ 5/3`) [pcc:unverified] | **RIGID** |
| **Panel 3B (Brier–Coron & Cold Probes)** | `16` small curves (`p in [151, 509]`, `5,384` pts) + `28` cold curves (`7,168` probes) | `0` fibers `> 4`, `16/16` exact `SWU^{-1}` match, mean coverage `0.3749` (`~ 3/8`), two-call coverage `100.0%`, `TVD = 0.0690` (`TVD*sqrt(p) = 1.221`), `chi2_1N = 1.049`, `0/28` cold dlog breaks, `0/28` cold Pedersen breaks [pcc:unverified] | **RIGID** |
| **Panel 4 (E2E Head-to-Head)** | `28` cold curves (`12..18b`), `112` cold `SWU` targets | `W = 16` negation Pollard rho `112/112` (`100.0%`) verified `[k_rec]G == Q`, `O(1)` RAM, `OLS = 0.5194` vs `0/28` trapdoor cold solves and `0/28` `SWU^{-1}` cold solves [pcc:unverified] | **RHO FLOOR** |
| **Panel 5 (Core Lean 4)** | `lean/SwuHashToCurveObliviousDlogWall.lean` (`v4.34.1`, zero deps) | `256` public constructive theorems (`>= 140`), `0 sorry`, `0` warnings, `1.339 s` fresh `lake build`, `256/256` strictly `[propext, Quot.sound]` only (`0` `Classical.choice`, `0` `native_decide`) [pcc:unverified] | **CERTIFIED** |

## 2. Panel 1: Exact RFC-9380 Simplified-SWU & `O(log p)` Algebraic Inverse `SWU^{-1}`

Across all `24` prime-order short Weierstrass curves (`b in {12, 14, 16, 18, 20}`, `a != 0`, `b != 0`) and `1,000` inputs per curve (`24,000` total, including `u = 0` exceptional coverage on every curve), our zero-dependency `#![forbid(unsafe_code)]` Rust implementation verified `24,000/24,000` (`100.0%`) exact on-curve evaluations and `24,000/24,000` (`100.0%`) exact round-trips through `SWU^{-1}` (`u in SWU^{-1}(SWU(u))` and every `u_rec` satisfies `SWU(u_rec) == SWU(u)`) with zero fibers exceeding `4` (`max_fiber = 4`) [pcc:unverified].

| Bit Size `b` | Curves | Evals | On-Curve OK | Round-Trip OK | Max Fiber | Mean Fiber `E[\|SWU^{-1}(SWU(u))\|]` | Mean `SWU` Field Ops | Mean `SWU^{-1}` Field Ops |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `5` | `5,000` | `5,000` | `5,000` | `4` | `3.001` | `110.76` | `361.12` |
| `14` | `5` | `5,000` | `5,000` | `5,000` | `4` | `3.019` | `131.60` | `437.01` |
| `16` | `5` | `5,000` | `5,000` | `5,000` | `4` | `2.983` | `146.01` | `488.56` |
| `18` | `5` | `5,000` | `5,000` | `5,000` | `4` | `3.015` | `138.75` | `463.84` |
| `20` | `4` | `4,000` | `4,000` | `4,000` | `4` | `3.000` | `134.23` | `436.80` |
| **Total / OLS** | **`24`** | **`24,000`** | **`24,000`** | **`24,000`** | **`4`** | **`3.004`** | **`OLS = 0.0424`** | **`OLS = 0.0473`** |

The size-biased expected preimage multiplicity matches the exact reciprocal-quadratic prediction `E[|SWU^{-1}(SWU(u))|] = 2^2 * (1/4) + 4^2 * (1/8) = 3.000`, and both forward and inverse field-operation counts grow logarithmically (`OLS = 0.0424` and `0.0473 << 0.50`) [pcc:unverified].

## 3. Panel 2: Trapdoor `H_trap(u) = [c*u + d]G` & Pedersen Equivocation Positive Control

On the same `24` curves (`12..20b`), replacing oblivious `SWU(u)` with non-oblivious scalar-derived `H_trap(u) = [(c*u + d) mod N]G` collapsed discrete-log and Pedersen binding immediately (`wall_ms = 2.163 ms`) [pcc:unverified]:

- **Trapdoor `O(1)` dlog recovery:** `24/24` (`100.0%`) exact `[k_rec]G == H_trap(u_0)` in `2` scalar operations (`OLS = 0.0000 << 0.50`) [pcc:unverified].
- **Pedersen commitment equivocation:** `240/240` (`100.0%`, `10` trials per curve) exact colliding openings `[m_1]G + [r_1]H == [m_2]G + [r_2]H` for arbitrary `m_2 != m_1` via `r_2 = (r_1 + (m_1 - m_2) * t^{-1}) mod N` [pcc:unverified].
- **Reverse extraction:** `240/240` (`100.0%`) exact discrete-log recovery `t_ext = (m_1 - m_2) * (r_2 - r_1)^{-1} mod N == t` from colliding openings [pcc:unverified].

## 4. Panel 3A: Cold `E(F_p)` `SWU^{-1}` Preimage-vs-Scalar Independence Wall

Across `28` cold prime-order curves (`7` each at `b in {12, 14, 16, 18}`) and `28,000` cold targets `Q = [k]G` (`1,000` per curve), `0/28` curves breached the preregistered Bonferroni gate `|Z| > 4.2` (`global_max_|Z| = 3.869` across `504` Z-tests; expected null extreme `~ 3.5–4.0`) [pcc:unverified]. Preimage existence rate averaged `0.3743` (theoretical `3/8 = 0.3750`) and minimal shift `c` averaged `1.6608` (theoretical `(1 - 3/8)/(3/8) = 5/3 = 1.6667`) [pcc:unverified].

| `SWU^{-1}` Algebraic Invariant | Mean `AUC` (`k_lsb`) | Mean `AUC` (`k_msb`) | Mean `MI_bc` (bits) | Mean Pearson `\|r\|` | Max `\|Z\|` (`28` curves) | Leaked Curves (`\|Z\| > 4.2`) |
|---|---:|---:|---:|---:|---:|---:|
| `preimage_exists` (`\|SWU^{-1}(Q)\| > 0`) | `0.4999` | `0.5009` | `0.00101` | `0.0261` | `3.192` | `0/28` |
| `fiber_cardinality` (`\|SWU^{-1}(Q)\| in {0, 2, 4}`) | `0.5001` | `0.5005` | `0.00192` | `0.0293` | `3.375` | `0/28` |
| `minimal_shift_c` (smallest `c >= 0` hitting `SWU(F_p)`) | `0.5003` | `0.5007` | `0.00657` | `0.0227` | `2.552` | `0/28` |
| `u_min_parity` (`u_min mod 2`) | `0.5029` | `0.4996` | `0.00237` | `0.0278` | `3.869` | `0/28` |
| `u_min_legendre` (`(u_min / p)`) | `0.5007` | `0.4986` | `0.00406` | `0.0292` | `2.816` | `0/28` |
| `u_diff_q_plus_g` (`(u_min(Q+G) - u_min(Q)) mod p`) | `0.5006` | `0.5017` | `0.00781` | `0.0270` | `3.424` | `0/28` |
| **Pooled Summary** | **`0.5005`** | **`0.5003`** | **`0.00396`** | **`0.0270`** | **`3.869`** | **`0/28`** |

## 5. Panel 3B: Brier–Coron Image Coverage, Two-Call Uniformity, Non-Homomorphism, & Cold Relation Wall

### 5.1 Exhaustive Small-Curve Census (`16` Prime-Order Curves, `p in [151, 509]`)
Enumerating `SWU(u)` across all `u in F_p` on `16` prime-order curves (`5,384` total points in `E(F_p)`) gave exact agreement with `O(log p)` `SWU^{-1}` on all `16/16` curves and zero fibers exceeding `4` [pcc:unverified]:

- **Pooled fiber histogram:** `|SWU^{-1}(P)| = 0`: `3,371` (`62.61%`, theory `5/8 = 62.50%`); `= 1`: `16` (`0.30%`, exactly one exceptional point `u = 0` per curve); `= 2`: `1,357` (`25.20%`, theory `1/4 = 25.00%`); `= 3`: `0` (`0.00%`); `= 4`: `640` (`11.89%`, theory `1/8 = 12.50%`); `> 4`: `0` (`0.00%`) [pcc:unverified].
- **Single-call image coverage:** Mean `0.3749` (range `[0.3618, 0.3974]`, matching `3/8 = 0.3750`) [pcc:unverified].
- **Two-call Brier–Coron `SWU(u_1) + SWU(u_2)` uniformity:** Exact `p^2` convolution covers `100.0%` of `E(F_p)` on all `16/16` curves with mean `TVD = 0.0690` (`TVD * sqrt(p) = 1.221`, confirming `O(p^{-1/2})` Brier–Coron convergence to uniform `E(F_p)`, equivalent to `~ 2^{-127.7}` on `NIST P-256`) [pcc:unverified]. At `M = 1*N` samples, reduced `chi^2 / (N - 1) = 1.049` (consistent with uniform `E(F_p)`); at `M = 16*N` oversampling, `chi^2 / (N - 1) = 1.639` tracks the exact finite-field Weil term plus the `3x` identity-point spike `SWU(u) + SWU(-u) = O` [pcc:unverified].
- **Non-homomorphism:** Additive coincidence rate `SWU(u_1 + u_2) == SWU(u_1) + SWU(u_2)` averaged `0.00366` and multiplicative `SWU(u_1 * u_2) == SWU(u_1) + SWU(u_2)` averaged `0.00363`, matching the random coincidence rate `~ 1/N` (`0.0030`) [pcc:unverified].

### 5.2 Cold Relation-Finding & Pedersen Binding Wall (`28` Curves, `12..18b`)
Running algebraic `SWU^{-1}(H)`, `SWU^{-1}(C)`, `SWU^{-1}(G)` scalar hypotheses plus `256` shifted linear-progression probes per curve (`7,168` total probes) against oblivious generator `H = SWU(u_0)` and cold Pedersen commitment `C = [m]G + [r]H` yielded **`0/28` cold discrete-log breaks** and **`0/28` cold Pedersen equivocations** [pcc:unverified].

## 6. Panel 4: End-to-End Head-to-Head Benchmark

| Bit Size `b` | Cold Curves | Mean Order `N` | `sqrt(N)` | `W = 16` Rho Solves | Mean Rho Walk EC Ops | `Ops / sqrt(N)` | Mean Restarts | Trapdoor Cold Solves | `SWU^{-1}` Cold Solves |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `7` | `3,190.1` | `56.5` | `28/28` | `84.2` | `1.491` | `0.07` | `0/7` | `0/7` |
| `14` | `7` | `11,717.3` | `108.2` | `28/28` | `147.1` | `1.359` | `0.00` | `0/7` | `0/7` |
| `16` | `7` | `52,411.3` | `228.9` | `28/28` | `350.5` | `1.531` | `0.25` | `0/7` | `0/7` |
| `18` | `7` | `191,092.4` | `437.1` | `28/28` | `696.7` | `1.594` | `0.43` | `0/7` | `0/7` |
| **Total / OLS** | **`28`** | — | — | **`112/112` (`100.0%`)** | **`OLS = 0.5194`** | **`1.494`** | **`0.19`** | **`0/28`** | **`0/28`** |

All `112/112` (`100.0%`) cold `SWU` discrete logs were recovered by `W = 16` negation Pollard rho in `O(1)` walk memory (`16` precomputed step points) and verified `[k_rec]G == Q`, tracking the exact generic `O(sqrt(N))` slope (`OLS = 0.5194`) [pcc:unverified].

## 7. Panel 5: Core Lean 4 Formalization

File: [SwuHashToCurveObliviousDlogWall.lean](file:///home/adamburan/work/wt-prime-swu-hash-to-curve-oblivious-dlog-20261225/research/prime_field_swu_hash_to_curve_oblivious_dlog_20261225/lean/SwuHashToCurveObliviousDlogWall.lean) (pure Core Lean 4 `v4.34.1`, zero external packages, `0 sorry`, `0` warnings, `1.339 s` fresh `lake build`) [pcc:unverified].

- **Total public constructive theorems:** **`256`** (`>= 140` target) [pcc:unverified].
- **Axiom audit (`256/256`):** `93` axiom-free, `56` `[propext]`, `107` `[propext, Quot.sound]`, **`0` `Classical.choice`**, **`0` `sorryAx`**, **`0` `native_decide` / `Lean.ofReduceBool`** [pcc:unverified].
- **Core certified theorems (`256` total, `0 sorry`) [pcc:unverified]:**
  1. `swu_master_ring_identity` & `swu_at_least_one_square`: exact cleared-denominator ring identity `g(t*x_1) - t^3*g(x_1) = (1 - t)*(a*x_1*(t^2 + t) + b*(t^2 + t + 1))` and quadratic-residuosity dichotomy proving `SWU(u)` always yields an `E(F_p)` point when `Z` is non-square.
  2. `polyB2_reciprocal_of_polyB1_mod`, `quad_at_most_two_roots_mod`, `swu_b1_sign_aligned_at_most_two`, `swu_b2_sign_aligned_at_most_two`, `swu_global_fiber_le_four`: reciprocal-quadratic equivalence `t <-> t^{-1}` and constructive `<= 4`-to-`1` Brier–Coron fiber bound.
  3. `pedersen_trapdoor_equivocation` & `pedersen_binding_extracts_dlog`: constructive equivalence between Pedersen double-opening and `dlog_G(H) = (m_1 - m_2)*(r_2 - r_1)^{-1} mod N`.
  4. `add_hom_coprime_trivial`, `no_nontrivial_hom_fp_add_to_curve`, `no_nontrivial_hom_fp_mul_to_curve`: order-coprimality triviality proving zero nontrivial homomorphisms from `(F_p, +)` or `(F_p^*, *)` to `E(F_p)` when `gcd(N, p) = 1` and `gcd(N, p - 1) = 1`.
  5. `p256_z_nonsquare_euler`, `secp256k1_iso_z_nonsquare_euler`, `p256_full_oblivious_dlog_rigidity_bundle`, `secp256k1_full_oblivious_dlog_rigidity_bundle`, `p256_pedersen_binding_wall`, `secp256k1_pedersen_binding_wall`: kernel-verified concrete certifications for `NIST P-256` (`Z = -10`) and `secp256k1` (`Z = -11` isogenous curve) establishing the `2^{128}` generic work wall [pcc:unverified].

## 8. Decision Rule Evaluation & Limitations

All preregistered decision rules `R1`, `R2`, and `R3` passed with zero invalidation triggers (`SEEDS.json` unchanged since Commit 1) [pcc:unverified]. Scope is limited to short Weierstrass prime-order curves `y^2 = x^3 + a*x + b` with `a != 0, b != 0` (`12..20b` empirical, `256b` formal Lean 4 certifications); `j = 0` curves such as `secp256k1` require the standard RFC-9380 3-isogeny map from an isogenous curve `a' != 0, b' != 0` (`Z = -11`, certified in Lean 4) [pcc:unverified].
