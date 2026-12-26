# Wave 88B Report: Prime-Field `E(F_p)` One-More Discrete Logarithm (`OMDL`) Rank-Nullity Rigidity Wall & Known-Key Invariance Audit (`PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225`)

- **Study ID:** `PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225` (`EXP-POMD-001`)
- **Bench Record:** `20261226T1110Z-prime-one-more-dlog-omdl-wall` (`commit_dirty: false`, `wall_s: 1.175 s`, `commit: 0fa54e7327`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-one-more-dlog-omdl-wall/results.json` (`18,173 B`, SHA-256 `39bad287fb2a680fd2b9a730118a45db2785739a7f49bfddc0048ecd2f0ae9cd`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/OneMoreDlogRankRigidityWall.lean` (`leanprover/lean4:v4.34.1`, `157` public theorems, `0 sorry`, standard axioms only, `lake build` `2.14 s`) [pcc:unverified]

---

## Executive Summary

1. **Panel 1 — Positive Control A (Composite CRT Packing & Dependent-Target `OMDL` Collapses):**
   - **A1 (Composite-Order CRT Packing, `24` curves `14b..22b`, `#E = r_1 * r_2 * r_3 * r_4` distinct primes):** Packing `4` independent challenges into one point `R = sum_{j=1}^4 [#E / r_j] Q_j` and submitting **`1` single `DLOG` oracle query** recovers **`24/24` (`100.0%`, `96/96` target residues)** simultaneously in `O(1)` (`0` Pollard rho steps) — demonstrating a live `1 < 4` `OMDL` break on composite-order groups [pcc:unverified].
   - **A2 (Linearly Dependent Targets on Prime-Order `E(F_p)`, `28` curves `12b..18b`, `q in {2, 4, 8}`):** Issuing `q` oracle queries recovers all `q + 1` keys in `O(q)` scalar operations on **`84/84` (`100.0%`, `476/476` verified `[k_rec]G == Q_i`)** instances [pcc:unverified].
2. **Panel 2 — Positive Control B (Exact Adaptive `q x (q + 1)` Linear-Oracle Reduction on Prime-Order `E(F_p)`):**
   - Across all **`140/140` (`100.0%`)** `(curve, q)` instances (`28` cold prime-order curves `12b..18b`, `q in {1, 2, 4, 8, 16}`), exact `F_N` Gauss–Jordan elimination on adaptive full-rank linear queries `A * k = y - b (mod N)` yields exact `rank(A) == q` (`140/140`) and an exact `1`-dimensional nullspace `k = k_0 + t * v (mod N)` (`A * v == 0`, `v != 0`, `140/140`) [pcc:unverified].
   - Solving the single reduced challenge `Q_eff = Q_{i*} - [k_{0,i*}]G` (whose scalar `t / N` is empirically uniform with mean `0.4966`, std `0.2969` vs exact `0.5000`, `0.2887`) recovers ALL `q + 1` keys identically on **`140/140` (`100.0%`)** instances, while elimination field operations scale cubically (`4 -> 23 -> 130 -> 788 -> 5,222.9` across `q = 1..16`, log-log slope `2.608`, `q = 8 -> 16` ratio `6.63x`) [pcc:unverified].
3. **Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (Zero Cross-Key Leakage & Known-Key Pool Invariance):**
   - **3A (`28,000` cold `(Q_1..Q_{16}, k_1..k_{16}) -> k_{17}` trials):** All four cross-key predictors (`nn_x`, `lin_reg`, `quad_reg`, `diff_ratio`) sit at chance on both MSB and LSB (`AUC in [0.4972, 0.5041]`, `max |AUC - 0.5| = 0.0041`, Miller–Madow `max MI_bc = 0.000115` bits `<= 0.0002`), whereas the calibrated affine positive control separates cleanly at `AUC in [0.9968, 1.0000]` and `MI_bc in [0.869, 0.994]` bits [pcc:unverified].
   - **3B (`q = 64` known-key pool walk-seeding test, `112/112` verified per arm):** Building all `W = 16` step offsets and the starting state from `64` already-solved keys on the exact same curve yields **`1.0221x`** normalized work relative to `q = 0` cold `<-1>`-Pollard rho (`mean ops / sqrt(N) = 1.623` vs `1.588`, **Welch `Z = +0.257`**, OLS slopes **`0.5138 +/- 0.0398`** vs **`0.5246 +/- 0.0403`**) — confirming zero known-key speedup [pcc:unverified].
4. **Panel 4 — Head-to-Head 5-Arm Live Benchmarks (`100%` `[k_rec]G == Q` Checked):**
   - `composite_crt_1query_omdl_control` breaks `4` targets from `1` query (`24/24`, `O(1)`), whereas on prime-order `E(F_p)`, `cold_omdl_q16_after_elim_rho` (`112/112` instances, **`1,904/1,904`** keys verified, OLS slope `0.5049 +/- 0.0456`, ratio `0.9235x` vs `q = 0`, Welch `Z = -0.884`, plus `5,222.9` elimination field ops) and `known_64keys_seeded_rho` (`112/112`, OLS `0.5138`, ratio `1.0221x`, Welch `Z = +0.257`) remain locked at full `Omega(sqrt(N))`, and `known_key_interp_probe` recovers **`0/28`** cold curves (`0/112` trials) [pcc:unverified].
5. **Panel 5 — Zero-Dep Core Lean 4 Formalization:**
   - `lean/OneMoreDlogRankRigidityWall.lean` certifies **`157` public theorems** (`0 sorry`, standard axioms only, `2.14 s` build) proving kernel-translation underdetermination, constructive coordinate bijection `F -> F`, `q + 2 -> 2` known-key generator collapse, dependent-target collapse, and the composite CRT 4-way 1-query packing vs prime indivisibility dichotomy [pcc:unverified].

---

## 1. Panel 1: Positive Control A (Composite CRT Packing & Dependent Targets)

All empirical values tagged `[pcc:unverified]`:

| Control Arm | Instances | Checked | Targets Checked | Queries Used | Complexity |
|:---|---:|---:|---:|---:|:---|
| `A1: composite_crt_1query` (`14b..22b`, `4` distinct primes) | 24 | **24/24 (100.0%)** | **96/96 residues** | **1** (`< 4`) | `O(1)` modular unpack [pcc:unverified] |
| `A2: dep_prime_q2` (`12b..18b`, prime order) | 28 | **28/28 (100.0%)** | **84/84 keys** | 2 (`< 3`) | `O(q)` scalar combine [pcc:unverified] |
| `A2: dep_prime_q4` (`12b..18b`, prime order) | 28 | **28/28 (100.0%)** | **140/140 keys** | 4 (`< 5`) | `O(q)` scalar combine [pcc:unverified] |
| `A2: dep_prime_q8` (`12b..18b`, prime order) | 28 | **28/28 (100.0%)** | **252/252 keys** | 8 (`< 9`) | `O(q)` scalar combine [pcc:unverified] |

---

## 2. Panel 2: Positive Control B (Adaptive `q x (q + 1)` Linear-Oracle Reduction)

All empirical values tagged `[pcc:unverified]`:

| `q` | Instances | Exact `rank == q` | Exact `1D` Nullspace (`A*v=0`) | All `q+1` Keys Checked | Mean `F_N` Elim Field Ops | Mean `Q_eff` Rho Group Ops |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 28 | 28/28 | 28/28 | **28/28** | 4.0 | 314.3 |
| 2 | 28 | 28/28 | 28/28 | **28/28** | 23.0 | 371.4 |
| 4 | 28 | 28/28 | 28/28 | **28/28** | 130.0 | 364.9 |
| 8 | 28 | 28/28 | 28/28 | **28/28** | 788.0 | 353.6 |
| 16 | 28 | 28/28 | 28/28 | **28/28** | 5,222.9 | 347.1 |
| **Total** | **140** | **140/140** | **140/140** | **140/140** | **slope `2.608` (`O(q^3)`)** | **flat across `q`** |

- Reduced single-challenge scalar `t_true / N` across `140` instances: sample mean **`0.4966`**, standard deviation **`0.2969`** (exact uniform `[0, 1)`: mean `0.5000`, std `0.2887`) [pcc:unverified].

---

## 3. Panel 3: Cold Prime-Field Cross-Key Leakage (`28,000` Trials) & `q = 64` Seeding Audit

### 3.1 Panel 3A Cross-Key Predictor Scorecard (`28,000` Cold `(Q_1..Q_{16}, k_1..k_{16}) -> k_{17}` Trials)

All empirical values tagged `[pcc:unverified]`:

| Predictor | Cold MSB `AUC` | Cold MSB `MI_bc` (bits) | Cold LSB `AUC` | Cold LSB `MI_bc` (bits) | Affine Control `AUC` | Affine Control `MI_bc` (bits) |
|:---|---:|---:|---:|---:|---:|---:|
| `nn_x` | 0.4999 | 0.000085 | 0.4997 | 0.000000 | **0.9968** | **0.8690** |
| `lin_reg` | 0.4972 | 0.000000 | 0.5041 | 0.000000 | **1.0000** | **0.9936** |
| `quad_reg` | 0.5002 | 0.000000 | 0.4995 | 0.000002 | **1.0000** | **0.9900** |
| `diff_ratio` | 0.4990 | 0.000115 | 0.4981 | 0.000000 | **0.9995** | **0.9534** |

- Every cold predictor lands strictly inside `AUC in [0.4972, 0.5041] ⊂ [0.493, 0.507]` with `max MI_bc = 0.000115` bits `<= 0.0002` bits (`0` cross-key memorization leakage across all `28,000` trials) [pcc:unverified].

### 3.2 Panel 3B Known-Key Pool (`q = 64`) Walk-Seeding Invariance (`112` Solves / Arm)

- `cold_rho_w16_q0`: `112/112` verified, mean `ops / sqrt(N) = 1.5877` (median `1.3088`), OLS slope `0.5246 +/- 0.0403` [pcc:unverified].
- `known_64keys_seeded_rho`: `112/112` verified, mean `ops / sqrt(N) = 1.6227` (median `1.4126`), OLS slope `0.5138 +/- 0.0398` [pcc:unverified].
- Mean ratio `q64 / q0 = 1.0221x`, Welch `Z = +0.257` (`|Z| < 2.0`): `64` pre-solved keys on the exact same curve provide zero speedup on key `65`, matching the Lean 4 Known-Key Generator-Collapse Theorem (`<G, Q_1, ..., Q_{64}, Q_{65}> == <G, Q_{65}>`) [pcc:unverified].

---

## 4. Panel 4: End-to-End 5-Arm Live Benchmarks (`12b..18b` Prime & `14b..22b` Composite)

All empirical values tagged `[pcc:unverified]`:

| Arm | Checked | Mean `ops / sqrt(N)` | Ratio vs `q = 0` | Welch `Z` vs `q = 0` | OLS Slope (`+/- SE`) | Extra Overhead |
|:---|---:|---:|---:|---:|---:|:---|
| `composite_crt_1query_omdl_control` | **24/24** (`96/96` res) | `0.000` (`1` query) | `O(1)` collapse [pcc:unverified] | — | `0.000` | `4` modular muls |
| `cold_rho_w16_q0` | **112/112** | 1.588 | `1.000x` (ref) | `0.000` | `0.525 +/- 0.040` | `O(1)` RAM |
| `cold_omdl_q16_after_elim_rho` | **112/112** (`1,904/1,904` keys) | 1.466 | `0.924x` | `-0.884` | `0.505 +/- 0.046` | `+5,222.9` `F_N` elim ops |
| `known_64keys_seeded_rho` | **112/112** | 1.623 | `1.022x` | `+0.257` | `0.514 +/- 0.040` | `64`-key table prep |
| `known_key_interp_probe` | **0/28** (`0/112` trials) | — | fails (`0%`) | — | — | `16`-pt `F_p` Lagrange + OLS |

### Per-Bit-Size Mean EC Group Operations (`28` Cold Prime-Order Curves x `4` Seeds)

All values tagged `[pcc:unverified]`:

| Bits `b` | `cold_rho_w16_q0` Mean Ops (`S`) | `cold_omdl_q16_elim_rho` Mean Ops (`S`) | `known_64keys_seeded_rho` Mean Ops (`S`) |
|---:|---:|---:|---:|
| 12 | 96.2 (`1.695`) | 86.0 (`1.510`) | 90.9 (`1.588`) |
| 14 | 136.7 (`1.360`) | 152.8 (`1.494`) | 134.5 (`1.335`) |
| 16 | 323.0 (`1.560`) | 266.4 (`1.312`) | 380.7 (`1.816`) |
| 18 | 778.8 (`1.736`) | 696.7 (`1.550`) | 764.4 (`1.752`) |

---

## 5. Panel 5: Core Lean 4 Formalization (`157` Public Theorems, `0 sorry`)

File: [`lean/OneMoreDlogRankRigidityWall.lean`](lean/OneMoreDlogRankRigidityWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `2.14 s` build, standard axioms `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:

- **Modular Ring & Constructive Affine Coordinate Bijection (`40` theorems):** `mod_mul_unit_cancel_right`, `affineInv_left_inverse_lt`, `affineMap_right_inverse_lt`, `affineMap_injective`, `affineMap_surjective`, `affineMap_unique_preimage`, `affineMap_fin_bijective`.
- **Matrix-Vector Algebra & Kernel-Translation Underdetermination (`50` theorems):** `matVecMulMod_vecAddMod`, `matVecMulMod_vecSmulMod`, `kernel_translation_preserves_oracle`, `kernel_two_dim_translation_preserves_oracle`, `kernel_translation_hits_every_residue`, `kernel_translation_distinct_vectors`, `single_scalar_recovers_all_keys`, `all_keys_recover_scalar`, `omdl_two_solutions_agree_iff_t_eq`, `kernel_orbit_fin_cardinality`, `prime_kernel_translation_distinct`.
- **Known-Key Generator-Collapse & Dependent-Target Collapse (`24` theorems):** `known_keys_linComb_collapse`, `known_keys_collapse_to_two_generators`, `rho_table_entry_collapse`, `rho_start_state_collapse`, `rho_step_preserves_two_gen_invariant`, `rho_collision_recovers_key`, `dependent_target_exact_recovery`.
- **Composite CRT `1`-Query Packing vs Prime Indivisibility & OMDL Work Accounting (`43` theorems):** `crt2_one_query_recovers_both`, `crt2_pack_injective_on_residues`, `crt4_one_query_recovers_all_four`, `prime_no_nontrivial_factorization`, `prime_no_coprime_split`, `prime_no_four_way_split`, `prime_dvd_mul_iff`, `prime_no_zero_divisors`, `composite_vs_prime_omdl_dichotomy`, `omdl_total_work_ge_single_dlp`, `omdl_nullspace_card_ge_base`.

---

## 6. Prediction Scorecard & Conclusion

- **P1.1 / P1.2 (Positive Control A):** Confirmed (`24/24` composite CRT `1 -> 4` recoveries; `84/84` dependent prime-order `q -> q + 1` recoveries) [pcc:unverified].
- **P2.1 / P2.2 (Positive Control B):** Confirmed (`140/140` exact rank `q`, `1D` nullspace, `140/140` full key recoveries; cubic `O(q^3)` elimination scaling; uniform `t_true / N` mean `0.4966`) [pcc:unverified].
- **P3.1 / P3.2 (Core Cold Audit):** Confirmed (`max |AUC - 0.5| = 0.0041`, `max MI_bc = 0.000115` bits vs affine control `0.9968..1.0000`; `q = 64` seeded rho ratio `1.0221x`, Welch `Z = +0.257`) [pcc:unverified].
- **P4.1 (5-Arm Live Benchmarks):** Confirmed (`cold_rho_w16_q0`, `cold_omdl_q16_after_elim_rho`, and `known_64keys_seeded_rho` all `112/112` verified at `~0.50` scaling and `~1.00x` work; `known_key_interp_probe` `0/28`) [pcc:unverified].
- **P5.1 (Lean 4 Formalization):** Confirmed (`157` public theorems `>= 105`, `0 sorry`, `2.14 s` build) [pcc:unverified].

**Verdict:** Composite-order `OMDL` collapses via CRT subgroup packing (`1` query -> `4` keys) and linearly-dependent prime-order targets collapse via linear combination (`q` queries -> `q + 1` keys), yet on cold prime-order `E(F_p)`, prime indivisibility plus rank-nullity rigidity (`ker(A) != 0` -> exact `F_N -> F_N` coordinate bijection) and known-key generator collapse (`<G, Q_1..Q_q, Q_new> == <G, Q_new>`) lock the `(q + 1)`-th challenge at full `Omega(sqrt(N))` with `1.00x` identical group-op work [pcc:unverified].
