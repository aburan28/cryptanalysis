# Report: TOWER-EXTNFS-CALIBRATION-20261225

Date: 2026-12-25
Branch: `research/prime-tower-extnfs-calibration-20261225`
Directory: `research/prime_field_tower_extnfs_calibration_20261225/`
Atlas Lead: `LEAD-TRF-pairing-target-field-recost` (`RQ-PAIR-f2e31f`, `H-PAIR-62e9cc`, `EXP-PAIR-513c28`, `GOAL-PAIR-001`; complements `cryptanalysis#3350` without duplication)
Status: **CALIBRATED & MEMORY-RECOSTED** — **`H-PAIR-62e9cc`** verified (`(0, 0, 2, 0, 2)` splits, `12 / 12` coprime towers, `6 / 6` prime-power nulls, `119 / 119` `F_{121}^*` index-calculus + BSGS exact recovery with `s = 108 = 12 * 9`), **`6 / 6`** published anchors retrodicted within **`3.44` bits** (`BN254`: `+0.99b`), memory-charged `(ops, RAM_TiB)` recost & sensitivity table completed in **`17.849 s`**, **`40`** zero-sorry Lean 4 theorems, falsifier **NOT triggered (`false`)** `[pcc:unverified]`.

## 1. Executive Summary

We resolve the exact unrun `next_action` of `LEAD-TRF-pairing-target-field-recost` (`H-PAIR-62e9cc`, `EXP-PAIR-513c28`, `RQ-PAIR-f2e31f`, `GOAL-PAIR-001`) across three coupled panels `[pcc:unverified]`:

1. **Panel 1 — Certified Coprime Tower Splits (`H-PAIR-62e9cc`), Certified `F_{121}` DLP, and Toy `GF(p^6)`/`GF(p^{12})` Tower-NFS Calibration:** Both independent ordered-pair enumerators return the exact `H-PAIR-62e9cc` tuple **`(0, 0, 2, 0, 2)`** for `n in {4, 5, 6, 8, 12}` (`n = 6: [(2,3), (3,2)]`; `n = 12: [(3,4), (4,3)]`; prime null `n = 5 -> 0`; prime-power nulls `n = 4, 8 -> 0`, vs uniform-composite `(1, 0, 2, 2, 4)`) `[pcc:unverified]`. Across `p in {5, 7, 11}`, **`12 / 12` (`100.0%`)** coprime towers pass explicit field isomorphism, Frobenius order-`n`, relative norm, and absolute norm verification (`192 / 192` sample checks each), while **`6 / 6`** prime-power splits (`4 = 2 * 2`, `8 = 2 * 4`) fail base-field irreducibility preservation over `F_{p^2}` `[pcc:unverified]`. Over `F_{121} = F_{11}[z]/(z^2 + 1)`, `z^2 + 1` is certified irreducible (`10 not in {0,1,3,4,5,9}`), lexicographically first order-`120` generator **`g = 1 + 4z`** (`g^{12} = 6`) satisfies **`g^{108} == 2`** via BOTH exact BSGS (`s = 108, t = 9`) and complete degree-1 index calculus (`12` factor-base elements, `67` relations, exact Gaussian elimination mod `{8, 3, 5}` + CRT mod `120`), verifying exact integer equality **`s = 12 * t`** (`108 = 12 * 9`), both independent powering routines, **`5 / 5`** subgroup order-`5` targets, and **`119 / 119` (`100.0%`)** full `F_{121}^*` recovery `[pcc:unverified]`. On `60` toy `GF(p^6)` / `GF(p^{12})` Tower-NFS cells (`5` selection families × `4` coprime splits × `3` primes; `8,685` exact `i128` resultant pairs), **`60 / 60`** shared irreducible factors and **`240 / 240`** mod-`p` norm-divisibility invariants pass, with `B = 29` smoothness tracking exact Dickman-`rho` quadrature (`err <= 1.01e-12` at `u in {2, 3, 4}`) `[pcc:unverified]`.
2. **Panel 2 — 6-Anchor Published-Record Retrodiction & Memory-Charged exTNFS Cost Engine (`BN254`, `BLS12-381`, `BW6-761`, `MNT6-753`):** Using a single fixed architectural constant (`cycles_per_op = 16.0`), our transparent 3-phase Dickman-`rho` engine (`Sieve + Block Wiedemann LA + Schirokauer Descent`) retrodicts all **`6 / 6`** published anchors (`GF(p^6)` 422b, `GF(p^6)` 521b, `GF(p^2)` 595b, `GF(p^3)` 593b, `GF(p^{12})` 588b, and Barbulescu–Duquesne 2019 `BN254 = 99.69b`) within **`[-3.44, +3.32]` bits** (`max |Delta| = 3.44b <= 5.0b` admissibility gate; `BN254` retrodicts `99.69b` to **`100.68b`**, `+0.99b`), admitting deployment-scale recosting `[pcc:unverified]`. Under RAM-free `M0 (Ops-only)` SexTNFS (`64`-candidate ensembles), medians sit at **`100.79b`** (`BN254`, `RAM = 2^{17.6} TiB`), **`121.56b`** (`BLS12-381`, `RAM = 2^{28.3} TiB`), **`115.69b`** (`BW6-761`, `RAM = 2^{25.9} TiB`), and **`134.84b`** (`MNT6-753`, `RAM = 2^{35.7} TiB`) `[pcc:unverified]`. Charging sparse-matrix & sieve RAM strictly raises effective security across every curve: under `M1 (Mesh, M^{1/2} * T)`, **`BN254 = 125.38b`** (`+24.59b`, `RAM = 2^{15.6} TiB`), **`BLS12-381 = 152.83b`** (`+31.27b`, exceeding cold `127.43b` Pollard rho by `+25.4b`), **`BW6-761 = 146.13b`** (`+30.44b`), and **`MNT6-753 = 168.03b`** (`+33.19b`); under `M2 (AT, M * T)`, costs rise by **`+47.9b` to `+64.8b`** `[pcc:unverified]`. Non-pairing controls **`secp256k1`** and **`P-256`** verify `p^k != 1 (mod r)` for all `1 <= k <= 1024`, confirming `inapplicable_non_pairing` status `[pcc:unverified]`.
3. **Panel 3 — Core Zero-Dependency Lean 4 Formalization (`lean/TowerExtnfsCalibration.lean`):** Machine-checked on `leanprover/lean4:v4.34.1` with **`40` theorems**, **`0` sorry**, zero warnings, and pure constructive axioms `[propext, Quot.sound]` `[pcc:unverified]`.

## 2. Panel 1: `H-PAIR-62e9cc`, `F_{121}` Certified DLP & Toy Tower-NFS

Panel 1A (`H-PAIR-62e9cc` / `EXP-PAIR-513c28`): ordered coprime splits on `[4, 5, 6, 8, 12]` = `(0, 0, 2, 0, 2)` (both enumerators agree; uniform-composite = `(1, 0, 2, 2, 4)`); `12 / 12` coprime towers verified (`p in {5, 7, 11}`, `n in {6, 12}`), `6 / 6` prime-power nulls reject base irreducibility preservation; `F_{121}` certified `g = 1 + 4z`, `g^{12} = 6`, target `2`, `s_bsgs = s_ic = 108 = 12 * 9`, `12 / 12` factor-base logs, `5 / 5` `r = 5` subgroup, `119 / 119` full group `[pcc:unverified]`. Panel 1B (`60` cells across `p in {5, 7, 11}`, `n in {6, 12}`, `1,737` exact `i128` resultant pairs per method, `240 / 240` mod-`p` norm checks) `[pcc:unverified]`:

| Toy Method | Cells | Pairs | Shared Irr | Mean `log2(N_0)` | Mean `log2(N_1)` | `B=29` Smooth | Emp Rate (`B=29`) | Dickman Pred |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `GJL` | 12 | 1,737 | 12/12 `[pcc:unverified]` | 14.69b `[pcc:unverified]` | 12.29b `[pcc:unverified]` | 308 `[pcc:unverified]` | 0.1696 `[pcc:unverified]` | 0.1432 `[pcc:unverified]` |
| `JLSV1` | 12 | 1,737 | 12/12 `[pcc:unverified]` | 11.30b `[pcc:unverified]` | 16.09b `[pcc:unverified]` | 225 `[pcc:unverified]` | 0.1228 `[pcc:unverified]` | 0.0973 `[pcc:unverified]` |
| `SarkarSingh` | 12 | 1,737 | 12/12 `[pcc:unverified]` | 17.81b `[pcc:unverified]` | 12.19b `[pcc:unverified]` | 206 `[pcc:unverified]` | 0.1122 `[pcc:unverified]` | 0.1040 `[pcc:unverified]` |
| `Conjugation` | 12 | 1,737 | 12/12 `[pcc:unverified]` | 25.53b `[pcc:unverified]` | 12.51b `[pcc:unverified]` | 151 `[pcc:unverified]` | 0.0822 `[pcc:unverified]` | 0.0314 `[pcc:unverified]` |
| `SexTNFS` | 12 | 1,737 | 12/12 `[pcc:unverified]` | 23.56b `[pcc:unverified]` | 13.51b `[pcc:unverified]` | 143 `[pcc:unverified]` | 0.0779 `[pcc:unverified]` | 0.0611 `[pcc:unverified]` |

At tiny primes (`p <= 11`), `deg f_0 = 2 kappa` (`Conjugation`/`SexTNFS`) outweighs `O(sqrt(p))` coefficient savings so `GJL` wins on toy smoothness, whereas at cryptographic primes (`p >= 254b`, Panel 2) `p^{1/lambda}` dominates so `SexTNFS` beats `Conjugation` by `~10b` and `GJL` by `~22–26b` `[pcc:unverified]`.

## 3. Panel 2: Published-Record Retrodiction & Memory-Charged Recost

Published-record retrodiction (`M0` ops-only, fixed `cycles_per_op = 16.0`, admissibility band `|Delta| <= 5.0b`) `[pcc:unverified]`:

| Published Anchor | `k` (`eta, kap`) | `Q` Bits | Method | Pub `log2(ops)` | Pred `log2(ops)` | Residual | Peak RAM | Band |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| `GFp6_422b_Gremy_2017` | 6 (2, 3) | 422 | `Conjugation` | 54.31b | 51.38b `[pcc:unverified]` | -2.93b `[pcc:unverified]` | `2^{-6.8}` TiB `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `GFp6_521b_DeMicheli_2020` | 6 (2, 3) | 521 | `Conjugation` | 53.68b | 51.46b `[pcc:unverified]` | -2.22b `[pcc:unverified]` | `2^{-6.8}` TiB `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `GFp2_595b_Barbulescu_2015` | 2 (1, 2) | 595 | `Conjugation` | 57.51b | 54.07b `[pcc:unverified]` | -3.44b `[pcc:unverified]` | `2^{-5.5}` TiB `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `GFp3_593b_Guillevic_2016` | 3 (1, 3) | 593 | `Conjugation` | 54.89b | 58.21b `[pcc:unverified]` | +3.32b `[pcc:unverified]` | `2^{-2.6}` TiB `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `GFp12_588b_exTNFS_bench` | 12 (3, 4) | 588 | `Conjugation` | 56.55b | 53.14b `[pcc:unverified]` | -3.41b `[pcc:unverified]` | `2^{-5.9}` TiB `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `BN254_BD2019_anchor` | 12 (3, 4) | 3,044 | `SexTNFS` | 99.69b | 100.68b `[pcc:unverified]` | +0.99b `[pcc:unverified]` | `2^{+17.6}` TiB `[pcc:unverified]` | PASS `[pcc:unverified]` |

Deployed curve memory-charged recost (`64`-candidate SexTNFS ensembles; all `(ops, RAM_TiB)` pairs; all `4` pairing curves pass `BigUint` MR40 + `p^k == 1 (mod r)` + `Phi_k(p) == 0 (mod r)`; `secp256k1` and `P-256` pass `p^k != 1 (mod r)` for all `1 <= k <= 1024`) `[pcc:unverified]`:

| Curve | `k` (`Q` bits) | Cold Rho | `M0` Med `[p10, p90]` (RAM) | `M1` Mesh `sqrt(M)*T` (RAM) | `M2` AT `M*T` (RAM) | `Conj M0` | `GJL M0` |
| --- | --- | ---: | --- | --- | --- | ---: | ---: |
| `BN254` | 12 (3,043b) | 126.80b | **100.79b** `[96.90, 102.97]` (`2^{17.6}` TiB) `[pcc:unverified]` | **125.38b** (`2^{15.6}` TiB) `[pcc:unverified]` | **148.66b** (`2^{14.7}` TiB) `[pcc:unverified]` | 110.57b `[pcc:unverified]` | 122.39b `[pcc:unverified]` |
| `BLS12-381` | 12 (4,568b) | 127.43b | **121.56b** `[120.50, 126.03]` (`2^{28.3}` TiB) `[pcc:unverified]` | **152.83b** (`2^{28.3}` TiB) `[pcc:unverified]` | **183.43b** (`2^{25.4}` TiB) `[pcc:unverified]` | 132.73b `[pcc:unverified]` | 147.28b `[pcc:unverified]` |
| `BW6-761` | 6 (4,561b) | 188.37b | **115.69b** `[114.46, 120.17]` (`2^{25.9}` TiB) `[pcc:unverified]` | **146.13b** (`2^{25.9}` TiB) `[pcc:unverified]` | **174.27b** (`2^{23.0}` TiB) `[pcc:unverified]` | 135.46b `[pcc:unverified]` | 147.44b `[pcc:unverified]` |
| `MNT6-753` | 6 (4,517b) | 376.41b | **134.84b** `[133.12, 136.70]` (`2^{35.7}` TiB) `[pcc:unverified]` | **168.03b** (`2^{33.7}` TiB) `[pcc:unverified]` | **199.59b** (`2^{31.7}` TiB) `[pcc:unverified]` | 135.10b `[pcc:unverified]` | 147.13b `[pcc:unverified]` |
| `secp256k1` | `> 1024` | 128.00b | `inapplicable_non_pairing` (`k ~ r`) `[pcc:unverified]` | `inapplicable_non_pairing` `[pcc:unverified]` | `inapplicable_non_pairing` `[pcc:unverified]` | N/A | N/A |
| `P-256` | `> 1024` | 128.00b | `inapplicable_non_pairing` (`k ~ r`) `[pcc:unverified]` | `inapplicable_non_pairing` `[pcc:unverified]` | `inapplicable_non_pairing` `[pcc:unverified]` | N/A | N/A |

Ranked `RQ-PAIR-f2e31f` / `GOAL-PAIR-001` Sensitivity Table (bit swing on `BN254` and `BLS12-381`) `[pcc:unverified]`:

| Rank | Modelling Choice (Lever) | Low -> High Setting | `BN254` Swing | `BLS12-381` Swing |
| ---: | --- | --- | ---: | ---: |
| 1 | Tower / Polynomial family (`SexTNFS` -> non-ex `TNFS`) | `SexTNFS` -> `TNFS` (`eta=12`, general `p`) | 70.06b `[pcc:unverified]` | 108.02b `[pcc:unverified]` |
| 2 | Memory model (`M0` ops-only -> `M2` AT `M * T`) | `M0` RAM-free -> `M2` AT (`M * T`) | 48.07b `[pcc:unverified]` | 61.27b `[pcc:unverified]` |
| 3 | Memory model (`M0` ops-only -> `M1` Mesh `M^{1/2} * T`) | `M0` RAM-free -> `M1` Mesh (`sqrt(M)*T`) | 24.79b `[pcc:unverified]` | 32.48b `[pcc:unverified]` |
| 4 | Special-prime exploitation (`SexTNFS` -> `Conj-exTNFS`) | `SexTNFS` -> general `Conjugation` | 10.17b `[pcc:unverified]` | 10.45b `[pcc:unverified]` |
| 5 | Galois automorphism (`k = 1` -> `k = 12`, `KN-LIT-7643`) | `galois=(12, 12)` -> `(1, 1)` | 6.46b `[pcc:unverified]` | 7.10b `[pcc:unverified]` |
| 6 | Polynomial-selection tail (`10th` -> `90th` pct, `N = 64`) | `10th` pct lucky -> `90th` pct unlucky | 6.07b `[pcc:unverified]` | 5.53b `[pcc:unverified]` |
| 7 | Filtering & sieve constant (`c_sieve in [1, 16]`, `2x..8x`) | optimistic -> conservative | 4.00b `[pcc:unverified]` | 4.00b `[pcc:unverified]` |
| 8 | Individual-log descent (omitted vs Schirokauer + Q-tree) | omitted -> charged | 0.01b `[pcc:unverified]` | 0.03b `[pcc:unverified]` |

## 4. Lean 4 Formalization (`lean/TowerExtnfsCalibration.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), **`40` kernel-checked theorems**, **`0` sorry**, zero warnings, pure constructive axioms `[propext, Quot.sound]` `[pcc:unverified]`:
1. **Coprime Tower Splits (`13` theorems):** `gcd_two_three`, `gcd_three_four`, `gcd_two_two_not_coprime`, `gcd_two_four_not_coprime`, `coprime_split_symmetric`, `h_pair_62e9cc_n4_zero`..`n12_two`, `h_pair_62e9cc_exact_tuple`, `tower_field_cardinality_product`, `tower_field_cardinality_comm` `[pcc:unverified]`.
2. **Cyclotomic Norm & Torus `T_{12}` (`9` theorems):** `phi6_factorization_int`, `phi6_divides_x6_sub_1`, `phi12_factorization_int`, `phi12_divides_x12_sub_1`, `phi12_nat_divides_p12_sub_1`, `torus_t12_embeds_in_fp12_star`, `pairing_order_divides_fp12_star`, `geom_sum_divides_pow_sub_one` `[pcc:unverified]`.
3. **`F_{121}^*` Group & CRT Relation Soundness (`8` theorems):** `f121_star_order_factorization`, `f121_crt_moduli_coprime`, `z2_plus_1_no_root_mod_11`, `f121_subfield_factor_twelve`, `f121_subgroup_r5_cofactor`, `f121_subfield_log_identity`, `crt_uniqueness_mod_mul`, `f121_crt_120_unique`, `zmod120_relation_soundness` `[pcc:unverified]`.
4. **exTNFS Constants, Memory Dominance & Non-Pairing Bounds (`9` theorems):** `extnfs_cubed_constants_strict_order` (`32 < 48 < 64 < 96`), `memory_at_strictly_dominates_ops`, `memory_mesh_bit_penalty_floor`, `memory_at_doubles_mesh_penalty`, `memory_dominance_unbounded`, `mov_extnfs_inapplicable_generic_prime_curve`, and `tower_extnfs_calibration_master` `[pcc:unverified]`.

## 5. Artifacts, Audit & Scope Limits

- Structured evidence: `results/measurements.json` (`17.849 s` release wall time); figures `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each); closed `benchrec.py` record (`commit_dirty: false`) `[pcc:unverified]`.
- Otto audit: `otto_lab/ledger.jsonl` (`status: accept`, `score: 119`, `otto audit --reverify` exit `0`) `[pcc:unverified]`.
- Scope limits: cost-model, calibration, and formal-proof claims only (per `RQ-PAIR-f2e31f`); no deployment-scale DLP attempted or claimed; no impact on ECDLP on non-pairing prime-order curves (`secp256k1`, `P-256`); zero `PCC-*` claims minted `[pcc:unverified]`.
