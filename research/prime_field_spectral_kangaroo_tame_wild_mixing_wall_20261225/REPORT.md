# Wave 101C Report: Spectral Kangaroo Tame–Wild Mixing Wall & AM-GM Constant Floor on Prime-Order `E(F_p)` (`PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-CURVE-SPECTRAL-KANGAROO-TAME-WILD-MIXING-WALL-20261225` (`EXP-PKNG-001`)
- **Branch:** `research/prime-spectral-kangaroo-tame-wild-mixing-ec-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1605Z-prime-spectral-kangaroo-tame-wild-mixing-wall.json` (`commit_dirty: false`, `wall_s: 0.389 s`, raw `benchmarks/20261225-prime-spectral-kangaroo-tame-wild-mixing-wall/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.03 s`, `0` clippy warnings) + pure Core Lean 4 (`lean/SpectralKangarooTameWildMixingWall.lean`, `leanprover/lean4:v4.34.1`, `160` public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `3.075 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, slope, correlation, and timing claim below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 101C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed asymptotic `Theta(sqrt(N))` spectral kangaroo mixing wall on cold full-interval prime-order `E(F_p)` across `2,096/2,096` (`100.0%`) verified live ECDLP solves (`0.389 s` wall) and `160` zero-`sorry` Core Lean 4 theorems `[pcc:unverified]`.**

1. **Positive Control A (Narrow-Interval `W = floor(sqrt(N))`, `14..22b`, `96` targets):** All three zero-dependency Rust distinguished-point kangaroo engines (`kang_2`, `kang_4`, `kang_neg`) recover **`96/96`** (`100.0%`) exact `[k_rec]G == Q` discrete logarithms at strictly sub-square-root OLS scaling slopes **`0.2851`**, **`0.2589`**, and **`0.2241`** (`~ 0.25 << 0.50`) versus **`0.4637`** for full-range `W = 16` negation Pollard rho, beating full-range rho at `22b` by **`18.70x`** (`2`-kang), **`25.75x`** (`4`-kang), and **`29.13x`** (Galbraith–Ruprai negation kangaroo) `[pcc:unverified]`.
2. **Positive Control B (AM-GM U-Curve & Multi-Kangaroo Compression, `14..18b`, `64` targets):** Sweeping normalized jump mean `c = m / sqrt(W) in {0.15, 0.25, 0.375, 0.50, 0.75, 1.00}` (`384/384` verified non-wrapping `W = N/8` solves) reproduces the exact convex AM-GM U-curve `S(c) = 2c + 1/(2c)` (`3.517 -> 2.561 -> 1.999 -> 2.085 -> 2.158 -> 2.841`), minimized near `c in {0.375, 0.50}` and degraded smoothly at both `0.15` and `1.00`; on circular full-interval `W = N` (`384/384` solves), large `c >= 0.75` wraps around `Z/NZ` into the 2-color birthday floor `~ 1.68..1.89 * sqrt(N)` (`sqrt(pi) = 1.772`). Meanwhile, `4`-kangaroo (`1.776`) and Galbraith–Ruprai negation kangaroo (`1.587`) cleanly compress the constant below `2`-kangaroo (`1.880`), and parallel swarms `M in {2, 4, 8}` (`192/192` solves) cut wall steps `0.967 -> 0.462 -> 0.243` (`3.97x` speedup) while preserving invariant total work `1.931 / 1.839 / 1.926 * sqrt(N)` `[pcc:unverified]`.
3. **Cold Full-Interval `Theta(sqrt(N))` Lock & Zero Coordinate-Partition Gain (`28` curves, `12..18b`, `560` verified solves):** Across **`112/112`** verified cold targets per engine (`448/448` kangaroo + `112/112` `W = 16` negation Pollard rho), ALL FIVE engines remain strictly locked at OLS slopes inside **`[0.4535, 0.5340]`** (`0.50` inside every `95%` CI). Replacing cryptographic hash-of-`x` with an algebraic coordinate-structured partition (`x mod 16` + Legendre `(x/p)` modulation + `y`-parity bias) produces **ZERO speedup** (**`Welch Z = -0.6416`**, ratio `0.9602`, bucket `chi^2 = 30.63` vs `31.32` for `df = 31`) `[pcc:unverified]`.
4. **Head-to-Head Constant Ordering & Non-Homing Audit:** Normalized collision work `T / sqrt(N)` obeys the exact published constant-factor hierarchy **`1.0423 (rho_neg_w16) <= 1.3280 (kang_neg_gr) <= 1.6485 (kang_4_gs) <= 1.9369 (kang_2_hash)`** with `O(1)` DP RAM (`3.4..16.3 KiB`), near-zero scalar-homing correlation (`|r| <= 0.073` across all `4` families, `r(k/N, excess) = -0.0412`), and **`0/28`** anomalous homing curves (`min Z = -2.375 > -3.0`) `[pcc:unverified]`.
5. **Machine-Checked Formalization (`160` Core Lean 4 Theorems):** `lean/SpectralKangarooTameWildMixingWall.lean` proves **`160`** public constructive theorems (`0 sorry`, `[propext, Quot.sound]` only, `3.075 s` build) certifying the AM-GM kangaroo constant floor `(W + 4m^2)^2 >= 16 W m^2` (equality iff `W = 4m^2`), multi-kangaroo total-work invariance, negation `sqrt(2)` (`0.5`-bit) cap, `N^{1/4}` vs `N^{1/2}` interval separation, coordinate-partition invariance, and concrete `secp256k1` `>= 2^{128}` (`>= 2^{127}` with negation) full-interval security `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Narrow-Interval `W = floor(sqrt(N))` (`24` Curves, `14..22b`)

All `96` targets (`24` prime-order curves $\times$ `4` targets with $k \in [a, a + \lfloor\sqrt{N}\rfloor]$) verified `[k_rec]G == Q` (`96/96 = 100.0%`) across all four engines `[pcc:unverified]`.

| Solver | Checked `[pcc:unverified]` | `group_ops` OLS Slope `[95% CI]` | `R^2` | `ops30` OLS Slope | `22b` Mean Speedup vs Full Rho `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| **`kang_2` (2-kang, narrow)** | `96/96` | **`0.2851`** `[0.236, 0.334]` | `0.8699` | `0.2851` | **`18.70x`** |
| **`kang_4` (4-kang GS/GPR, narrow)** | `96/96` | **`0.2589`** `[0.197, 0.321]` | `0.7719` | `0.2652` | **`25.75x`** |
| **`kang_neg` (GR neg-map, narrow)** | `96/96` | **`0.2241`** `[0.140, 0.309]` | `0.5801` | `0.2268` | **`29.13x`** |
| **`rho_full` (`W=16` neg-rho, full)** | `96/96` | **`0.4637`** `[0.405, 0.522]` | `0.9245` | `0.4638` | `1.00x` (baseline) |

Representative curve rows across `14..22b` (means over `4` targets/curve) `[pcc:unverified]`:

| Curve | Bits | Prime Order `N` | Width `W` | `kang_2` ops | `kang_4` ops | `kang_neg` ops | `rho_full` ops | Speedup `rho / neg` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `14b` | `14,411` | `120` | `23.25` | `25.25` | `17.50` | `160.25` | `9.16x` |
| `5` | `16b` | `59,921` | `244` | `36.00` | `22.00` | `18.50` | `273.50` | `14.78x` |
| `10` | `18b` | `164,513` | `405` | `48.00` | `43.00` | `29.75` | `331.75` | `11.15x` |
| `15` | `20b` | `962,789` | `981` | `68.75` | `99.25` | `55.75` | `971.75` | `17.43x` |
| `21` | `22b` | `2,104,741` | `1,450` | `120.75` | `62.75` | `94.00` | `1,526.25` | `16.24x` |
| `22` | `22b` | `3,324,863` | `1,823` | `77.50` | `49.50` | `39.50` | `1,423.25` | **`36.03x`** |
| `23` | `22b` | `3,615,037` | `1,901` | `97.25` | `101.00` | `69.50` | `2,441.25` | **`35.13x`** |

---

## 3. Panel 2 — Positive Control B: AM-GM U-Curve & Multi-Kangaroo Swarms (`16` Curves, `14..18b`)

### 3.1 Step-Size Tuning U-Curve (`64` Targets per `c`, `768/768` Checked Solves `[pcc:unverified]`)
Non-wrapping bounded intervals (`W = N/8`) trace the exact theoretical AM-GM U-curve $S(c) = 2c + \frac{1}{2c}$ cleanly, while full-circle `W = N` walks transition at large $c \ge 0.75$ into circular wraparound birthday walks ($S \approx \sqrt{\pi} \approx 1.772$), still strictly $\Theta(\sqrt{N})$ `[pcc:unverified]`:

| `c = m / sqrt(W)` | Exact AM-GM `2c + 1/(2c)` | Bounded `W = N/8` Mean `S` (`std`) `[pcc:unverified]` | Full `W = N` Mean `S` (`std`) `[pcc:unverified]` |
|---:|---:|---:|---:|
| `0.150` | `3.633` | **`3.517`** (`1.871`) | `3.490` (`1.899`) |
| `0.250` | `2.500` | **`2.561`** (`1.306`) | `2.319` (`1.188`) |
| `0.375` | `2.083` | **`1.999`** (`0.903`) | `2.088` (`0.975`) |
| `0.500` | **`2.000`** | **`2.085`** (`1.372`) | `1.896` (`1.025`) |
| `0.750` | `2.167` | **`2.158`** (`1.429`) | `1.887` (`0.865`) |
| `1.000` | `2.500` | **`2.841`** (`2.149`) | `1.682` (`0.908`) |

### 3.2 Constant Compression & Parallel Swarm Total-Work Invariance (`M = 2, 4, 8`)
- **Constant Compression (`192/192` verified solves on identical `64` full-interval targets):** `kang_2 = 1.8799 * sqrt(N)` $\to$ `kang_4 = 1.7758 * sqrt(N)` $\to$ `kang_neg = 1.5867 * sqrt(N)` `[pcc:unverified]`.
- **Parallel Swarm Total-Work Invariance (`192/192` verified solves, `m = 0.25 * M * sqrt(N)`) `[pcc:unverified]`:**
  - `M = 2` (`1T + 1W`): wall steps **`0.9665 * sqrt(N)`**, total group ops **`1.9305 * sqrt(N)`** (`std 0.915`) `[pcc:unverified]`.
  - `M = 4` (`2T + 2W`): wall steps **`0.4618 * sqrt(N)`** (`2.09x` wall speedup), total group ops **`1.8387 * sqrt(N)`** (`std 0.931`) `[pcc:unverified]`.
  - `M = 8` (`4T + 4W`): wall steps **`0.2434 * sqrt(N)`** (`3.97x` wall speedup), total group ops **`1.9264 * sqrt(N)`** (`std 1.083`) `[pcc:unverified]`.

---

## 4. Panels 3A, 3B & 4 — Cold Full-Interval `Theta(sqrt(N))` Lock, Non-Homing & Head-to-Head vs Pollard Rho (`28` Curves, `12..18b`)

Across all **`28`** cold prime-order `E(F_p)` curves (`4` curves each at `12, 13, 14, 15, 16, 17, 18b`, `4` targets/curve = `112` cold targets), all **`560/560`** (`100.0%`) solves (`448/448` kangaroo + `112/112` `W = 16` negation Pollard rho) verified exact `[k_rec]G == Q` `[pcc:unverified]`:

| Engine (`112/112` Checked `[pcc:unverified]`) | `group_ops` OLS Slope `[95% CI]` | `ops30` OLS Slope | Mean `S = T / sqrt(N)` | Median `S` | `CV` | `p90` `S` | Mean `ops30 / sqrt(N)` | Peak DP RAM `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`rho_neg_w16`** (`W=16` neg-rho) | **`0.4728`** `[0.395, 0.551]` | `0.4740` | **`1.0423`** | `1.0227` | `0.466` | `1.703` | **`34.34`** | `3.4 KiB` |
| **`kang_neg_gr`** (GR neg-map) | **`0.4535`** `[0.378, 0.529]` | `0.4533` | **`1.3280`** | `1.1596` | `0.647` | `2.539` | **`43.81`** | `6.7 KiB` |
| **`kang_4_gs`** (4-kang GS/GPR) | **`0.5164`** `[0.438, 0.595]` | `0.5199` | **`1.6485`** | `1.6215` | `0.495` | `2.702` | **`54.13`** | `16.3 KiB` |
| **`kang_2_coord`** (`x mod r`/Leg/`y`) | **`0.4913`** `[0.417, 0.566]` | `0.4916` | **`1.8599`** | `1.8023` | `0.473` | `2.817` | **`61.35`** | `10.2 KiB` |
| **`kang_2_hash`** (2-kang hash-of-`x`) | **`0.5340`** `[0.453, 0.615]` | `0.5341` | **`1.9369`** | `1.8985` | `0.473` | `3.169` | **`63.91`** | `12.4 KiB` |

- **Exact Constant-Factor Ordering (`constant_ordering_holds: true`) `[pcc:unverified]`:**
  `1.0423 (rho_neg_w16) <= 1.3280 (kang_neg_gr) <= 1.6485 (kang_4_gs) <= 1.9369 (kang_2_hash)` — matching theoretical `sqrt(pi/4) ~ 0.886 (+DP/escape) <= 1.36 <= 1.71 <= 2.00`, with ZERO sub-`0.50` asymptotic exponent breach `[pcc:unverified]`.
- **Coordinate-Structured Partition Null (`kang_2_coord` vs `kang_2_hash`):**
  `Welch Z = -0.6416` (`|Z| < 2.0`), mean ratio `0.9602`, jump-bucket uniformity chi-squared `30.63` vs `31.32` (exact uniform expectation `df = 31.0`). Algebraic `x mod 16`, Legendre `(x/p)`, and `y`-parity structure yield zero statistical speedup `[pcc:unverified]`.
- **Cold Non-Homing Audit (`28` curves, `112` targets):**
  - Pearson `r(k/N, S)`: `-0.0390` (`kang_2_hash`), `-0.0412` (`kang_2_hash` post-gap excess), `+0.0730` (`kang_4_gs`), `-0.0162` (`kang_neg_gr`), `-0.0396` (`kang_2_coord`) — all indistinguishable from `0` `[pcc:unverified]`.
  - Per-curve homing `Z`-scores: **`0/28` anomalous homing curves** (`min Z = -2.3748 > -3.0`; `1/28` right-tail slow curve at `max Z = +3.4111`, expected from the positively skewed exponential collision tail over `4` targets) `[pcc:unverified]`.

---

## 5. Panel 5 — Pure Core Lean 4 Formalization (`160` Theorems, `0 sorry`)

File: `lean/SpectralKangarooTameWildMixingWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0` warnings, `3.075 s` clean build, `#print axioms` verified strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Ten certified sections (`160` public constructive theorems):
1. **Exact AM-GM Kangaroo Constant Floor (`20` theorems):** `am_gm_nat_sq`, `am_gm_nat_strict`, `kangaroo_amgm_work_floor` (`16 * W * m^2 <= (W + 4 * m^2)^2`), `kangaroo_amgm_div_floor`, `kangaroo_2k_div_floor`, `kangaroo_amgm_equality_iff` (`↔ W = 4 * m^2`, i.e., `2*m = sqrt(W)`), `kangaroo_ucurve_left_monotone`, `kangaroo_ucurve_right_monotone`, exact `2x`/`0.5x`/`4x`/`0.25x` U-curve penalties, and `kangaroo_no_sub_sqrt_step` `[pcc:unverified]`.
2. **Multi-Kangaroo Parallel Swarm Invariance (`16` theorems):** `multi_kangaroo_amgm_total_work_invariance`, `swarm_M2_work_floor`, `swarm_M4_work_floor`, `swarm_M8_work_floor`, `multi_kangaroo_speedup_cap`, `balanced_tame_wild_optimal`, `imbalanced_tame_wild_penalty`, `swarm_cannot_lower_exponent` `[pcc:unverified]`.
3. **Negation Equivalence-Class `sqrt(2)` Cap (`18` theorems):** `negMod_involutive`, `negEquiv_refl/symm/trans`, `canonNeg_inv`, `negation_halves_odd_space`, `negation_orbit_size_le_2`, `negation_sqrt2_work_cap`, `negation_bit_savings_at_most_half`, `aut_order_4_j1728_cap`, `aut_order_6_j0_cap`, `equivalence_class_2cycle_identity` `[pcc:unverified]`.
4. **Interval-Reduction Separation (`16` theorems):** `narrow_interval_quarter_root_bound`, `narrow_interval_2kang_fourth_power`, `full_interval_half_root_floor`, `interval_separation_fourth_vs_square`, `narrow_beats_full_quadratically`, `dyadic_interval_exact_work` `[pcc:unverified]`.
5. **Jump-Table & Coordinate-Partition Invariance (`16` theorems):** `jumpSum_reverse`, `jumpSum_rotate`, `partition_relabeling_invariance`, `legendre_weighting_cannot_beat_amgm`, `y_parity_bias_cannot_beat_amgm`, `x_mod_r_cannot_beat_amgm`, `even_jumps_preserve_parity`, `trail_merge_persists_forever` `[pcc:unverified]`.
6. **Distinguished-Point `O(1)` RAM Tradeoff (`16` theorems):** `dp_storage_times_period_le_work`, `dp_amgm_storage_plus_overshoot`, `dp_constant_ram_overshoot_bound`, `tame_wild_collision_exact`, `wild_wild_opposite_sign_collision_exact`, `dp_overshoot_preserves_floor` `[pcc:unverified]`.
7. **Birthday-Overlap Constant Hierarchy (`16` theorems):** `constant_hierarchy_full_chain` (`rho_neg < rho_plain < neg_kang < 4kang < 2kang`), `kangaroo_compression_below_one_bit`, `shoup_bound_blocks_sub_sqrt`, `constant_factor_never_changes_exponent` `[pcc:unverified]`.
8. **Walk-Mixing & Spectral Mixing Wall (`14` theorems):** `spectral_gap_pos`, `poor_mixing_only_inflates_constant`, `cycle_trap_inflates_work`, `spectral_mixing_wall_master` `[pcc:unverified]`.
9. **Concrete `secp256k1` Certification (`16` theorems):** `secp256k1_N_gt_2_pow_255`, `secp256k1_full_2kang_work_ge_2_pow_128`, `secp256k1_negation_work_ge_2_pow_127`, `secp256k1_glv6_work_ge_2_pow_126`, `secp256k1_swarm_total_work_ge_2_pow_128`, `secp256k1_narrow_vs_full_gap` (`2^63` separation) `[pcc:unverified]`.
10. **Master Synthesis Wall (`12` theorems):** `wave101c_amgm_wall_master` through `wave101c_complete_certification` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `96/96` narrow solves; OLS `[0.20, 0.32]` vs rho `[0.44, 0.56]`; `22b` speedup `> 10x` | `96/96` all 4 engines; OLS `0.2851 / 0.2589 / 0.2241` vs `0.4637`; `22b` speedup `18.70x / 25.75x / 29.13x` | **Confirmed** `[pcc:unverified]` |
| **P2** | Convex U-curve (`c=0.15 > 2.8`, `c=1.00 > 2.3`, min near `0.50`); compression `neg < 4k < 2k`; swarm total `>= 1.5` | Bounded U-curve `3.517 -> 1.999/2.085 -> 2.841` (`384/384`); compression `1.587 < 1.776 < 1.880`; swarms `1.931 / 1.839 / 1.926` (`3.97x` wall drop) | **Confirmed** `[pcc:unverified]` |
| **P3** | `448/448` cold kangaroo solves; OLS `[0.44, 0.56]`; coord vs hash `|Welch Z| < 2.0` | `448/448` exact; OLS `0.4535..0.5340`; coord vs hash `Welch Z = -0.6416`, ratio `0.9602` | **Confirmed** `[pcc:unverified]` |
| **P4** | Constant ranges & non-homing `|r| < 0.25`, `0/28` anomalous homing curves | `S_2k=1.937`, `S_4k=1.649`, `S_neg=1.328`; `|r| <= 0.073`; `0/28` homing curves (`min Z = -2.375`) | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `rho_neg_w16`, ordering `rho_neg <= neg_kang <= 4kang <= 2kang`, all OLS `[0.44, 0.56]` | `112/112` verified; `1.0423 <= 1.3280 <= 1.6485 <= 1.9369`, all 5 OLS in `[0.4535, 0.5340]` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]`, `< 15 s` | `160` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.075 s` clean build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PKNG-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/SpectralKangarooTameWildMixingWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1605Z-prime-spectral-kangaroo-tame-wild-mixing-wall.json`, `benchmarks/20261225-prime-spectral-kangaroo-tame-wild-mixing-wall/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave101c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
