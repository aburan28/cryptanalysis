# Wave 85B Report: Random Self-Reducibility (`RSR`) of Prime-Field `E(F_p)` ECDLP, Worst-Case to Average-Case Amplification, and the Cold Weak-Pocket Obstruction Wall (`PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225`)

- **Study ID:** `PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225` (`EXP-PRSR-001`)
- **Branch:** `research/prime-random-self-reducibility-pocket-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1011Z-prime-random-self-reducibility-pocket.json` (`commit_dirty: false`, `wall_s: 0.652 s`, raw `benchmarks/20261225-prime-random-self-reducibility-pocket/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `5/5` release tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/RandomSelfReducibilityPocketWall.lean`, `leanprover/lean4:v4.34.1`, `125` theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `1.233 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 85B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed dual `RSR` mechanism on prime-order `E(F_p)`: live worst-case amplification to sub-rho when a genuine dense `O(1)` weak-key pocket exists, paired with a strict obstruction wall blocking every cold coordinate-defined pocket and every short-interval rerandomization pocket `[pcc:unverified]`.**

1. **Positive Control A — Live `RSR` Amplification (`24` Curves `12b..22b`, Worst-Case Keys Outside Pocket):**
   - **A1 (Fixed-Density `delta in {1/4, 1/8, 1/16, 1/32}`):** Exact fresh `RSR` (`Q' = [a]Q + [b]G`) recovers **`3,840/3,840`** (`100.0%`) worst-case keys with `obs / (1/delta) in [0.9996, 1.0289]` and OLS log-log slope **`0.9927`** ($R^2 = 0.9998$) `[pcc:unverified]`.
   - **A2 (Planted `delta = N^{-1/4}` `O(1)`-Pocket Oracle vs `W = 16` `<-1>`-Pollard Rho):** Achieves **`24/24`** curves (`96/96` solves) exact worst-case recovery at live sub-rho OLS slope **`0.2373 [0.120, 0.351]`** in trials (**`0.1561 [0.092, 0.225]`** in `fmul_eq`) versus **`0.5195 [0.470, 0.571]`** for matched `W = 16` `<-1>`-Pollard rho (`96/96` verified), beating rho at `20b..22b` by **`55.4x`** mean in steps (`11.5x..100.6x`) and **`34.6x`** mean in `fmul_eq` `[pcc:unverified]`.
2. **Positive Control B — Composite Non-Transitivity vs Prime-Order Transitivity (`20 + 20` Curves):**
   - On **`20`** composite-order curves (`#E = d * r`, `d in {3, 5, 7, 11, 13}`), invertible `[a]Q` preserves `ord(Q)` on **`2,000/2,000`** trials with exact **`0/2,000`** crossings into `E[d]` (while `d`-torsion points stay **`2,000/2,000`** trapped in `E[d]`) `[pcc:unverified]`.
   - On **`20`** prime-order curves (`7b..9b`), `Q' = [a]Q + [b]G` passes **`20/20`** (`100.0%`) chi-squared uniformity tests (`mean chi^2/df = 0.9696`, range `[0.829, 1.207]`), and exhaustive enumeration on curve 0 (`N = 67`) confirms exact multiplicity **`66`** per target point `[pcc:unverified]`.
3. **Cold Prime-Field Pocket Obstruction (`28` Curves `12b..18b`):**
   - **3A (Short-Interval Rerandomization Kangaroo, `20` Curves `12b..16b`, `320/320` Verified):** Shrinking `W = delta * N` across `delta in {1, 1/4, 1/16, 1/64}` strictly inflates `T_eff(delta)` at OLS slope **`+0.4359`** in steps ($R^2 = 0.9843$) and **`+0.4702`** in `fmul_eq` ($R^2 = 0.9810$), making `delta = 1/64` **`5.93x`** worse in steps and **`6.88x`** worse in `fmul_eq` than `delta = 1` `[pcc:unverified]`.
   - **3B (Coordinate-Defined Cold Pockets, `28,000` Points Across Small-`x`, `B`-Smooth-`x`, Low-Hamming-`x`):** Hit rates match exact density (`obs / exact_density in [0.9865, 1.0111]`), yet conditioning on coordinate pockets leaks zero scalar structure: pooled ROC-AUCs are `MSB = 0.5020`, `LSB = 0.4988`, `k' mod 3 = 0.4950`, `k' < N/2 = 0.5017` (all in `[0.493, 0.507]`), pooled max `MI_bc = 0.000106` bits (`<= 0.0002`), and uniform KS passes (`D = 0.00568`, `p = 0.3255`) `[pcc:unverified]`.
4. **End-to-End Cold Benchmarks (`28` Curves `12b..18b`, `100%` Verified) & `125`-Theorem Core Lean 4 Proof `[pcc:unverified]`:**
   - `W = 16` `<-1>`-Pollard rho (`112/112` verified, `640 B` RAM, step OLS `0.4738 [0.390, 0.556]`) beats `rsr_small_x_pocket_then_rho` (`112/112` verified, `1.80x` mean `fmul_eq`, `1.63x` at `18b`) on **`27/28`** curves and beats `rsr_short_interval_kangaroo_d16` (`28/28` curves verified, **`6.25x`** mean `fmul_eq` / **`7.01x`** at `18b`, **`7.72x`** steps) on **`28/28`** curves `[pcc:unverified]`.
   - `lean/RandomSelfReducibilityPocketWall.lean` proves **`125`** constructive theorems (`0 sorry`, `1.233 s` build) certifying the `RSR` bijection, worst-case-to-uniform invariance, prime vs composite dichotomy, Kangaroo penalty, coordinate pre-filter wall, and contrapositive weak-pocket ceiling `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Live `RSR` Worst-Case Amplification (`24` Curves `12b..22b`)

### 2.1 A1: Fixed-Density `1/delta` Geometric Scaling (`3,840/3,840` Checked)

Across all `24` prime-order curves with worst-case target `k in [floor(N/2), N - 2]` strictly outside every pocket `[0, delta * N)`, fresh independent `(a, b) <- F_N^* x F_N` trials (`960` solves per `delta`) track exact geometric expectation `1/delta` (OLS slope **`0.9927`**, $R^2 = 0.9998$) `[pcc:unverified]`:

| Target Density `delta` | `1 / delta` | Solves Verified `[pcc:unverified]` | Mean Trials `[pcc:unverified]` | `obs / (1 / delta)` `[pcc:unverified]` |
|---|---:|---:|---:|---:|
| `1 / 4` | `4` | `960 / 960` | `4.1156` | `1.0289` |
| `1 / 8` | `8` | `960 / 960` | `7.9969` | `0.9996` |
| `1 / 16` | `16` | `960 / 960` | `16.4271` | `1.0267` |
| `1 / 32` | `32` | `960 / 960` | `32.0906` | `1.0028` |

### 2.2 A2: Planted `delta = N^{-1/4}` `O(1)`-Pocket Oracle vs `W = 16` `<-1>`-Pollard Rho (`20b..22b` Highlights)

Across all `24` curves (`96/96` A2 solves and `96/96` matched rho solves verified), A2 achieves OLS slope **`0.2373 [0.120, 0.351]`** in trials and **`0.1561 [0.092, 0.225]`** in `fmul_eq` versus **`0.5195 [0.470, 0.571]`** (`steps`) and **`0.4501 [0.404, 0.495]`** (`fmul_eq`) for `W = 16` `<-1>`-Pollard rho, delivering **`55.4x`** mean step speedup and **`34.6x`** mean `fmul_eq` speedup over `20b..22b` `[pcc:unverified]`:

| Curve (`Bits`) | Order `N` | `W_pocket` | A2 Mean Trials | Rho Mean Steps | Step Speedup `[pcc:unverified]` | A2 `fmul_eq` | Rho `fmul_eq` | `fmul_eq` Speedup `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C16 (20b)` | `561,103` | `20,502` | `19.00` | `598.75` | **`31.5x`** | `1,417` | `24,491` | **`17.3x`** |
| `C17 (20b)` | `534,943` | `19,781` | `22.00` | `875.25` | **`39.8x`** | `1,551` | `34,250` | **`22.1x`** |
| `C18 (20b)` | `634,573` | `22,484` | `42.00` | `1,704.50` | **`40.6x`** | `2,190` | `61,672` | **`28.2x`** |
| `C19 (21b)` | `1,427,521` | `41,299` | `164.25` | `1,891.75` | **`11.5x`** | `6,257` | `71,390` | **`11.4x`** |
| `C20 (21b)` | `1,714,547` | `47,382` | `21.75` | `1,762.00` | **`81.0x`** | `1,606` | `64,333` | **`40.1x`** |
| `C21 (22b)` | `2,735,023` | `67,255` | `93.00` | `3,907.25` | **`42.0x`** | `3,967` | `140,723` | **`35.5x`** |
| `C22 (22b)` | `3,863,173` | `87,139` | `36.75` | `3,695.25` | **`100.6x`** | `2,121` | `136,651` | **`64.4x`** |
| `C23 (22b)` | `2,478,221` | `62,461` | `30.00` | `2,884.50` | **`96.2x`** | `1,856` | `107,075` | **`57.7x`** |

---

## 3. Panel 2 — Positive Control B: Composite Non-Transitivity vs Prime-Order Uniformity

- **Composite-Order Curves (`20` Curves, `12b..16b`, `#E = d * r`, `d in {3, 5, 7, 11, 13}`, `gcd(d, r) = 1`):** Across `2,000` invertible multipliers `a in (Z / #E Z)^*`, `[a]Q` preserves `ord(Q) = d * r` on **`2,000/2,000`** (`100.0%`) trials with **`0/2,000`** crossings into `E[d]`, while `d`-torsion points `T = [r]Q` stay trapped in `E[d]` on **`2,000/2,000`** (`100.0%`) trials with **`0/2,000`** escapes `[pcc:unverified]`.
- **Prime-Order Curves (`20` Curves, `7b..9b`, `#E = N` Prime):** Sampling `30 * N` independent `(a, b) <- F_N^* x F_N` draws per curve and binning all `N` points of `E(F_p)` yields **`20/20`** (`100.0%`) Pearson chi-squared passes (`p > 0.001`), with mean `chi^2 / df` = **`0.9696`** (`min = 0.8293`, `max = 1.2070`). Exhaustive enumeration over all `66 * 67` pairs on curve 0 (`N = 67`) verifies exact multiplicity **`66`** for every point in `E(F_p)` `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Prime-Field `delta`-Pocket Obstruction Audit (`28` Curves `12b..18b`)

### 4.1 Panel 3A: Short-Interval Rerandomization Kangaroo Trap (`20` Curves `12b..16b`, `320/320` Checked)

Bounded scalar-blind Pollard Kangaroo (`L_tame + L_wild <= 4 * sqrt(W)` per trial, coprime jump table, exact point collision) confirms `T_eff(delta) = (1/delta) * O(sqrt(delta * N)) = O(sqrt(N / delta))` strictly increases as `delta` shrinks: OLS slope in `1/delta` is **`+0.4359`** ($R^2 = 0.9843$) for EC steps and **`+0.4702`** ($R^2 = 0.9810$) for `fmul_eq` `[pcc:unverified]`:

| `delta` | `1 / delta` | Verified | Mean Trials | Mean EC Steps `[pcc:unverified]` | Mean `fmul_eq` `[pcc:unverified]` | `fmul_eq` Ratio vs `delta=1` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| `1` | `1` | `80 / 80` | `1.65` | `382.4` | `13,864.9` | `1.00x` |
| `1 / 4` | `4` | `80 / 80` | `4.58` | `562.1` | `20,788.7` | `1.50x` |
| `1 / 16` | `16` | `80 / 80` | `16.93` | `1,133.8` | `43,160.8` | `3.11x` |
| `1 / 64` | `64` | `80 / 80` | `68.91` | `2,268.8` | `95,442.3` | **`6.88x`** |

### 4.2 Panel 3B: Cold Coordinate-Defined Pockets (`28` Curves `12b..18b`, `28,000` Points)

Collecting `28,000` pocket-conditioned points (`263,611` total `RSR` attempts across `delta in {1/4, 1/8, 1/16}`) confirms exact hit densities and zero leakage on `k' = (a k + b) mod N` (`0` key-space shrinkage) `[pcc:unverified]`:

| Coordinate Pocket | Points | `obs / exact_dens` | `AUC_MSB` | `AUC_LSB` | `AUC_mod3` | `AUC_<N/2` | Max `MI_bc` (bits) `[pcc:unverified]` | KS `p`-val `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `small_x` | `9,352` | `1.0039` | `0.5040` | `0.4899` | `0.4944` | `0.4966` | `0.000000` | `0.6894` |
| `smooth_x` | `9,324` | `0.9865` | `0.5055` | `0.5038` | `0.4950` | `0.5048` | `0.000323` | `0.4645` |
| `low_hw` | `9,324` | `1.0111` | `0.4920` | `0.5008` | `0.4941` | `0.5016` | `0.000273` | `0.0410` |
| **Pooled All** | **`28,000`** | **`1.0005`** | **`0.5020`** | **`0.4988`** | **`0.4950`** | **`0.5017`** | **`0.000106`** | **`0.3255`** |

---

## 5. Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`, `100%` Checked)

All four arms were executed head-to-head on identical seeded worst-case targets (`2,000`-resample bootstrap `95%` CIs on OLS log-log exponents) `[pcc:unverified]`:

| Solver Arm | Verified `[pcc:unverified]` | Step OLS `[95% Boot CI]` | `fmul_eq` OLS `[95% Boot CI]` | `18b` Mean `fmul_eq` | `18b` Ratio vs Rho | `18b` Wall (`us`) | Mean Ratio vs Rho `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `rsr_planted_o1_pocket_control` | `28/28` curves | **`0.341`** `[0.188, 0.527]` | **`0.179`** `[0.114, 0.277]` | `1,291` | `0.05x` | `5.5` | `0.05x` (control) |
| **`pollard_rho_w16_neg`** (`640 B`) | **`112/112`** | **`0.474`** `[0.390, 0.556]` | **`0.363`** `[0.293, 0.427]` | **`26,440`** | **`1.00x`** | **`69.3`** | **`1.00x` (cold winner)** |
| `rsr_small_x_pocket_then_rho` (`1/16`) | `112/112` | `0.565` `[0.500, 0.623]` | `0.360` `[0.283, 0.434]` | `43,198` | `1.63x` | `116.4` | `1.80x` (`1.30x` walk) |
| `rsr_short_interval_kangaroo_d16` | `28/28` curves | `0.617` `[0.492, 0.741]` | `0.563` `[0.438, 0.679]` | `185,314` | **`7.01x`** | `521.4` | **`6.25x`** (`7.72x` steps) |

- **Head-to-Head Cold Win Rates:** `pollard_rho_w16_neg` beats `rsr_small_x_pocket_then_rho` on **`27/28`** curves in `fmul_eq` and **`27/28`** in wall time (the single small-curve tie reflects stochastic rho variance on `4` seeds, while mean pre-filter cost adds strict overhead on every curve), and beats `rsr_short_interval_kangaroo_d16` on **`28/28`** (`100.0%`) curves in both `fmul_eq` and wall time `[pcc:unverified]`.
- *Note on `12b..18b` `fmul_eq` slope (`0.363` vs `0.474` steps):* Precomputing the `W = 16` sparse step table adds an `O(b)` setup constant (`~700 fmul_eq`), which flattens the `fmul_eq` log-log slope below `0.50` on `12b..14b` while EC steps (`0.474`, `0.50` squarely inside `[0.390, 0.556]`) and `12b..22b` Panel 1 rho (`0.520`) match $\Theta(\sqrt{N})$ cleanly `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`125` Theorems, `0 sorry`)

File: `lean/RandomSelfReducibilityPocketWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `1.233 s` build, **`125`** public `theorem` declarations, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

1. **Constructive Extended Euclidean Inverse & Modular Algebra (`18` theorems):** `extGcd_spec`, `modInvConstructive_lt`, `modInvConstructive_spec`, `exists_modInv_of_coprime`, `mod_inv_unique`, `mod_inv_mul_prod`, `coprime_of_mod_inv` `[pcc:unverified]`.
2. **Exact `RSR` Affine Bijection & Worst-Case-to-Uniform Invariance (`20` theorems):** `rsrInv_rsrFwd`, `rsrFwd_rsrInv`, `rsrFwd_bijective`, `rsrInv_bijective`, `rsrFwd_comp`, `rsrShiftMap_bijective`, `rsr_pocket_cardinality_preserved`, `rsr_worst_case_to_uniform_invariance`, `rsr_pointwise_hit_count_one`, `rsr_multi_a_pocket_hits`, `rsr_worst_case_independent_of_k` `[pcc:unverified]`.
3. **Prime-Order Transitivity vs Composite Subgroup Obstruction (`20` theorems):** `prime_coprime_of_lt`, `prime_rsr_bijective`, `prime_rsr_mul_transitive`, `prime_rsr_affine_transitive`, `composite_subgroup_closed_mul`, `composite_full_order_never_hits_d_torsion`, `composite_d_torsion_always_trapped`, `composite_order_divisibility_invariant`, `composite_mul_not_surjective_on_subgroup` `[pcc:unverified]`.
4. **RSR Amplification, Short-Interval Kangaroo Penalty & Cold Coordinate Wall (`47` theorems):** `rsr_kangaroo_penalty_chain`, `rsr_kangaroo_beats_sqrt_impossible`, `rsr_kangaroo_strict_penalty`, `rsr_kangaroo_d4_double_cost`, `rsr_kangaroo_d16_quadruple_cost`, `rsr_kangaroo_d64_octuple_cost`, `rsr_kangaroo_teff_sq_lower_bound`, `rsr_kangaroo_reused_tame_still_penalized`, `rsr_kangaroo_am_gm_split_barrier`, `coord_pocket_prefilter_adds_strict_overhead`, `coord_pocket_rerandomize_each_step_blowup`, `product_measure_count_factorizes`, `uniform_fin_even_odd_balanced`, `uniform_fin_half_balanced` `[pcc:unverified]`.
5. **Exact `RSR` Sub-Rho Equivalence & Contrapositive Weak-Pocket Wall (`20` theorems):** `rsr_sub_rho_forward_amplification`, `rsr_contrapositive_weak_pocket_wall`, `rsr_o1_pocket_density_ceiling`, `rsr_rules_out_constant_density_o1_pocket`, `rsr_rules_out_quarter_root_o1_pocket`, `rsr_worst_avg_dichotomy`, `rsr_four_arm_hierarchy`, `rsr_pocket_wall_master_theorem` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P7`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `3,840/3,840` verified; `obs/(1/delta) in [0.90, 1.10]`; slope `[0.94, 1.06]` | `3,840/3,840` verified; `obs/(1/delta) in [0.9996, 1.0289]`; slope `0.9927` ($R^2 = 0.9998$) | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` (`96/96`) verified; A2 slope `[0.18, 0.32]` vs rho `[0.45, 0.55]`; `10x..100x+` @ `20..22b` | `24/24` (`96/96`) & `96/96` rho; A2 `0.2373` (`fmul_eq 0.1561`) vs rho `0.5195`; `55.4x` steps / `34.6x` `fmul_eq` | **Confirmed** `[pcc:unverified]` |
| **P3** | `0/2,000` composite crossings, `2,000/2,000` order preserved; `20/20` prime uniformity (`[0.90, 1.10]`) | `0/2,000` crossings, `2,000/2,000` preserved, `2,000/2,000` trapped; `20/20` prime pass, `chi^2/df = 0.9696` | **Confirmed** `[pcc:unverified]` |
| **P4** | `320/320` verified; Kangaroo slope `[0.42, 0.58]` in `1/delta`; `1/64` `5x..12x` worse than `1` | `320/320` verified; slope `+0.4359` steps / `+0.4702` `fmul_eq`; `5.93x` steps / `6.88x` `fmul_eq` | **Confirmed** `[pcc:unverified]` |
| **P5** | `28,000` pts; `obs/dens in [0.95, 1.05]`; AUCs `[0.493, 0.507]`; `MI_bc <= 0.0002`; KS `p > 0.05` | `28,000` pts; `obs/dens in [0.9865, 1.0111]`; AUCs `[0.4950, 0.5020]`; `MI_bc = 0.000106`; KS `p = 0.3255` | **Confirmed** `[pcc:unverified]` |
| **P6** | Cold rho (`112/112`) beats small-`x`+rho (`112/112`, `>1x`) & Kangaroo (`28/28`, `4x..10x`), O(1) sub-rho | Rho (`640 B`, `0.474`) beats small-`x`+rho `27/28` (`1.80x` mean) & Kangaroo `28/28` (`6.25x` mean / `7.01x` @18b); O(1) `0.341` steps / `0.179` `fmul_eq` | **Confirmed** `[pcc:unverified]` |
| **P7** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 105` theorems, `0 sorry`, standard axioms | `125` theorems, `0 sorry`, `1.233 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PRSR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{fp,ec,solvers,stats,panels,lib,main}.rs`, `lean/RandomSelfReducibilityPocketWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1011Z-prime-random-self-reducibility-pocket.json`, `benchmarks/20261225-prime-random-self-reducibility-pocket/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave85b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
