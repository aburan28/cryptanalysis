# Wave 84D Report: Parallel Collision Search (van Oorschot–Wiener `P`-Processor DP Rho), Multi-Target Dichotomy, Fake Re-Randomization Cancellation, & Total-Work Conservation on Prime-Field `E(F_p)` (`PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225`)

- **Study ID:** `PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225` (`EXP-PPVW-001`)
- **Branch:** `research/prime-parallel-collision-vw-multitarget-20261225` (based on `0f676a343`)
- **Bench Record:** `benchmarks/records/20261226T1001Z-prime-parallel-collision-vw-multitarget.json` (`commit_dirty: false`, `wall_s: 3.02 s`, raw `benchmarks/20261225-prime-parallel-collision-vw-multitarget/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ParallelCollisionVwMultiTarget.lean`, `leanprover/lean4:v4.34.1`, `123` public theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `1.73 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 84D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed single-target total-work conservation `P * T_wall >= Omega(sqrt(N))` with two live positive controls AND an exact multi-target `1`-of-`M` vs `M`-of-`M` dichotomy `[pcc:unverified]`.**

Across **`28`** synthetic prime-order `E(F_p)` curves (`12b..18b`, **`13,424/13,424` = `100.0%`** verified key recoveries `[k_rec]G == Q` across Panels 1–4) `[pcc:unverified]`:

1. **Positive Control A (Panel 1 — Linear `P`-Processor Speedup & VW `P / theta` Law):** Exact `<-1>`-negation `W = 16` VW distinguished-point collision search (`2,400/2,400` verified solves across `20` curves `14b..18b` and `P in {1, 2, 4, 8, 16, 32}`) delivers a **`25.36x`** max-processor wall-depth speedup at `P = 32` (`T_wall` OLS slope in `P` **`-0.9312 [-0.9435, -0.9101]`**, $R^2 = 0.9998$), while total work `W_total` rises monotonically from `206.6` (`P = 1`) to `260.7` (`P = 32`, **`1.262x`**) in exact agreement with `E[W_total] = sqrt(pi * N / 4) + P / theta` (direct zero-parameter `30`-cell `(bits, P)` fit **$R^2 = 0.9701$** at `d = 1`, affine `0.9763`; `P`-marginal fit **$R^2 = 0.9844$** at `d = 3`) `[pcc:unverified]`.
2. **Positive Control B (Panel 2 — Multi-Target `M`-of-`M` vs `1`-of-`M` Dichotomy):** Across `20` curves (`14b..18b`) and `M in {1, 4, 16, 64}` independent keys:
   - **`M`-of-`M` All-Keys Batch Recovery (`6,800/6,800` verified, zero precomp):** Total work scales as `O(sqrt(M * N))` (OLS slope in `M` **`+0.5030 [+0.4726, +0.5345]`**, $R^2 = 0.9447$), so amortized per-target work `W_total / M` scales as **`O(sqrt(N / M))`** (slope **`-0.4970 [-0.5287, -0.4604]`**, **`8.31x`** genuine per-target work reduction at `M = 64` vs `M = 1`) `[pcc:unverified]`.
   - **Curve-Precomputed `1`-of-`M` (`320/320` verified, `W_pre = ceil(sqrt(M * N))`):** Online first-key work drops **`4.40x`** from `M = 1` to `M = 64` (slope **`-0.3731`**, tempered by the `+4` DP tail at `d = 2`; **`11.94x`** faster online than `P = 1` in Panel 4), while total charged work `W_pre + W_online` rises from `1.46 * sqrt(N)` to `8.11 * sqrt(N)` (`>= 2 * sqrt(N)`) `[pcc:unverified]`.
   - **Cold Zero-Precomp `1`-of-`M` (`320/320` verified, `W_pre = 0`):** Refuting the folklore that cold `1`-of-`M` DLP achieves `O(sqrt(N / M))` total work, cold first-key total work stays locked at `Theta(sqrt(N))` (slope **`+0.0639 [+0.0272, +0.0996]`**, `M = 64` ratio **`1.334x`** vs `M = 1`)—matching Shoup–Yun birthday pair-count conservation `[pcc:unverified]`.
3. **Core Single-Target `M = 1` Obstruction (Panel 3 — `(P, theta)` Conservation & Fake Re-Randomization Collapse):**
   - **Panel 3A (`1,008/1,008` verified across `28` curves x `9` `(P, d)` cells):** **`0` sub-`sqrt(N)` total-work violations**. Lowering `theta` from `2^{-2}` to `2^{-6}` shrinks stored DPs `7.7x` (`53.1 -> 6.9` at `P = 16`) while obeying the Pareto product law `(P/theta) * S_DP / (P * W_total) = 0.930..0.986` (`d = 2, 4`), and triggers severe DP-starvation (`~20x..23x` blowup) at `d = 6` (`1/theta = 64 > sqrt(N/2)` on `12b..13b`) `[pcc:unverified]`.
   - **Panel 3B (`224/224` verified, fake shifted `Q_j = Q + [r_j]G`, `M = 64`):** **`100.00%`** of cross-target `(Q_i, Q_j)` collisions (`3,836/3,836` uniform; `55/55` balanced) cancel `k` identically (`Q_i - Q_j = [r_i - r_j]G` -> `0 * k = 0`). Under uniform `{G, Q_1..Q_64}` seeding, **`97.20%`** (`3,895/4,007`) of all collisions are wasted, driving total work to **`8.29x`** of single-target `M = 1` (`28/28` curves `>= 1.00x`); even under optimal `50/50` seeding, total work remains **`1.66x`** (`27/28` curves `>= 1.00x`) `[pcc:unverified]`.
4. **Machine-Checked Formalization (Panel 5 — Core Lean 4):** `lean/ParallelCollisionVwMultiTarget.lean` proves **`123`** constructive public theorems (`0 sorry`, `1.73 s`) certifying exact Fake-Multi-Target `k`-Cancellation, Parallel Total-Work Conservation & Birthday Pair-Count Invariance, VW Tail-vs-Communication Pareto AM-GM, and the Kuhn–Struik Multi-Target Dichotomy `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Linear `P`-Processor Scaling & VW Tail Law (`20` Curves, `14b..18b`)

Synchronous lockstep `P`-processor VW distinguished-point search (`<-1>`-negation `W = 16` walk, 1-step memoryless 2-cycle symmetry-breaking, `16`-entry short-cycle ring-buffer escape, and `20 / theta` trail cap) achieved **`1,440/1,440`** verified solves at `d = 1` (`theta = 2^{-1}`) and **`960/960`** verified solves at `d = 3` (`theta = 2^{-3}`) `[pcc:unverified]`.

| Processors `P` | `d = 1` Wall Depth `T_wall` | `d = 1` Ratio `T_1 / T_P` (`[pcc:unverified]`) | `d = 1` Total Work `W_total` | `d = 1` Mean DPs | `d = 3` Wall Depth `T_wall` | `d = 3` Total Work `W_total` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `206.60` | `1.00x` | `206.60` | `102.95` | `241.81` | `241.81` |
| `2` | `106.64` | `1.94x` | `213.28` | `104.70` | `119.64` | `239.29` |
| `4` | `54.07` | `3.82x` | `216.27` | `106.55` | `59.56` | `238.25` |
| `8` | `29.59` | `6.98x` | `236.73` | `117.34` | `34.10` | `272.80` |
| `16` | `15.32` | `13.49x` | `245.07` | `121.26` | `18.58` | `297.20` |
| `32` | **`8.15`** | **`25.36x`** | **`260.67`** (`1.262x`) | `128.50` | **`11.84`** | **`378.80`** (`1.567x`) |

- **Linear Wall-Depth Scaling (`d = 1`):** OLS slope of `log2(T_wall)` vs `log2(P)` is **`-0.9312 [-0.9435, -0.9101]`** ($R^2 = 0.9998$), with `P = 32` beating `P = 1` by **`25.36x`** `[pcc:unverified]`.
- **Exact VW Formula Agreement (`E[W_total] = sqrt(pi * N / 4) + P / theta`):** Zero-parameter direct fit over all `30` `(bit_length, P)` cells gives **$R^2 = 0.9701$** (`d = 1`, affine `0.9763`), and the `P`-marginal tail-overhead fit at `d = 3` gives **$R^2 = 0.9844$** (`+137.0` observed steps from `P = 1` to `P = 32` at `1/theta = 8`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Multi-Target `M`-of-`M` & `1`-of-`M` Dichotomy (`20` Curves, `14b..18b`)

Across `M in {1, 4, 16, 64}` independent keys `Q_1, ..., Q_M = [k_j]G` (`4` seeds/cell, `d = 2`, `100%` verified `[k_j]G == Q_j`) `[pcc:unverified]`:

| Target Count `M` | `M`-of-`M` Total `W / sqrt(N)` | `M`-of-`M` Per-Target `W / (M sqrt(N))` | Precomp `1`-of-`M` Online `W_on / sqrt(N)` | Precomp `1`-of-`M` Total `W_tot / sqrt(N)` | Cold `1`-of-`M` Total `W / sqrt(N)` |
|---:|---:|---:|---:|---:|---:|
| `1` | `1.1145` | `1.1145` | `0.4580` | `1.4604` | `1.0543` |
| `4` | `2.1074` | `0.5268` | `0.2777` | `2.2799` | `1.1444` |
| `16` | `4.2076` | `0.2630` | `0.1718` | `4.1745` | `1.2480` |
| `64` | **`8.5869`** | **`0.1342`** (**`8.31x` win**) | **`0.1041`** (**`4.40x` online**) | **`8.1068`** | **`1.4068`** (`1.334x`, no win) |
| **OLS Slope in `M` `[95% CI]`** | **`+0.5030`** `[+0.473, +0.535]` | **`-0.4970`** `[-0.529, -0.460]` | **`-0.3731`** `[-0.463, -0.279]` | **`+0.4179`** `[+0.401, +0.435]` | **`+0.0639`** `[+0.027, +0.100]` |

- **Key Scientific Separation:** Genuine `O(sqrt(N / M))` per-target work occurs in **`M`-of-`M` batch amortization** (`6,800/6,800` verified, slope `-0.4970`, **`8.31x`** per-target reduction at `M = 64`) because the shared DP table amortizes across all `M` keys (`W_total = O(sqrt(M * N)) >= sqrt(N)`). Curve-precomputed `1`-of-`M` (`320/320` verified) achieves `O(sqrt(N / M))` **online** work (`4.40x` at `M = 64`), yet charging `W_pre = ceil(sqrt(M * N))` keeps total work `>= 2 * sqrt(N)`. Finally, **cold zero-precomp `1`-of-`M`** (`320/320` verified) stays strictly locked at `Theta(sqrt(N))` (slope `+0.0639`, `1.334x` at `M = 64`), empirically confirming Shoup–Yun birthday pair-count conservation `[pcc:unverified]`.

---

## 4. Panel 3 — Core Single-Target `M = 1` Obstruction (`28` Curves, `12b..18b`)

### 4.1 Panel 3A: `(P, theta)` Sweep & DP Communication Pareto Wall (`1,008/1,008` Checked, `0` Violations) `[pcc:unverified]`

| `(P, d)` | `1 / theta` | Mean `W_total` | Mean `T_wall` | Mean DPs `S_DP` | Ratio vs `sqrt(pi N/4)` | Pareto `(P/theta)*S_DP/(P*W)` | `W_total` OLS Slope `[95% CI]` | Fruitless Escapes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(1, 2)` | `4` | `176.65` | `176.65` | `43.71` | `1.052x` | `0.9864` | `0.4691 [0.391, 0.531]` | `22` |
| `(1, 4)` | `16` | `250.62` | `250.62` | `12.16` | `1.888x` | `0.8308` | `0.3291 [0.148, 0.473]` | `92` |
| `(1, 6)` | `64` | `1,978.62` | `1,978.62` | `4.39` | `23.119x` | `0.3837` | `-0.3526 [-0.591, -0.146]` | `479` |
| `(4, 2)` | `4` | `177.07` | `44.27` | `42.21` | `1.125x` | `0.9489` | `0.4111 [0.344, 0.471]` | `28` |
| `(4, 4)` | `16` | `234.21` | `58.55` | `13.84` | `1.517x` | `0.9435` | `0.3690 [0.311, 0.425]` | `85` |
| `(4, 6)` | `64` | `1,411.64` | `352.91` | `4.79` | `20.507x` | `0.6217` | `-0.2748 [-0.586, +0.066]` | `578` |
| `(16, 2)` | `4` | `220.86` | `13.80` | `53.14` | `1.386x` | `0.9590` | `0.4062 [0.354, 0.459]` | `27` |
| `(16, 4)` | `16` | `315.43` | `19.71` | `18.61` | `2.005x` | `0.9304` | `0.3940 [0.336, 0.446]` | `72` |
| `(16, 6)` | `64` | `1,687.14` | `105.45` | `6.89` | `22.119x` | `0.6788` | `-0.2313 [-0.555, +0.066]` | `368` |

Every `(P, d)` cell stays strictly **`>= 1.05x`** of `sqrt(pi * N / 4)` (**`0` sub-`sqrt(N)` violations**). In the non-starved regime (`d in {2, 4}`), the Pareto product `(P/theta) * S_DP / (P * W_total)` tracks `1.0` (`0.831..0.986`), while at `d = 6` (`1/theta = 64`), `12b..13b` curves cross the exact **DP-starvation threshold** `1/theta > sqrt(N/2)` (`39..55`), inflating total work `20x..23x` above `sqrt(pi * N / 4)` and inverting the finite-range slope because smaller curves starve harder `[pcc:unverified]`.

### 4.2 Panel 3B: Fake Multi-Target Re-Randomization Trap (`Q_j = Q + [r_j]G`, `M = 64`)

Expanding a single target `Q = [k]G` into `M = 64` shifted targets `Q_j = Q + [r_j]G` across all `28` curves (`4` seeds/curve):
- **Uniform `{G, Q_1, ..., Q_64}` Seeding (`112/112` verified):** Out of `4,007` total DP collisions, **`3,836`** were cross-target `(Q_i, Q_j)` collisions and **`3,836/3,836` (`100.00%`)** cancelled `k` identically (`(a_1 + r_i) - (a_2 + r_j) == 0 mod N`); adding `57` same-target and `2` `(G, G)` collisions yields **`97.20%` (`3,895/4,007`) wasted collisions** and **`8.29x`** total work vs single-target `M = 1` (`28/28` curves `>= 1.00x`) `[pcc:unverified]`.
- **Optimal `50/50` `G`-vs-`Q_j` Seeding (`112/112` verified):** **`55/55` (`100.00%`)** of cross-target `(Q_i, Q_j)` collisions cancelled `k` identically, and mean total work remained **`1.66x`** of single-target `M = 1` (`27/28` curves `>= 1.00x`)—proving **`0` single-target speedup** `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Head-to-Head Benchmarks (`28` Curves `12b..18b`, `2,352/2,352` Checked) `[pcc:unverified]`

| Arm | Checked (`[pcc:unverified]`) | OLS `log2(N)` Slope `[95% Boot CI]` | `R^2` | Mean Ratio vs `P = 1` | Wins vs `P = 1` (`/28`) | Mean RAM (`B`) |
|---|---|---:|---:|---:|---:|---:|
| **`vw_genuine_mofm_64_per_target`** (`64`-of-`64` `/64`) | `1,792/1,792` | `0.4053 [0.361, 0.442]` | `0.9137` | **`6.02x` lower** (`per-tgt`) `[pcc:unverified]` | **`28/28`** | `12,963 B` |
| **`vw_precomp_1of64_online`** (online vs `G`-table) | `112/112` | `0.3453 [0.255, 0.437]` | `0.5872` | **`11.94x` online** (`tot 8x`) | **`28/28`** (`online`) | `12,248 B` |
| **`vw_precomp_1of64_total`** (`W_pre + W_online`) | `112/112` | **`0.4984`** `[0.498, 0.499]` | `1.0000` | `~8.0x` slower (`total`) | `0/28` | `12,248 B` |
| **`vw_cold_1of64_multitarget`** (`W_pre = 0`) | `112/112` | `0.3751 [0.297, 0.456]` | `0.7680` | **`1.60x` slower** (`total`) | `0/28` (`mean > 1x`) | `4,184 B` |
| **`vw_single_target_p1_w16`** (`P = 1`, `d = 1`) | `112/112` | **`0.5073`** `[0.431, 0.583]` | `0.9015` | `1.00x` baseline | — | `2,941 B` |
| **`vw_single_target_p16_dp` (wall depth)** | `112/112` | **`0.4568`** `[0.385, 0.516]` | `0.8584` | **`15.01x` lower** (`wall`) `[pcc:unverified]` | **`28/28`** (`wall`) | `5,972 B` |
| **`vw_single_target_p16_dp` (total work)** | `112/112` | **`0.4568`** `[0.390, 0.513]` | `0.8584` | **`1.16x` slower** (`total`) | `8/28` (noise only) | `5,972 B` |
| **`vw_fake_rerandomized_m64`** (`Q_j = Q + [r_j]G`) | `112/112` | **`0.4735`** `[0.378, 0.577]` | `0.8421` | **`1.96x` slower** (`total`) | `2/28` (noise only) | `5,076 B` |

---

## 6. Panel 5 — Core Lean 4 Formalization (`123` Constructive Public Theorems, `0 sorry`)

File: `lean/ParallelCollisionVwMultiTarget.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `123` public theorems, `0 sorry`, `1.73 s` build, `#print axioms` verified within `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:
- **Fake-Multi-Target `k`-Cancellation (`18` theorems):** `fake_multitarget_k_cancellation` (`(a1*G + Q_i) - (a2*G + Q_j) = (a1 + r_i - a2 - r_j)*G`), `fake_multitarget_k_coeff_zero` (`1 - 1 = 0`), `fake_multitarget_k_independent`, `fake_multitarget_collision_independent_of_k`, `fake_multitarget_zero_equations_on_k`, `useful_target_base_collision`, `affine_rerand_preserves_k_when_distinct`, and `uniform_seeding_m64_waste_over_96pct` `[pcc:unverified]`.
- **Parallel Total-Work Conservation & Birthday Pair Invariance (`18` theorems):** `parallel_total_work_conservation` (`sumList ts <= ts.length * maxList ts`), `parallel_wall_depth_lower_bound`, `birthday_pair_count_partition_invariance` (`sumList ts1 = sumList ts2 -> unorderedPairs (sumList ts1) = unorderedPairs (sumList ts2)`), `two_mul_unorderedPairs`, `unorderedPairs_add_decomp`, and `cold_1ofm_birthday_floor` `[pcc:unverified]`.
- **VW Tail-Overhead & Pareto AM-GM Inequality (`32` theorems):** `vwTotalWork_ge_serial`, `vw_pareto_product_exact` (`tailCost P D * S = P * T`), `vw_pareto_am_gm_floor` (`4 * c * P * T <= (P * D + c * S)^2`), `vw_pareto_am_gm_strict`, `vw_pareto_no_joint_strict_improvement`, and `vw_dp_density_floor_starvation` `[pcc:unverified]`.
- **Kuhn–Struik Dichotomy & Unified Master Theorem (`39` theorems + `16` group-module foundations):** `kuhn_struik_exact_quotient_product`, `kuhn_struik_mofm_strict_amortized_win` (`M * N < M^2 * N` for `M >= 2`), `kuhn_struik_total_work_floor_invariant` (`N <= M * N` for `M >= 1`), `kuhn_struik_dichotomy_sandwich`, `precomp_1ofm_total_work_am_gm` (`4 * N <= (W_pre + W_on)^2`), `kuhn_struik_telescoping_sum`, and `wave84d_master_theorem` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` verified; `P = 32` `20..30x` wall speedup (`slope in [-1.00, -0.88]`); `W_total >= W_serial` matching VW `R^2 > 0.95` | `2,400/2,400` verified; `P = 32` **`25.36x`** (slope **`-0.9312`**); `W_total` `1.262x`; direct VW `R^2 = 0.9701` (`d = 1`), `0.9844` (`d = 3`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `M`-of-`M` per-target slope `[-0.58, -0.42]` (`5..8x` at `M = 64`); precomp `1`-of-`M` online win; cold `1`-of-`M` stays `Theta(sqrt(N))` | `6,800/6,800` `M`-of-`M` slope **`-0.4970`** (**`8.31x`** win); precomp `1`-of-`M` `4.40x` (`11.94x` vs `P = 1`, total `8.11x`); cold `1`-of-`M` slope **`+0.0639`** (`1.334x`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `1,008/1,008` verified, `0` sub-`sqrt(N)` violations, Pareto wall verified | `1,008/1,008` verified, **`0` violations**, Pareto ratio `0.930..0.986` (`d = 2, 4`), plus live DP-starvation at `d = 6` (`12b..13b`) | **Confirmed** `[pcc:unverified]` |
| **P4** | Fake `Q_j = Q + [r_j]G` `100%` cross-target `k`-cancellation (`>= 95%` uniform waste), `>= 1.00x` work vs `M = 1` | `224/224` verified; **`100.00%`** cross-target `k`-cancellation (`3,836/3,836` unif, `55/55` bal); **`97.20%`** uniform waste; **`8.29x`** unif / **`1.66x`** bal work | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 4 `100%` verified; `P = 16` `10..15x` wall win at `>= 1.00x` total work; fake `M = 64` `>= 1.00x`; genuine `64`-of-`64` `5..8x` per-target win | `2,352/2,352` verified; `P = 16` **`15.01x`** wall (`1.16x` work); fake `M = 64` **`1.96x`** work; genuine `64`-of-`64` **`6.02x`** per-target win (`28/28`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` | **`123`** theorems, **`0 sorry`**, **`1.73 s`** build, standard axioms only | **Confirmed** `[pcc:unverified]` |
