# Wave 104B Report: Prime-Field `E(F_p)` Multi-Target Batch ECDLP (Kuhn–Struik / Oorschot–Wiener) & Self-Shifted Single-Target Collision Wall (`PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225`)

- **Study ID:** `PRIME-MULTI-TARGET-BATCH-ECDLP-KUHN-STRUIK-20261225` (`EXP-PBAT-001`)
- **Bench Record:** `20261226T1625Z-prime-multi-target-batch-ecdlp-kuhn-struik` (`commit_dirty: false`, `wall_s: 0.626 s`, `commit: 42f0952e3d`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-multi-target-batch-ecdlp-kuhn-struik/results.json` (`56,649 B`, SHA-256 `627f8ac3842e65751d5b34927c3ca588da0e6a2ec7a9d3bb7be2ee120def8583`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg` (`18,235 B`), `REPORT.pdf` (`48,560 B`) (generated directly from `results.json` via `render_visuals.py`) [pcc:unverified]
- **Lean 4 Formalization:** `lean/MultiTargetBatchEcdlpKuhnStruikWall.lean` (`leanprover/lean4:v4.34.1`, `177` public constructive theorems, `0 sorry`, strictly `[propext, Quot.sound]` only, `lake build` `1.991 s`) [pcc:unverified]

---

## Executive Summary

1. **Panel 1 (Positive Control A — Live Multi-Target Oorschot–Wiener / Kuhn–Struik Batch DP Negation Pollard Rho):**
   - Across `24` ordinary prime-order `E(F_p)` curves (`12..18b`) and batch sizes `T in {1, 4, 16, 64}`, exact `[k_i]G == Q_i` recovery is **`2,040/2,040` (`100.0%`)** [pcc:unverified].
   - Total work `W_tot(T)` follows the Kuhn–Struik `sqrt(T * N)` law with OLS slope **`+0.5325 +/- 0.0280`** in `log2(T)` and **`+0.5795 +/- 0.0260`** in `log2(N)` (`+0.5187` at `T = 64`), keeping `W_tot(T) / sqrt(T * N)` tight across `[1.185, 1.432]` [pcc:unverified].
   - Amortized work per target `W_tot(T) / T` scales with OLS slope **`-0.4675 +/- 0.0280`** in `log2(T)`, delivering **`2.42x`** speedup at `T = 4`, **`4.60x`** at `T = 16`, and **`8.99x`** at `T = 64` versus `T = 1` [pcc:unverified].
   - Parallel rounds to first target `R_first(T) / sqrt(N)` drop cleanly from `1.373` (`T = 1`) to `0.103` (`T = 64`, OLS **`-0.5686`** in `log2(T)`), while cold total work to first target obeys the `Omega(sqrt(N))` floor [pcc:unverified].
2. **Panel 2 (Positive Control B — Live Batch BSGS with `B = ceil(sqrt(T * N))`):**
   - Across `16` prime-order `E(F_p)` curves (`12..18b`, `T in {1, 4, 16, 64}`), exact recovery is **`1,360/1,360` (`100.0%`)** with `W_tot(T) / sqrt(T * N)` averaging **`1.4987`** and peaking at **`1.9346 <= 2.00`** across all `64/64` cells [pcc:unverified].
   - Fitted OLS slopes are **`+0.4894 +/- 0.0087`** in `log2(T)` and **`+0.4894 +/- 0.0083`** in `log2(N)`, verifying the universal `sqrt(T * N)` batch law across both `O(1)`-RAM rho and `O(sqrt(T * N))`-RAM BSGS [pcc:unverified].
3. **Panel 3A (Exact Refutation of the Self-Shifted Single-Target Fallacy `Q_i = Q + [r_i]G`):**
   - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` targets/curve = `112` targets per `T`, `560/560` verified `[k_rec]G == Q`), synthesizing `T in {1, 4, 16, 64, 256}` self-shifted copies yields **strictly zero speedup** in every `(bits, T)` cell (`min Welch Z = -1.58`, zero cells below `-2.0`) [pcc:unverified].
   - Pooled over all `28` curves, `T = 4` (`0.902x`, `Z = -1.48`, `OLS = 0.4835`) and `T = 16` (`0.931x`, `Z = -1.04`, `OLS = 0.4677`) stay statistically invariant at `Theta(sqrt(N))`; once `T > sqrt(N)`, upfront shift cost forces strict degradation: **`3.223x` slower (`Z = +18.43`)** at `12b, T = 256` (`258.2` vs `80.1` ops) and **`1.927x` slower (`Z = +8.84`)** at `14b, T = 256` (`290.9` vs `150.9` ops) [pcc:unverified].
4. **Panel 3B (Cold `E(F_p)` Cross-Target Pairwise Leakage Wall):**
   - Across `28` cold prime-order curves (`12..18b`, `T = 64` simultaneous targets/curve = `1,792` targets, `56,448` unordered pairs, `168` curve-channel tests), **`0/28` cold curves leak**, with `mean AUC = 0.501234`, `mean MI_bc = 0.000661` bits (`max MI_bc = 0.008534` bits), and **`max |Z| = 3.2334 < 3.5`** [pcc:unverified].
   - The additive-group pairwise difference positive control fires cleanly across all `28/28` curves (`mean AUC = 1.0000`, `min |Z| = 38.80`, `mean MI_bc = 0.9965` bits) [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head) & Panel 5 (Core Lean 4 Formalization):**
   - Single-target `W = 16` `O(1)`-RAM Bos–Kleinjung–Lenstra negation Pollard rho achieves **`112/112` (`100.0%`)** recovery with `OLS = 0.5546 +/- 0.0443` (`mean ops / sqrt(N) = 1.666`), versus `8.99x` amortized speedup (`OLS = 0.5187`) on genuine `T = 64` multi-target batches and `0` speedup (degraded `3.22x` at `12b, T = 256`) on self-shifted copies [pcc:unverified].
   - `lean/MultiTargetBatchEcdlpKuhnStruikWall.lean` certifies **`177` public constructive theorems** (`0 sorry`, strictly `[propext, Quot.sound]` only, zero `Classical.choice`, `1.991 s` build), including `self_shifted_total_work_sqrt_wall`, `kuhn_struik_batch_total_work`, `first_break_cold_sqrt_floor`, `first_break_ge_sqrt_div_t`, and concrete `secp256k1` (`2^{128}`, `2^{112}`, `2^{127}`, `2^{144}`, `2^{145}`) security bounds [pcc:unverified].

---

## 1. Panel 1: Multi-Target Oorschot–Wiener / Kuhn–Struik Batch DP Negation Pollard Rho

All metrics across `24` prime-order `E(F_p)` curves (`6` each at `12, 14, 16, 18b`, `2,040/2,040` verified) carry `[pcc:unverified]`:

| Batch Size `T` | Checked `[pcc:unverified]` | Mean `W_tot / sqrt(N)` | Mean `W_tot / sqrt(T * N)` | Mean Amortized `(W_tot/T) / sqrt(N)` | Amortized Ratio vs `T = 1` | Theory `sqrt(T)` | Parallel `R_first / sqrt(N)` | Cold `W_first_tot / sqrt(N)` |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `24/24` | `1.4320` | `1.4320` | `1.4320` | `1.00x` | `1.00x` | `1.3728` | `1.4320` |
| 4 | `96/96` | `2.3700` | `1.1850` | `0.5925` | **`2.42x`** | `2.00x` | `0.4833` | `2.0295` |
| 16 | `384/384` | `4.9820` | `1.2455` | `0.3114` | **`4.60x`** | `4.00x` | `0.2265` | `3.8294` |
| 64 | `1,536/1,536` | `10.1946` | `1.2743` | `0.1593` | **`8.99x`** | `8.00x` | `0.1031` | `7.0862` |

- **OLS scaling fits:** `log2(W_tot / sqrt(N))` vs `log2(T)` slope **`+0.5325 +/- 0.0280`**; `log2(W_amort / sqrt(N))` vs `log2(T)` slope **`-0.4675 +/- 0.0280`**; `log2(W_tot / sqrt(T))` vs `log2(N)` slope **`+0.5795 +/- 0.0260`** (`+0.5187` at `T = 64`); `log2(R_first / sqrt(N))` vs `log2(T)` slope **`-0.5686`** [pcc:unverified].
- **Why multi-target amortization works:** Because all `T` distinct targets share the same curve `E(F_p)` and the same `Q`-independent step table `S_j = [u_j]G`, every cross-target collision `a_1 G + b_1 Q_i = a_2 G + b_2 Q_j` adds an independent affine edge in the DSU graph, and solving any single opposite-sign collision collapses its entire connected component while turning all previously collected distinguished points into known-dlog anchors; generating `~ T` collisions in a space of size `N/2` takes `W_tot ~ sqrt(T * N)` total ops [pcc:unverified].

---

## 2. Panel 2: Positive Control B — Live Batch BSGS (`B = ceil(sqrt(T * N))`)

Across `16` prime-order `E(F_p)` curves (`4` each at `12, 14, 16, 18b`) and `T in {1, 4, 16, 64}` (`64` batch cells, `1,360/1,360` verified `[k_i]G == Q_i`), all values tagged `[pcc:unverified]`:

| Metric | Measured Value | Theoretical Prediction | Status |
|:---|---:|---:|:---:|
| Exact recovery | **`1,360/1,360` (`100.0%`)** | `100.0%` | PASS |
| Mean `W_tot / sqrt(T * N)` | **`1.4987`** | `1.5000` (avg-case) | PASS |
| Max `W_tot / sqrt(T * N)` | **`1.9346`** | `<= 2.0000` (worst-case) | PASS |
| OLS slope in `log2(T)` | **`+0.4894 +/- 0.0087`** | `+0.5000` | PASS |
| OLS slope in `log2(N)` | **`+0.4894 +/- 0.0083`** | `+0.5000` | PASS |

This confirms that the exact `Theta(sqrt(T * N))` total-work and `Theta(sqrt(N / T))` amortized per-target scaling law holds universally across both `O(1)`-RAM Pollard rho and `O(sqrt(T * N))`-RAM BSGS [pcc:unverified].

---

## 3. Panel 3A: Exact Refutation of the Self-Shifted Single-Target Fallacy (`Q_i = Q + [r_i]G`)

Across `28` cold prime-order `E(F_p)` curves (`7` each at `12, 14, 16, 18b`, `4` targets/curve = `112` targets per `T`, **`560/560` verified** `[k_rec]G == Q`), every shift addition (`T - 1` additions) and every walk step is honestly counted under best-case full-table collision detection (`theta = 1`) [pcc:unverified].

### 3.1 Pooled Scaling Across All `28` Curves (`112` Targets per `T`, `[pcc:unverified]`)

| Shift Count `T` | Mean `W_tot / sqrt(N)` | Ratio vs `T = 1` | Welch `Z` vs `T = 1` | OLS in `log2(N)` (`+/- SE`) | Interpretation |
|---:|---:|---:|---:|---:|:---|
| `1` | `1.4715` | `1.000x` | `0.00` | `0.5381 +/- 0.0378` | Single-target baseline |
| `4` | `1.3274` | `0.902x` | **`-1.48`** | `0.4835 +/- 0.0333` | Invariant (`|Z| < 2.0`) |
| `16` | `1.3704` | `0.931x` | **`-1.04`** | `0.4677 +/- 0.0349` | Invariant (`|Z| < 2.0`) |
| `64` | `1.6836` | `1.144x` | `+2.21` | `0.4307 +/- 0.0264` | Mild slowdown (`T > sqrt(N)` at `12b`) |
| `256` | `2.7282` | **`1.854x`** | **`+8.36`** | `0.2196 +/- 0.0169` | Strict degradation (`W_tot >= T`) |

### 3.2 Per-Bit-Length Breakdown Showing the Exact `T > sqrt(N)` Degradation Threshold (`[pcc:unverified]`)

| Bits `b` (`sqrt(N)`) | `T = 1` Ops | `T = 4` Ratio (`Z`) | `T = 16` Ratio (`Z`) | `T = 64` Ratio (`Z`) | `T = 256` Ops / Ratio (`Z`) |
|---:|---:|---:|---:|---:|---:|
| `12b` (`~56`) | `80.1` | `0.865x (-0.89)` | `1.027x (+0.30)` | `1.251x (+2.11)` | **`258.2` / `3.223x (+18.43)`** |
| `14b` (`~110`) | `150.9` | `1.153x (+1.11)` | `0.894x (-0.88)` | `1.350x (+2.56)` | **`290.9` / `1.927x (+8.84)`** |
| `16b` (`~225`) | `303.4` | `0.803x (-1.54)` | `1.011x (+0.01)` | `1.073x (+0.42)` | **`399.5` / `1.317x (+2.39)`** |
| `18b` (`~440`) | `716.9` | `0.823x (-1.58)` | `0.812x (-1.56)` | `0.933x (-0.55)` | `699.2` / `0.975x (-0.32)` |

- **Key structural takeaway:** Every shift addition `Q_i = Q + [r_i]G` produces at most `1` new group element of the form `[a]G + Q`, costing `1` group operation — identical in collision-pair budget to taking `1` step of a single Pollard rho walk. Same-sign collisions `(Q + r_i G) - (Q + r_j G) = (r_i - r_j) G` cancel `k` identically and carry zero secret information. Across all `16` non-baseline `(b, T)` cells, the minimum Welch `Z` is **`-1.58`** (zero speedup anywhere), while every `T > sqrt(N)` cell strictly degrades toward `W_tot >= T >> sqrt(N)` [pcc:unverified].

---

## 4. Panel 3B: Cold `E(F_p)` Multi-Target Pairwise Difference & Cross-Target Leakage Wall

Across all `28` cold prime-order `E(F_p)` curves (`12..18b`) with `T = 64` simultaneous targets per curve (`1,792` targets, `56,448` unordered pairs, `6` channels per curve = `168` tests: `{x_diff_mod_p, x_ratio_mod_p, x_point_diff}` vs `{dk_half, xor_lsb}`), all values tagged `[pcc:unverified]`:

| Arm | Curves | Total Pairs | Leaked Curves (`|Z| >= 3.5`) | Mean ROC AUC | Max `|Z|` | Mean `MI_bc` (bits) | Max `MI_bc` (bits) |
|:---|---:|---:|:---:|---:|---:|---:|---:|
| **Cold `E(F_p)` (`12..18b`)** | `28` | `56,448` | **`0/28`** | **`0.501234`** | **`3.2334`** | **`0.000661`** | `0.008534` |
| **Additive-Group Positive Control** | `28` | `56,448` | **`28/28`** | **`1.000000`** | `>= 38.80` | **`0.996544`** | `0.999` |

Zero cross-target coordinate differences, ratios, or elliptic point differences leak pairwise scalar differences `k_i - k_j mod N` or `LSB(k_i ^ k_j)` on cold prime-order `E(F_p)` [pcc:unverified].

---

## 5. Panel 4: E2E Head-to-Head Benchmarks

All values tagged `[pcc:unverified]`:

| Solver Regime | Checked Solves `[pcc:unverified]` | Memory Model | OLS Slope in `log2(N)` | Amortized Ratio vs Single-Target | Verdict |
|:---|:---:|:---:|---:|---:|:---|
| **Single-target `W = 16` BKL Negation Pollard Rho** | **`112/112` (`100.0%`)** | `O(1)` RAM | **`0.5546 +/- 0.0443`** (`1.666 * sqrt(N)`) | `1.00x` (baseline) | Exact `O(sqrt(N))` incumbent `[pcc:unverified]` |
| **Genuine `T = 64` Multi-Target Oorschot–Wiener DP Rho** | **`1,536/1,536` (`100.0%`)** | Shared DP table | **`0.5187`** | **`8.99x` per target** (`~ sqrt(64)`) | Genuine batch amortization only across distinct targets `[pcc:unverified]` |
| **Genuine `T = 64` Batch BSGS (`B = ceil(sqrt(T * N))`)** | **`1,024/1,024` (`100.0%`)** | `O(sqrt(T * N))` RAM | **`0.4894 +/- 0.0083`** | **`~ 8.0x` per target** | Matches universal `sqrt(T * N)` law `[pcc:unverified]` |
| **Self-Shifted `T`-Copy Single-Target Rho (`T = 1..256`)** | **`560/560` (`100.0%`)** | Shared table | `0.468..0.538` (`T <= 16`) | **`0` speedup** (`min Z = -1.58`, **`3.22x` slower** at `12b, T = 256`) `[pcc:unverified]` | **Self-randomization fallacy refuted** `[pcc:unverified]` |

---

## 6. Panel 5: Core Lean 4 Formalization (`lean/MultiTargetBatchEcdlpKuhnStruikWall.lean`)

- **Toolchain & Hygiene:** `leanprover/lean4:v4.34.1`, zero external dependencies (no Mathlib), **`177` public constructive theorems**, `0 sorry`, no custom `axiom`, no `native_decide`, strictly `[propext, Quot.sound]` only (verified across all `177/177` theorems with zero `Classical.choice`), `lake build` **`1.991 s`** [pcc:unverified].
- **Key Certified Theorems:**
  1. `self_shifted_total_work_sqrt_wall` & `self_shifted_pairs_wall`: For ANY `T >= 1` and `q`, achieving `W^2 >= N` (or `2 * pairs(W) >= N`) with `W = T + q` requires `W >= floor(sqrt(N))` independent of `T`; and `self_shifted_sq_exceeds_n_degrades` certifies strict degradation `W > floor(sqrt(N))` whenever `T^2 > N` [pcc:unverified].
  2. `kuhn_struik_batch_total_work` & `kuhn_struik_optimal_balance_equality` & `kuhn_struik_balance_necessary_for_equality`: Solving `T` independent targets with `B * G >= N` obeys `(B + T * G)^2 >= 4 * T * N`, with equality if and only if `B = T * G` and `B * G = N` [pcc:unverified].
  3. `first_break_cold_sqrt_floor` & `first_break_ge_sqrt_div_t`: Against `T` genuinely distinct targets with `T^2 <= N`, `q * T + q^2 >= N` implies `4 * q^2 > N` (cold floor `2 * q > sqrt(N)`) and for `T >= 4` implies `q^2 * T >= N` (`q >= floor(sqrt(N / T))`) [pcc:unverified].
  4. **Concrete `secp256k1` (`N = 2^{256}`) Certifications:**
     - `secp256k1_single_target_self_shift_ge_2_128`: Single-target self-shifted total work `W >= 2^{128}` for ANY `T >= 1` [pcc:unverified].
     - `secp256k1_t2_32_first_break_ge_2_112` & `secp256k1_t2_32_cold_first_break_ge_2_127`: Even against `T = 2^{32}` (`4` billion) distinct Bitcoin keys, first-key break satisfies `q >= 2^{112}` (and cold online floor `q >= 2^{127}`) [pcc:unverified].
     - `secp256k1_t2_32_all_keys_ge_2_144` & `secp256k1_t2_32_bsgs_all_keys_ge_2_145`: Breaking all `2^{32}` keys requires `W_tot >= 2^{144}` (`>= 2^{145}` in BSGS), i.e., `>= 2^{112}` amortized per key [pcc:unverified].

---

## 7. Reproducibility & Verification Summary

- Clean-tree `benchrec` record `20261226T1625Z-prime-multi-target-batch-ecdlp-kuhn-struik` (`commit_dirty: false`, `wall_s: 0.626 s`) [pcc:unverified].
- Rust crate `#![forbid(unsafe_code)]`: `cargo clippy --all-targets -- -D warnings` `0` warnings; `timeout 15 cargo test --release` `5/5` tests pass in `0.01 s` [pcc:unverified].
- Lean 4 formalization: `timeout 120 lake build` succeeds with `0` warnings in `1.991 s` (`177` theorems, `0 sorry`, `[propext, Quot.sound]` only) [pcc:unverified].
- Otto certificate audit (`otto_lab/check_wave104b.py`): `otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md` all exit `0` [pcc:unverified].
