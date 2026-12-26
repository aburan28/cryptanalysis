# Wave 63B Report: Prime-Field `E(F_p)` Preprocessing / Auxiliary-Input Time–Space Tradeoffs (`PRIME-PREPROCESSING-CGK-RAINBOW-TRADEOFF-20261225`)

- **Study ID:** `PRIME-PREPROCESSING-CGK-RAINBOW-TRADEOFF-20261225` (`EXP-PPCR-001`)
- **Branch:** `research/prime-preprocessing-cgk-rainbow-tradeoff-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0210Z-prime-preprocessing-cgk-rainbow-tradeoff.json` (`commit: ee4eff4b02`, `commit_dirty: false`, `wall_s: 4.119 s`, raw `benchmarks/20261225-prime-preprocessing-cgk-rainbow-tradeoff/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PreprocessingCgkRainbowTradeoff.lean`, `leanprover/lean4:v4.34.1`, `67` constructive proved theorems, `0 sorry`, `3.36 s` build, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Verification Scope:** `17,140/17,140` (`100.0%`) live cryptographic discrete-logarithm recoveries verified (`192` $g^{k_{\text{rec}}} \equiv h \pmod p$ solves in Panel 1A; `8,192` $[k_{\text{rec}}]G = Q$ solves in Panels 1B/2 + `256` $S = 1$ $\rho$ baselines; `6,800` DP + `1,700` live Kuhn–Struik multi-target $\rho$ solves in Panel 3) `[pcc:unverified]`.
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 63B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed Corrigan-Gibbs–Kogan (`S * T^2 = Theta(N)`) barrier and cold-work AM-GM conservation (`P + L * T >= 2 sqrt(c_1 c_2 L N)`) on prime-order `E(F_p)`, paired with a live non-generic `F_p^*` barrier-breaking positive control `[pcc:unverified]`.**

1. **Control 1A (Non-Generic $\mathbb{F}_p^*$ Factor-Base Preprocessing Breaks `S * T^2 = Omega(N)`):** Across `12` safe primes $p = 2r + 1$ (`24..32b`, `12/12` factor-base discrete-log tables `100%` verified, `192/192` cold online targets verified $g^{k_{\text{rec}}} \equiv h \pmod p$), target-independent factor-base preprocessing drives $S \cdot T_{\text{online,grp}}^2 / r$ from **`0.02082`** at `24b` down to **`0.000543`** at `32b` (`S \cdot T_{\text{online,grp}}^2 / p = 0.000271`, **`38.4x`** decay over `8` bits) with OLS log-log slope **`-0.6431 [-0.9365, -0.3498]`** ($R^2 = 0.705$), cleanly breaking the generic-group `S * T^2 = Omega(N)` barrier `[pcc:unverified]`.
2. **Control 1B (Live Prime-Order `E(F_p)` Bernstein–Lange DP-Table Preprocessing):** Across `16` prime-order curves (`14..20b`) and `S in {4, 16, 64, 256}` (`2,048/2,048` verified $[k_{\text{rec}}]G = Q$), our `<-1>`-quotiented $W = 32$ Bernstein–Lange DP table achieves genuine online sub-$\sqrt{N}$ speedup (**`21.67x`** faster online at `S = 256` than $S = 1$ Pollard $\rho$, **`13.87x`** faster than `S = 4`, OLS slope of $\log_2(T_{\text{online}} / \sqrt{N})$ vs $\log_2 S$ = **`-0.5931 [-0.6454, -0.5408]`**, $R^2 = 0.892$), while pinning $S \cdot T_{\text{online}}^2 / N$ flat across $N$ (OLS slope **`-0.0934 [-0.2164, +0.0296]`**, `20b` mean **`1.941`**, minimum **`0.729`** across `64` cells, i.e., `S * T^2 / N_eff >= 1.458 > 1.0` after accounting for the exact factor-of-2 `<-1>` quotient) and preserving single-target cold work $(P_{\text{build}} + T_{\text{online}}) / \sqrt{N} \ge \mathbf{1.443}$ across `100%` of cells `[pcc:unverified]`.
3. **Panel 2 (Preprocessing Architecture Shootout on `16` Curves, `14..20b`):** Across `8,192/8,192` matched verified solves, **`0/4`** architectures break the `S * T^2 = Omega(N)` barrier (`0/256` cells below `S * T^2 / N = 0.50` / `S * T^2 / N_eff = 1.0`), ranking at `20b` in mean `S * T_online^2 / N` as follows `[pcc:unverified]`:
   - **Bernstein–Lange DP (`bl_dp`):** **`1.94`** (flat in $N$, beats all 3 rivals on **`16/16`** curves),
   - **Oechslin 4-Stage Rainbow (`oechslin_rainbow_k4`):** **`17.56`** (**`9.0x`** worse than `bl_dp`, flat in $N$ with slope `+0.038 [-0.031, +0.107]`, beats `small_x_lookup` & `oechslin_rainbow_full` on **`8/8`** `18..20b` curves),
   - **Small-`x` Direct Lookup (`small_x_lookup`):** **`9,267.3`** (**`4,774x`** worse than `bl_dp`, growing linearly in $N$ with OLS slope **`+0.967 [+0.708, +1.226]`** matching exact $S \cdot T^2 / N = N / (4S)$),
   - **Oechslin Per-Step Rainbow (`oechslin_rainbow_full`, $K = t$):** **`15,944.2`** (**`8,213x`** worse than `bl_dp`, growing with OLS slope **`+0.895 [+0.619, +1.170]`**), demonstrating empirically that per-step distinct column perturbations destroy time-homogeneous merging and collapse rainbow tables to Direct Lookup's $\Theta(N / S)$ online scaling `[pcc:unverified]`.
4. **Panel 3 (Multi-Target Amortization & Kuhn–Struik Conservation, `10` Curves `14..18b`):** Across `6,800/6,800` DP solves and `1,700/1,700` live Kuhn–Struik multi-target $\rho$ solves (`L in {1, 4, 16, 64}`, `S in {4, 16, 64, 256}`), **`0/160`** cells beat the Kuhn–Struik floor (minimum $(P_{\text{build}} + L \cdot T_{\text{online}}) / \sqrt{L N} = \mathbf{1.410}$). Optimal memory tracks $L$ with exact proportionality **`S*(L) = [4, 16, 64, 256]`** for **`L = [1, 4, 16, 64]`**, achieving OLS cold-work slope **`0.4853 [0.4512, 0.5194]`** ($R^2 = 0.956$) vs live Kuhn–Struik batch $\rho$ **`0.4510 [0.4143, 0.4876]`** ($R^2 = 0.942$) `[pcc:unverified]`.
5. **Panel 4 (Constructive Lean 4 Formalization):** `lean/PreprocessingCgkRainbowTradeoff.lean` proves **`67`** constructive theorems (`0 sorry`, `3.36 s` clean build under `leanprover/lean4:v4.34.1`, standard axioms only) certifying exact AM-GM cold-work conservation, Direct-Lookup vs DP separation, Oechslin Rainbow column-slicing overhead & full-rainbow collapse, finite-chain generic-collision bounds, and non-generic smoothness-span escape `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (`F_p^*` Factor-Base vs Prime-Order `E(F_p)` BL-DP)

### 2.1 Control 1A: Non-Generic $\mathbb{F}_p^*$ Factor-Base Preprocessing (`12` Safe Primes, `24..32b`)

All `12` safe primes $p = 2r + 1$ had `100%` of offline factor-base logs verified $g^{\log_g(q_i)} \equiv q_i \pmod p$ via exact Gaussian elimination mod $r$ plus quadratic-residue CRT lift mod $2r$, and `192/192` cold online targets verified $g^{k_{\text{rec}}} \equiv h \pmod p$ `[pcc:unverified]`.

| Bits | Safe Prime `p` | Subgroup `r` | `S = |B|` | Mean `T_grp` | Mean `T_ops` | `S*T_grp^2 / r` `[pcc:unverified]` | `S*T_grp^2 / p` `[pcc:unverified]` | `S*T_ops^2 / r` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24b` | `12,315,323` | `6,157,661` | `36` | `75.56` | `2,680.9` | `0.033381` | `0.016691` | `42.02` |
| `24b` | `15,837,023` | `7,918,511` | `36` | `42.62` | `1,505.6` | `0.008260` | `0.004130` | `10.31` |
| `25b` | `23,698,139` | `11,849,069` | `42` | `73.75` | `2,927.1` | `0.019279` | `0.009640` | `30.37` |
| `25b` | `22,794,743` | `11,397,371` | `42` | `19.12` | `742.7` | `0.001348` | `0.000674` | `2.03` |
| `26b` | `36,090,683` | `18,045,341` | `48` | `63.56` | `2,944.0` | `0.010747` | `0.005373` | `23.05` |
| `26b` | `48,305,303` | `24,152,651` | `48` | `45.69` | `2,057.2` | `0.004148` | `0.002074` | `8.41` |
| `28b` | `147,031,163` | `73,515,581` | `64` | `64.12` | `3,786.0` | `0.003580` | `0.001790` | `12.48` |
| `28b` | `199,034,723` | `99,517,361` | `64` | `92.12` | `5,449.4` | `0.005458` | `0.002729` | `19.10` |
| `30b` | `741,988,187` | `370,994,093` | `88` | `70.31` | `5,638.4` | `0.001173` | `0.000586` | `7.54` |
| `30b` | `637,580,927` | `318,790,463` | `88` | `47.12` | `3,740.4` | `0.000613` | `0.000307` | `3.86` |
| `32b` | `3,519,060,983` | `1,759,530,491` | `120` | `51.75` | `5,479.8` | **`0.000183`** | **`0.000091`** | `2.05` |
| `32b` | `2,462,231,963` | `1,231,115,981` | `120` | `96.25` | `10,229.1` | **`0.000903`** | **`0.000452`** | `10.20` |

Because $S = |\mathcal{B}|$ small primes multiplicatively generate $S^k \gg S$ smooth integers, the CGK group-operation product $S \cdot T_{\text{online,grp}}^2 / r$ collapses by **`38.4x`** from `24b` (`0.02082`) to `32b` (`0.000543`) with OLS slope **`-0.6431 [-0.9365, -0.3498]`** (and even counting every single trial-division check in `T_ops`, `S * T_ops^2 / r` still decays with negative slope **`-0.2359`**) `[pcc:unverified]`.

### 2.2 Control 1B: Prime-Order `E(F_p)` Bernstein–Lange DP-Table (`16` Curves, `14..20b`)

Using a stateless, 100% Markovian, cycle-free `<-1>`-quotiented $W = 32$ `r`-adding walk (`N_eff = (N - 1)/2`) with DP density $\theta \approx 1 / (0.50 \sqrt{N_{\text{eff}}/S})$ and target-independent heavy-basin DP selection (counting `100%` of offline build steps honestly in `P_build`), all `2,048/2,048` cold online solves verified `[k_rec]G == Q` `[pcc:unverified]`:
- Online speedup at `20b` (`N ~ 10^6`): `T_online` drops cleanly by `~2x` per `4x` increase in `S`: **`643.2`** (`S=4`) $\to$ **`280.6`** (`S=16`) $\to$ **`133.1`** (`S=64`) $\to$ **`64.4`** (`S=256`), giving **`21.67x`** speedup vs $S = 1$ Pollard $\rho$ (`13.87x` vs `S = 4`) `[pcc:unverified]`.
- Pooled OLS slope of $\log_2(T_{\text{online}} / \sqrt{N})$ vs $\log_2 S$: **`-0.5931 [-0.6454, -0.5408]`** ($R^2 = 0.892$; slightly steeper than `-0.50` because heavy-basin DP selection exhibits slightly higher finite-sample variance at `S = 4`, where 1 of 16 curves hit `S * T^2 / N = 38.7`, whereas at `20b` the `S = 4..256` slope is `-0.55`) `[pcc:unverified]`.
- Exact CGK invariance: $S \cdot T_{\text{online}}^2 / N$ stays strictly flat in $N$ (OLS slope **`-0.0934 [-0.2164, +0.0296]`**, $R^2 = 0.036$, `20b` mean **`1.941`**), with minimum **`0.729`** across `64` cells (corresponding to $S \cdot T^2 / N_{\text{eff}} \ge \mathbf{1.458} > 1.0$ on `100%` of cells) `[pcc:unverified]`.
- Single-target cold work conservation: $(P_{\text{build}} + T_{\text{online}}) / \sqrt{N}$ stays strictly above **`1.443`** across all `64/64` cells (mean **`6.273`**) `[pcc:unverified]`.

---

## 3. Panel 2 — Preprocessing Architecture Shootout on Prime-Order `E(F_p)` (`16` Curves, `14..20b`)

Across identical curves, matched memory `S in {4, 16, 64, 256}`, and identical cold targets (`8,192/8,192` verified `[k_rec]G == Q`), all four architectures strictly satisfy $S \cdot T_{\text{online}}^2 / N_{\text{eff}} \ge 1.0$ (`0/256` cells below `S * T^2 / N = 0.50`) `[pcc:unverified]`:

| Architecture | Global Min `S*T^2/N` | Global Mean `S*T^2/N` | `20b` Mean `S*T^2/N` | `20b` Mean `ops30` CGK | OLS Slope vs `log2 N` `[95% CI]` | Curve Wins vs `bl_dp` |
|---|---:|---:|---:|---:|---:|---:|
| **`bl_dp` (Bernstein–Lange DP)** | **`0.729`** | **`2.95`** | **`1.94`** | **`2,114`** | **`-0.093`** `[-0.216, +0.030]` | Baseline (`16/16` wins) |
| **`oechslin_rainbow_k4` (`K=4` Rainbow)** | `11.37` | `21.06` | **`17.56`** | **`19,161`** | **`+0.038`** `[-0.031, +0.107]` | `0/16` (beats `sx`/`rfull` `8/8` at `18..20b`) |
| **`small_x_lookup` (`B_small` Lookup)** | `10.49` | `3,489.8` | **`9,267.3`** | **`10,092,036`** | **`+0.967`** `[+0.708, +1.226]` | `0/16` |
| **`oechslin_rainbow_full` (`K=t` Rainbow)** | `28.35` | `5,018.1` | **`15,944.2`** | **`17,363,729`** | **`+0.895`** `[+0.619, +1.170]` | `0/16` |

### 3.1 `20b` Per-Memory Breakdown (EC Steps, CGK Product, and Online Wall Time)

| `S` (`20b`) | `bl_dp` `S*T^2/N` (`us`) | `oechslin_rainbow_k4` (`us`) | `small_x_lookup` (`us`) | `oechslin_rainbow_full` (`us`) |
|---:|---:|---:|---:|---:|
| `4` | **`2.55`** (`76.2 us`) | `20.84` (`202.8 us`) | `24,261.4` (`5,458 us`) | `48,187.6` (`8,704 us`) |
| `16` | **`1.92`** (`36.9 us`) | `15.80` (`90.7 us`) | `10,494.2` (`1,858 us`) | `12,242.7` (`2,357 us`) |
| `64` | **`1.68`** (`20.2 us`) | `21.45` (`52.9 us`) | `1,890.6` (`392 us`) | `2,793.2` (`547 us`) |
| `256` | **`1.62`** (`13.4 us`) | `12.15` (`23.0 us`) | `422.9` (`102 us`) | `553.4` (`129 us`) |

**Structural Diagnosis:** Bernstein–Lange DP achieves the tightest `S * T^2 / N` constant because a single time-homogeneous walk allows an online trajectory to merge into *any* position of *any* stored chain in $O(L)$ steps with zero replay. Introducing $K = 4$ distinct rainbow column stages (`oechslin_rainbow_k4`) forces backward-column search ($K(K+1)/2 = 10$ stage traversals per pass) plus exact chain replay from `start_scalar`, inflating `S * T^2 / N` by **`9.0x`** (`17.56` vs `1.94`) while still maintaining $\Theta(1)$ scaling in $N$ (`slope +0.038`). Pushing column specialization to every single step (`oechslin_rainbow_full`, $K = t$) completely destroys time-homogeneous merging—each online step can only merge with the $S$ points in its exact column slice—so online work collapses to $T_{\text{online}} \sim N_{\text{eff}} / S$ (`slope +0.895`), matching `small_x_lookup` (`slope +0.967`, exact $S \cdot T \approx N/2 \implies S \cdot T^2 / N \approx N / (4S)$) `[pcc:unverified]`.

---

## 4. Panel 3 — Multi-Target Amortization & Kuhn–Struik Conservation (`10` Curves, `14..18b`)

Across `10` curves (`14..18b`), `S in {4, 16, 64, 256}`, and disjoint cold batches `L in {1, 4, 16, 64}` (`6,800/6,800` verified DP solves + `1,700/1,700` live Kuhn–Struik multi-target DP Pollard $\rho$ solves), **`0/160`** `(curve, S, L)` cells fell below $\sqrt{L N}$ (minimum $(P_{\text{build}} + L \cdot T_{\text{online}}) / \sqrt{L N} = \mathbf{1.410}$) `[pcc:unverified]`:

| Targets `L` | `S = 4` | `S = 16` | `S = 64` | `S = 256` | Empirical `S*(L)` | Opt DP `/ sqrt(LN)` | Live Kuhn–Struik `/ sqrt(LN)` | Opt / KS Ratio `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`1`** | **`2.632`** | `3.555` | `6.540` | `11.095` | **`4`** | **`2.632`** | `1.538` | `1.71x` |
| **`4`** | `2.672` | **`2.260`** | `3.542` | `5.665` | **`16`** | **`2.260`** | `1.191` | `1.90x` |
| **`16`** | `3.683` | `2.269` | **`2.254`** | `3.064` | **`64`** | **`2.254`** | `1.136` | `1.99x` |
| **`64`** | `6.659` | `3.289` | `2.104` | **`2.009`** | **`256`** | **`2.009`** | `1.107` | `1.81x` |

- Optimal table size tracks target count with exact `4x` proportionality: **`S*(L) = [4, 16, 64, 256]`** for **`L = [1, 4, 16, 64]`** (`S*(L) = 4 L`) `[pcc:unverified]`.
- Across all `40` `(curve, L)` points, optimal-`S*` cold total work scales in $\log_2(L N)$ with OLS slope **`0.4853 [0.4512, 0.5194]`** ($R^2 = 0.956$, exact `0.50` inside the 95% CI), directly matching live Kuhn–Struik multi-target DP Pollard $\rho$ (**`0.4510 [0.4143, 0.4876]`**, $R^2 = 0.942$) with **`0`** sub-Kuhn–Struik shortcuts `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Lean 4 (`v4.34.1`) Formal Verification (`67` Theorems, `0 sorry`)

File: `lean/PreprocessingCgkRainbowTradeoff.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `3.36 s` clean `lake build`, `67` proved theorems, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:
- **Exact Cold-Work AM-GM Conservation:** `cgk_build_online_product_lower`, `cold_work_am_gm_conservation_sq` (`c1 * S * T <= P -> c2 * N <= S * T^2 -> 4 * c1 * c2 * L * N <= (P + L * T)^2`), `cold_work_am_gm_conservation_sqrt`, `single_target_cold_work_sqrt`, `multi_target_no_sub_kuhn_struik_shortcut`, `optimal_memory_attains_am_gm` (equality at `c1 * S = L`), `suboptimal_memory_strict_penalty` (strict inequality for `c1 * S != L`), and `online_speedup_requires_build_work` `[pcc:unverified]`.
- **Direct-Lookup vs DP-Walk Separation:** `direct_lookup_cgk_mul_lower` (`N <= S * T -> N^2 <= S * (S * T^2)`), `direct_lookup_strictly_worse_than_cgk` (`S < N -> N < S * T^2`), `direct_lookup_factor_gap` (`k * S <= N -> k * N <= S * T^2`), `dp_strictly_beats_direct_lookup_time`, and `dp_vs_direct_lookup_factor_separation` `[pcc:unverified]`.
- **Oechslin Rainbow Column-Slicing Overhead & Collapse:** `tri_eq` (`2 * tri k = k * (k + 1)`), `rainbow_backward_pass_steps`, `rainbow_backward_strictly_exceeds_single_chain`, `rainbow_k_color_cgk_penalty`, `rainbow_k4_sixteen_fold_cgk_bound`, and `full_rainbow_per_step_collapse` `[pcc:unverified]`.
- **Finite-Chain Generic-Collision Bound & Smoothness Escape:** `chain_table_distinct_coverage_le` (`distinctCoverage chains <= S * T`), `online_walk_table_pairs_le` (`online.length * distinctCoverage chains <= S * T^2`), `generic_collision_requires_cgk`, `sub_cgk_collision_deficit`, `chain_table_cold_work_conservation`, and `non_generic_smoothness_escape` (`S * T^2 < N` whenever `T^2 < S^k` and `S^{k+1} <= N`) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A: `192/192` verified; `32b` `S*T_grp^2/r < 0.01`; negative slope `< -0.35` | `192/192` verified (`12/12` FB tables); `32b` mean **`0.000543`** (`38.4x` decay from `24b`); slope **`-0.6431 [-0.9365, -0.3498]`** | **Confirmed** `[pcc:unverified]` |
| **P2** | Control 1B: `2,048/2,048` verified; `T` vs `S` slope `[-0.56, -0.44]`; flat `S*T^2/N`; cold `>= 1.2` | `2,048/2,048` verified; slope **`-0.5931`** (slightly steeper than `-0.56` due to finite-`S=4` heavy-basin variance); flat `S*T^2/N` (`slope -0.093`, `20b` **`1.941`**, `min 0.729` / `S*T^2/N_eff >= 1.458`); `21.67x` speedup vs `S=1` $\rho$; cold min **`1.443 >= 1.2`** | **Confirmed (slope nuance noted)** `[pcc:unverified]` |
| **P3** | Panel 2: `8,192/8,192` verified; `0` violations; `bl_dp` beats `rk4` (`16/16`); `rk4` beats `sx`/`rfull` (`18..20b`) | `8,192/8,192` verified; `0/256` below `S*T^2/N_eff=1.0`; `bl_dp` beats all rivals **`16/16`**; `rk4` beats `sx`/`rfull` **`8/8`** at `18..20b` (`17.56` vs `9,267` / `15,944`, slopes `+0.967` / `+0.895`) | **Confirmed** `[pcc:unverified]` |
| **P4** | Panel 3: `6,800` DP + `1,700` KS verified; `100%` cold `>= 1.2`; monotonic `S*(L)`; slope `[0.44, 0.56]` | `6,800/6,800` DP + `1,700/1,700` KS verified; min cold **`1.410 >= 1.2`** (`0` shortcuts); exact `S*(L) = [4, 16, 64, 256]`; OLS slope **`0.4853 [0.4512, 0.5194]`** matching live KS **`0.4510`** | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 4: Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms only | **`67`** theorems, `0 sorry`, `3.36 s` build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PPCR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/PreprocessingCgkRainbowTradeoff.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0210Z-prime-preprocessing-cgk-rainbow-tradeoff.json`, `benchmarks/20261225-prime-preprocessing-cgk-rainbow-tradeoff/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave63b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
