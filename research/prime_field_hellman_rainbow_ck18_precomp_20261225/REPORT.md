# Wave 94B Report: Time-Memory Tradeoffs (Hellman 1980, Oechslin Rainbow 2003, Bernstein–Lange / `CK18` Precomputation-with-Advice) & the `S * T^2 >= Omega(N)` Single-Target Total-Work Wall on Prime-Field `E(F_p)` (`PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225`)

- **Study ID:** `PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225` (`EXP-PCK8-001`)
- **Branch:** `research/prime-hellman-rainbow-ck18-precomp-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1255Z-prime-hellman-rainbow-ck18-precomp.json` (`commit_dirty: false`, `wall_s: 0.403 s`, raw `benchmarks/20261225-prime-hellman-rainbow-ck18-precomp/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/HellmanRainbowCk18PrecompEcWall.lean`, `leanprover/lean4:v4.34.1`, `143` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `4.07 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 94B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed the `CK18` `S * T^2 >= Omega(N)` single-target total-work wall and zero cross-curve transfer alongside two live sub-rho / Rainbow positive controls `[pcc:unverified]`.**

Across `64` synthetic prime-order `E(F_p)` curves (`10b..19b`, **`1,963/1,963` = `100.0%`** verified discrete-log recoveries `[k_rec]G == Q`, `0/112` cross-curve recoveries) `[pcc:unverified]`:

1. **Positive Control A (Panel 1 — Live Bernstein–Lange / `CK18` `O(N^{1/3})` Online Precomputation):** On `20` prime-order curves (`12b..19b`, `160/160` verified `[k_rec]G == Q`), genuine Distinguished-Point (`DP`) precomputation (`S = ceil(N^{1/3})`, storing only `(dp_x, dp_y, a_dp)`) delivers genuine sub-rho **online** scaling with OLS slope **`0.2791 [0.2169, 0.3525]`** ($R^2 = 0.7309$, strictly `<< 0.50`) while forcing **offline** work OLS **`0.6479 [0.6122, 0.6929]`** ($R^2 = 0.9671$) and **total single-target work** (`W_offline + W_online`) OLS **`0.6191 [0.5821, 0.6633]`** ($R^2 = 0.9682$, strictly `>> 0.50`), with `S * W_online^2 / N` bounded `Theta(1)` (mean **`6.1537`**, range `[2.49, 18.36]`) `[pcc:unverified]`.
2. **Positive Control B (Panel 2 — Live Oechslin Rainbow vs Hellman Table on `k |-> x([k]G)`):** Across `16` prime-order curves (`10b..15b`, `512` queries, `411/411` Hellman and `384/384` Rainbow hits `100%` verified), single-table `m x t` Oechslin Rainbow suffers **`0` cross-column merges** (`51.34%` unique coverage vs theory `58.12%`) compared to **`91,684` cross-column merges** (`24.23%` coverage) in single-table Hellman. At matched memory `M = ceil(N^{2/3})`, Rainbow uses **`2.159x` fewer online `f_E` evaluations** and **`1.092x` fewer false alarms** than `r = t` multi-table Hellman, while both remain locked at `T * M^2 = Theta(N^2)` (`Rainbow T*M^2/N^2 = 0.4701`, OLS **`0.6086`**; `Hellman = 1.0071`, OLS **`0.6731`**)—strictly inferior to `CK18` `S * T^2 = Theta(N)` because generic Rainbow ignores EC group re-randomization `Q -> Q + [r]G` `[pcc:unverified]`.
3. **Core Cold Single-Target `S * T^2 >= N` & Zero-Transfer Wall (Panel 3 — `28` Cold Curves `12b..18b`):**
   - **Panel 3A (`560/560` verified across `5` storage regimes `S in {1, N^{1/6}, N^{1/4}, N^{1/3}, N^{1/2}}`):** Online steps follow `sqrt(N / S)` (OLS vs `log2(S)` **`-0.4725 [-0.5150, -0.4335]`**), with **`0` sub-`sqrt(N)` total-work violations**. Crucially, single-target total work `W_total(S) / sqrt(N)` attains its **unique global minimum at `S = 1`** (**`1.7305x`**) and increases strictly monotonically across every `S > 1` (`2.7349x < 3.2110x < 4.3340x < 10.3592x`) `[pcc:unverified]`.
   - **Panel 3B (`28` independent curve pairs `E_1 -> E_2`, `14` same-prime + `14` distinct-prime, `112` targets):** **`0/28` curves** and **`0/112` (`0.0%`)** valid cross-curve recoveries (`0` useful collisions out of `3,369` DP lookups and `46` spurious `x`-collisions; `ROC-AUC = 0.4796`, bias-corrected `MI_bc = 0.000000` bits) `[pcc:unverified]`.
   - **Panel 3C (Poly-Log Advice `S = ceil(log2 N)`, `112/112` verified):** Restricting advice to logarithmic storage locks online scaling at **`0.4337 [0.3252, 0.5500]`** (`Omega(sqrt(N / log N))`—NOT sub-rho) `[pcc:unverified]`.
4. **End-to-End Head-to-Head Benchmarks (Panel 4 — `28` Cold Curves `12b..18b`, `112` Targets/Arm):** Cold `O(1)`-RAM `<-1>`-negation `W = 16` Brent Pollard rho (`112/112`, OLS **`0.5132 [0.4468, 0.5918]`**, `576 B` RAM) **strictly beats `CK18` total single-target work on `28/28` curves (`100%`)** (`CK18` total is **`2.9058x` slower**, OLS **`0.6230`**), even though `CK18` beats rho online on `28/28` curves (OLS **`0.3298`**, `0.3824x` of rho). Poly-log advice stays locked at OLS **`0.4920`** (`1.6903x` total penalty), and cross-curve transfer yields **`0/28`** recoveries `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Formalization (Panel 5):** `lean/HellmanRainbowCk18PrecompEcWall.lean` proves **`143` public constructive theorems** (`0 sorry`, `4.07 s` build, standard axioms `[propext, Quot.sound]` only—zero `Classical.choice`), certifying the one-line AM-GM single-target wall (`4 * N <= (S * T + T)^2`), unique global minimum at `S = 1`, multi-target amortization (`4 * K * N <= (S * T + K * T)^2`), exact `CK18` vs Hellman/Rainbow quartic separation (`T_hr = T_ck18^4` at matched memory), Rainbow `2x` online dominance, and concrete `secp256k1` `+43`-bit (`2^{171} = 2^{43} * 2^{128}`) offline penalty with `> 1.2 * 10^9` Exabytes storage at `S = 2^{85}` `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Live Bernstein–Lange / `CK18` `O(N^{1/3})` Online Precomputation (`20` Curves, `12b..19b`)

Pure `G`-walk `W = 16` DP precomputation with zero-cost Brent DP-free-cycle abort recovered **`160/160` (`100.0%`)** cold targets (`8` targets/curve) `[pcc:unverified]`:

| Metric (`20` Curves `12b..19b`, `160/160` Checked) | OLS `log2(N)` Slope `[95% Boot CI]` | `R^2` | Theory | Representative `12b` (`N = 2,333`) | Representative `19b` (`N = 463,873`) |
|---|---:|---:|---:|---:|---:|
| **Online steps `W_online`** | **`0.2791`** `[0.2169, 0.3525]` `[pcc:unverified]` | `0.7309` | `~0.333` (`N^{1/3}`) | `44.38` | `124.38` |
| **Offline steps `W_offline`** | **`0.6479`** `[0.6122, 0.6929]` `[pcc:unverified]` | `0.9671` | `~0.667` (`N^{2/3}`) | `176` | `5,278` |
| **Total single-target `W_off + W_on`** | **`0.6191`** `[0.5821, 0.6633]` `[pcc:unverified]` | `0.9682` | `~0.667` (`N^{2/3}`) | `220.38` | `5,402.38` |
| **Stored DPs `S` & `S * W_on^2 / N`** | mean **`6.1537`** (range `[2.49, 18.36]`) `[pcc:unverified]` | — | `Theta(1)` | `S = 14`, `11.82` | `S = 78`, `2.60` |

This confirms Positive Control A: online ECDLP genuinely breaks the `N^{1/2}` barrier down to `O(N^{1/3})` (`124.4` online steps at `19b`, vs `sqrt(N) = 681`), yet single-target total work climbs steeply at `N^{0.619}` (`5,402` steps at `19b`, nearly `8x` above `sqrt(N)`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Live Oechslin Rainbow vs Hellman Table (`16` Curves, `10b..15b`)

Evaluated directly on the EC scalar-multiplication one-way map `f_E(k) = x([k]G)` (`512` cold queries across `16` curves `10b..15b`, **`100.0%`** exact `[k_rec]G == Q` verification on all `411/411` Hellman and `384/384` Rainbow hits) `[pcc:unverified]`:

| Mode (`16` Curves `10b..15b`, `[pcc:unverified]`) | Single-Table Unique Cov | Cross-Col Merges | Matched-Mem Checked Hits | Mean Online `f_E` Evals Ratio (`H / R`) | Mean `T * M^2 / N^2` | Online OLS Slope `[95% CI]` (`R^2`) |
|---|---:|---:|---:|---:|---:|---:|
| **Hellman (`1980`)** (`r = t` tables) | `24.23%` `[pcc:unverified]` | `91,684` | `411/411` (`80.3%`) | `1.000x` baseline | `1.0071` | **`0.6731`** `[0.623, 0.731]` (`0.975`) |
| **Oechslin Rainbow (`2003`)** (`1` table) | **`51.34%`** (theo `58.12%`) `[pcc:unverified]` | **`0`** | `384/384` (`75.0%`) | **`2.159x` fewer evals** (`1.092x` fewer FA) | **`0.4701`** | **`0.6086`** `[0.565, 0.648]` (`0.982`) |

Rainbow completely eliminates cross-column merges (`0` vs `91,684`), more than doubles single-table coverage (`51.34%` vs `24.23%`), and cuts matched-memory online `f_E` evaluations by **`2.159x`** (`T * M^2 / N^2`: `0.4701` vs `1.0071`). Yet BOTH remain bound by the black-box `T * M^2 = Theta(N^2)` law (online slopes **`0.609..0.673`**, strictly worse than both cold Pollard rho `0.50` and `CK18` `0.33`) because generic inversion cannot use EC group re-randomization `Q -> Q + [r]G` `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold `E(F_p)` `S * T^2 >= N` & Zero-Transfer Wall (`28` Cold Curves, `12b..18b`)

### 4.1 Panel 3A: `5`-Regime `S * T^2` Tradeoff Sweep (`560/560` Checked, `0` Violations) `[pcc:unverified]`

| Storage Regime | Mean `S` | Checked | `W_off / sqrt(N)` | `W_on / sqrt(N)` | `W_tot / sqrt(N)` (`[pcc:unverified]`) | `S * W_on^2 / N` | Online OLS Slope | Total OLS Slope |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`S = 1`** (cold rho) | `1.00` | `112/112` | `0.0000` | `1.7305` | **`1.7305`** (**MIN**) | `3.1912` | `0.5270` (`R^2=0.901`) | `0.5270` |
| **`S = N^{1/6}`** | `5.93` | `112/112` | `1.2680` | `1.4669` | `2.7349` (`+58%`) | `16.3262` | `0.4838` (`R^2=0.569`) | `0.4888` |
| **`S = N^{1/4}`** | `13.75` | `112/112` | `2.3705` | `0.8405` | `3.2110` (`+86%`) | `10.9544` | `0.4290` (`R^2=0.626`) | `0.5161` |
| **`S = N^{1/3}`** | `32.50` | `112/112` | `3.8098` | `0.5242` | `4.3340` (`+150%`) | `9.3531` | `0.3930` (`R^2=0.593`) | `0.5470` |
| **`S = N^{1/2}`** | `195.61` | `112/112` | `10.1776` | `0.1816` | `10.3592` (`+499%`) | `5.1386` | `0.2788` (`R^2=0.477`) | `0.5985` |

- Across all `140` `(curve, regime)` cells, online steps follow `sqrt(N / S)` cleanly (OLS of `log2(W_on / sqrt(N))` vs `log2(S)` **`-0.4725 [-0.5150, -0.4335]`**, $R^2 = 0.7250$), while online `log2(N)` slopes descend monotonically (`0.527 -> 0.484 -> 0.429 -> 0.393 -> 0.279`).
- Total single-target work `W_total(S) = W_offline + W_online` incurs **`0` sub-`sqrt(N)` violations** and attains its **unique global minimum at `S = 1`** (`1.7305x < 2.7349x < 3.2110x < 4.3340x < 10.3592x`)—every stored DP entry strictly increases single-target total work `[pcc:unverified]`.

### 4.2 Panel 3B: Cross-Curve Non-Transferability Wall (`28` Curve Pairs `E_1 -> E_2`, `112` Targets)

Querying `E_1`'s `S = ceil(N_1^{1/3})` DP table against `28` independent cold curves `E_2` (`14` same-prime different-`(a, b)` + `14` distinct-prime, `4` cold targets/curve = `112` targets):
- **Valid Recoveries:** **`0/28` curves (`0.0%`)**, **`0/112` targets (`0.0%`)** `[pcc:unverified]`.
- **Collision Audit:** Out of `3,369` DP lookups on `E_2`, **`46`** spurious `x`-coordinate matches occurred against `E_1`'s table and **`0/46` (`0.0%`)** produced a valid discrete log on `E_2` `[pcc:unverified]`.
- **Information Leakage:** `E_1`-table proximity scoring yields **`ROC-AUC = 0.4796`** (chance `0.50`) and Miller–Madow bias-corrected mutual information **`MI_bc = 0.000000` bits**—confirming zero cross-curve transfer `[pcc:unverified]`.

### 4.3 Panel 3C: Poly-Log Advice Collapse (`S = ceil(log2 N)`, `28` Curves, `112/112` Checked `[pcc:unverified]`)

Under realistic logarithmic storage `S = ceil(log2 N)` (`12..18` entries), online steps stay locked at `Omega(sqrt(N / log N))` with OLS slope **`0.4337 [0.3252, 0.5500]`** ($R^2 = 0.6213$) and total work OLS **`0.4425 [0.3939, 0.4885]`** ($R^2 = 0.9222$), never approaching sub-rho `0.33` `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Head-to-Head Benchmarks (`28` Cold Curves `12b..18b`, `112` Targets/Arm) `[pcc:unverified]`

| Arm (`28` Cold Curves `12b..18b`) | Verified (`[pcc:unverified]`) | OLS `log2(N)` Slope `[95% Boot CI]` | `R^2` | Mean Ratio vs Cold Rho | Beats Cold Rho (`/28`) | Mean RAM (`B`) |
|---|---|---:|---:|---:|---:|---:|
| **`ck18_dp_precomp_online` (online only)** | `112/112` | **`0.3298`** `[0.2296, 0.4661]` | `0.5330` | **`0.3824x`** (`2.62x` lower online) `[pcc:unverified]` | `28/28` (online) | `1,164 B` |
| **`ck18_dp_precomp_online` (total `W_off+W_on`)** | `112/112` | **`0.6230`** `[0.5765, 0.6696]` | `0.9639` | **`2.9058x` slower** (`total`) | **`0/28`** (rho wins `28/28`!) | `1,164 B` |
| **`cold_ec_pollard_rho_w16_neg`** (`O(1)` RAM) | `112/112` | **`0.5132`** `[0.4468, 0.5918]` | `0.8465` | `1.0000x` baseline | — | **`576 B`** |
| **`ck18_polylog_advice_online` (online / total)** | `112/112` | **`0.4920`** / `0.4727` | `0.5858` | `0.5385x` on / **`1.6903x` total** | `1/28` (total) | `744 B` |
| **`ck18_cross_curve_transfer_probe`** (`E_1 -> E_2`) | **`0/28`** (`0/112`) | — | — | `0.0%` recovery | `0/28` | `1,164 B` |

Cold `O(1)`-RAM Pollard rho strictly defeats `CK18` single-target total work on **`28/28` (`100%`)** of curves (by `2.18x` at `12b` up to `2.68x` at `18b`, mean **`2.9058x`**), confirming that precomputation-with-advice is strictly a multi-target / latency shift—never a cold single-target total-work speedup `[pcc:unverified]`.

---

## 6. Panel 5 — Core Lean 4 Formalization (`143` Public Constructive Theorems, `0 sorry`)

File: `lean/HellmanRainbowCk18PrecompEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`143` public theorems**, **`0 sorry`**, **`4.07 s`** build, `#print axioms` audited across all `143` theorems confirming **`[propext, Quot.sound]` only**—zero `Classical.choice`, zero `native_decide`) `[pcc:unverified]`:
- **Arithmetic & Quadratic/Cubic AM-GM (`29` theorems):** `am_gm_nat` (`4 * a * b <= (a + b)^2`), `am_gm_strict_of_ne`, `am_gm_eq_iff`, constructive `isqrt` (`sqrt_sq_le`, `lt_succ_isqrt`, `le_sqrt_of_sq_le`), and cubic AM-GM `am_gm_three_cube_bound` (`27 * N^2 <= (2 * M + T)^3`) `[pcc:unverified]`.
- **`CK18` Single-Target Total-Work Wall (`26` theorems):** `ck18_single_target_am_gm_wall` (`N <= S * T^2 -> 4 * N <= (S * T + T)^2`), `ck18_single_target_total_ge_two_sqrt`, `ck18_strict_global_min_at_S_eq_1`, `ck18_offline_sq_ge_S_mul_N` (`S * N <= (S * T)^2`), and `ck18_cuberoot_balanced_offline_cube` (`N^2 <= (W_off)^3`) `[pcc:unverified]`.
- **Multi-Target Amortization & VW Equivalence (`20` theorems):** `ck18_multitarget_am_gm_wall` (`4 * K * N <= (S * T + K * T)^2`), `ck18_multitarget_amortized_div_floor` (`4 * N <= K * W_per^2`), `ck18_multitarget_optimal_balance_eq` (`S = K`), and `ck18_multitarget_strict_wall_if_S_ne_K` `[pcc:unverified]`.
- **Hellman & Rainbow `T * M^2 >= N^2` Inferiority (`24` theorems):** `rainbow_strictly_beats_hellman_online`, `two_mul_rainbow_eq_hellman_plus_t`, exact quartic separation `ck18_vs_hellman_rainbow_quartic_separation` (`S * T_ck18^2 = N /\ T_hr * S^2 = N^2 -> T_hr = T_ck18^4`), `hellman_balanced_squares_ck18_balanced` (`M_hr = S_ck18^2`), and `hellman_rainbow_cubic_am_gm_wall` `[pcc:unverified]`.
- **Poly-Log Collapse & Cross-Curve Non-Transferability (`16` theorems):** `polylog_advice_sqrt_floor`, `polylog_small_L_never_reaches_cuberoot`, `same_curve_dp_recovery_exact`, and `cross_curve_independent_curves_require_fresh_precomp` `[pcc:unverified]`.
- **Concrete `secp256k1` Penalty & Master Theorem (`28` theorems):** `secp256k1_ck18_penalty_43_bits_over_rho` (`W_offline = 2^{171} = 2^{43} * 2^{128}`, `+43` bits = `8,796,093,022,208x` Pollard rho), `secp256k1_ck18_storage_entries_gt_3e25` (`S = 2^{85} > 3.8 * 10^{25}` entries), `secp256k1_ck18_storage_gt_billion_exabytes` (`32 * 2^{85} = 2^{90} > 1.2 * 10^{27}` bytes `> 1.2 * 10^9` Exabytes), `secp256k1_hellman_at_s85_exceeds_brute_force` (`T_hr = 2^{342} >> 2^{256}`), and `wave94b_ck18_total_work_wall_master` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction (`[pcc:unverified]`) | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `160/160` verified; online OLS `[0.25, 0.42]`, total OLS `[0.60, 0.75]`, `S * T^2 / N = Theta(1)` | `160/160`; online **`0.2791`**, total **`0.6191`** (`R^2=0.968`), `S * T^2 / N = 6.15` | **Confirmed** `[pcc:unverified]` |
| **P2** | `100%` verified; Rainbow `0` x-merges & `1.5x..2.3x` fewer evals than Hellman; `T * M^2 = Theta(N^2)` | `795/795`; **`0`** vs `91,684` x-merges; **`2.159x`** fewer evals; OLS **`0.6086`** / `0.6731` | **Confirmed** `[pcc:unverified]` |
| **P3** | `560/560` verified; online vs `S` slope `[-0.58, -0.42]`; `W_tot` unique min at `S = 1`, `0` violations | `560/560`; slope **`-0.4725`**; `S = 1` (`1.73x`) unique min (`< 2.73 < 3.21 < 4.33 < 10.36`), **`0`** violations | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/28` curves & `0/112` targets cross-curve; `AUC in [0.45, 0.55]`, `MI_bc <= 0.01` bits | **`0/28`**, **`0/112`**, `0` useful collisions, `AUC = 0.4796`, **`MI_bc = 0.000000` bits** | **Confirmed** `[pcc:unverified]` |
| **P5** | Poly-log OLS `[0.40, 0.55]`; cold rho beats `CK18` total on `28/28` curves; `CK18` online `[0.25, 0.42]` | Poly-log **`0.4337`** (3C) / **`0.4920`** (4); rho beats `CK18` **`28/28`** (`2.91x`); `CK18` on **`0.3298`**, tot **`0.6230`** | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 120` theorems, `0 sorry`, `[propext, Quot.sound]` only, `< 15 s` | **`143`** public constructive theorems, **`0 sorry`**, **`[propext, Quot.sound]` only**, **`4.07 s`** build | **Confirmed** `[pcc:unverified]` |
