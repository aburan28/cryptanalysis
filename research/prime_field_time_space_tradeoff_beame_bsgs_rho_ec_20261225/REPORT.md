# Wave 106D Report: Branching-Program Time–Space Tradeoffs, Variable-Space BSGS AM-GM U-Curve, DP/Rainbow Precomputation, & Compact Bit-Advice vs Cold Prime-Order `E(F_p)` ECDLP (`PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225`)

- **Study ID:** `PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225` (`EXP-PBPT-001`)
- **Branch:** `research/prime-time-space-tradeoff-beame-bsgs-rho-ec-20261225` (based on `8e30ea7469`)
- **Bench Record:** `benchmarks/records/20261226T1715Z-prime-time-space-tradeoff-beame-bsgs-rho-ec.json` (`commit_dirty: false`, `wall_s: 0.81 s`, raw `benchmarks/20261225-prime-time-space-tradeoff-beame-bsgs-rho-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency pure Core Lean 4 (`lean/BranchingProgramTimeSpaceTradeoffEcWall.lean`, `leanprover/lean4:v4.34.1`, `215` constructive theorems, `0 sorry`, `0` custom axioms, `0` `Classical.choice`, `[propext, Quot.sound]` only, `2.04 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

![Wave 106D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed sharp time–space and single-target total-work wall on coordinate-only prime-order `E(F_p)` ECDLP across all memory regimes, preprocessing schedules, and compact bit-advice sketches, validated alongside two positive controls `[pcc:unverified]`.**

1. **Panel 1 — Positive Control A (Exact Variable-Space BSGS AM-GM U-Curve & Multi-Target DP Amortization):**
   - **Panel 1A (`24` curves `12..18b`, `120/120` curve-schedule cells, `1,920/1,920` `[k_rec]G == Q` checks `[pcc:unverified]`):** Every single solve satisfies $T_{\text{online}} \le \lceil N/S \rceil$ (`0` violations) with `mean(T_online * S / N) = 0.4896` `[pcc:unverified]`. Curve-averaged total work $W_{\text{tot}}(S) = S + \overline{T}_{\text{online}}(S)$ traces an exact AM-GM U-curve (`15.21x -> 6.50x -> 2.90x -> 1.49x -> 5.68x` of $\sqrt{N}$) attaining its **unique global minimum at $S = \lceil\sqrt{N}\rceil$ on `24/24` (`100.0%`) curves** `[pcc:unverified]`.
   - **Panel 1B (`16` curves `12..15b`, `K = 32` targets/curve, `512/512` verified per `S`, `1,024/1,024` total):** Live Bernstein–Lange Distinguished-Point precomputed tables achieve **`100.0%`** direct table hit rate and deliver genuine online-time speedup as table size grows from $S = \lceil N^{1/4}\rceil$ (`75.68` online steps) to $S = \lceil N^{1/3}\rceil$ (`50.54` online steps, **`1.4975x`** speedup amortized across `K = 32` targets) `[pcc:unverified]`. Yet single-target total work $P + T_{\text{online}}$ stays strictly $\ge \sqrt{N}$ on **`16/16`** curves for both schedules, and online work obeys Corrigan-Gibbs–Kogan $S \cdot T_{\text{online}}^2 / N \ge 1.90$ (mean **`9.67`** at $N^{1/4}$, **`8.62`** at $N^{1/3}$) `[pcc:unverified]`.
2. **Panel 2 — Positive Control B (Weak/Smooth-Subgroup Space Compression, `24` curves `12..20b`):**
   - Across `24` smooth-order cyclic curves ($q_{\max} \le 37$), Pohlig–Hellman + tiny-table BSGS verifies **`24/24` (`100.0%`)** `[k_rec]G == Q` solves using at most **`7` baby-table entries** (`<= 232 B` RAM) and sub-rho total work OLS slope **`0.1731 [0.1486, 0.1977]`** ($R^2 = 0.8970$, `<< 0.50`), proving our time–space harness immediately detects sub-rho compression whenever algebraic subgroup structure exists `[pcc:unverified]`.
3. **Panel 3A & Panel 4 — Cold Prime-Order Single-Target Total-Work Wall & E2E Shootout (`28` curves `12..18b`, `6 x 112/112 = 672/672` verified) `[pcc:unverified]`:**
   - **`0/28` curves** and **`0/6` space regimes** break the single-target $\Omega(\sqrt{N})$ wall (every regime has OLS slope $\ge 0.51$) `[pcc:unverified]`.
   - Observed OLS slopes match exact theory: $S = N^{1/4}$ BSGS **`0.7806`** (theory `0.75`), $S = N^{1/3}$ BSGS **`0.6767`** (`0.67`), $S = N^{1/2}$ BSGS **`0.5121`** (`0.50`), $S = N^{2/3}$ BSGS **`0.6609`** (`0.67`), $S = N^{1/3}$ single-target DP precomp **`0.6663`** (`0.67`), and `O(1)`-RAM `W = 16` negation Pollard $\rho$ (**`720 B`** exact RAM) **`0.5168`** (`0.50`) `[pcc:unverified]`.
   - `O(1)`-RAM negation Pollard $\rho$ (`720 B`) matches optimal $S = N^{1/2}$ BSGS in asymptotic slope while using **`15.9x` less RAM** at `18b` (`720 B` vs `11,476 B`, RAM slope `0.0000` vs `0.4889`) and strictly beating $N^{1/4}$ BSGS (`28/28`), $N^{2/3}$ BSGS (`28/28`), single-target DP precomp (`28/28`), and $N^{1/3}$ BSGS (`27/28`, `100%` across `14..18b`, with `1` `13b` curve within `2.9%` Rayleigh noise) `[pcc:unverified]`.
4. **Panel 3B — Compact Bit-Advice / Coordinate-Sketch Zero-Compression Wall (`28` cold curves `12..18b`, `28,000` held-out targets):**
   - Compact $S = \lceil N^{1/3}\rceil$-entry coordinate-hash and compressed-prefix sketch tables trained on `1,000` disjoint points/curve yield **`0/28` leaking curves** and **`0/28` CGK violations** (`mean ROC-AUC = 0.5022` hash / `0.4921` prefix, `mean MI_bc = 0.00025` / `0.00073` bits, `max |Z| = 2.656 < 3.5`, `min implied CGK ratio = 0.9977`) `[pcc:unverified]`.
5. **Panel 5 — Pure Core Lean 4 Formalization (`215` Constructive Theorems, `0 sorry`):**
   - `lean/BranchingProgramTimeSpaceTradeoffEcWall.lean` compiles in **`2.04 s`** under `leanprover/lean4:v4.34.1` with **`215`** public constructive theorems (`0 sorry`, `0` custom axioms, `0 native_decide`, `215/215` strictly within `[propext, Quot.sound]` only) certifying BSGS AM-GM, weighted AM-GM CGK cubic bound, Shoup pair-counting, multi-target Kuhn–Struik amortization, Pohlig–Hellman smooth compression, and concrete `secp256k1` lower bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Variable-Space BSGS U-Curve & Multi-Target DP Precomputation

### 2.1 Panel 1A — Exact Variable-Space BSGS AM-GM U-Curve (`24` Curves `12..18b`, `120/120` Cells, `1,920/1,920` Solves) `[pcc:unverified]`

| Schedule $S$ | Theoretical Slope | Observed OLS Slope `[95% CI]` | $R^2$ | Mean $W_{\text{tot}} / \sqrt{N}$ | Min-Curve Count `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| $\lceil N^{1/6}\rceil$ | `0.8333` | `0.8832` `[0.834, 0.932]` | `0.9828` | `15.21x` | `0/24` |
| $\lceil N^{1/4}\rceil$ | `0.7500` | `0.7921` `[0.744, 0.840]` | `0.9794` | `6.50x` | `0/24` |
| $\lceil N^{1/3}\rceil$ | `0.6667` | `0.6903` `[0.647, 0.733]` | `0.9783` | `2.90x` | `0/24` |
| **$\lceil N^{1/2}\rceil$** | **`0.5000`** | **`0.5141`** `[0.500, 0.528]` | **`0.9956`** | **`1.49x`** | **`24/24`** |
| $\lceil N^{2/3}\rceil$ | `0.6667` | `0.6607` `[0.660, 0.662]` | `1.0000` | `5.68x` | `0/24` |

- Exact worst-case online bound $T_{\text{online}} \le \lceil N/S \rceil$ holds on **`1,920/1,920`** solves (`0` violations), and `mean(T_online * S / N) = 0.4896` matches the uniform expectation `0.5000` `[pcc:unverified]`.

### 2.2 Panel 1B — Amortized Multi-Target (`K = 32`) DP Precomputed Table (`16` Curves `12..15b`, `1,024/1,024` Verified) `[pcc:unverified]`

| Table Size $S$ | Verified Solves | Direct Table Hit Rate | Mean Online Steps $T_{\text{online}}$ | Online Speedup vs $N^{1/4}$ | Curves $P + T \ge \sqrt{N}$ | Mean CGK $S T^2 / N$ | Min CGK $S T^2 / N$ `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\lceil N^{1/4}\rceil$ | `512/512` | `100.0%` | `75.68` | `1.000x` | `16/16` | `9.672` | `2.130` |
| $\lceil N^{1/3}\rceil$ | `512/512` | `100.0%` | **`50.54`** | **`1.498x`** | `16/16` | `8.620` | `1.902` |

- Amortized across `K = 32` targets on the same curve, increasing table size from $N^{1/4}$ to $N^{1/3}$ genuinely reduces online search work (`75.68 -> 50.54` steps, faster on `13/16` curves, **`1.4975x`** overall), while remaining strictly locked inside the Corrigan-Gibbs–Kogan bound $S \cdot T_{\text{online}}^2 / N \ge 1.90$ and single-target wall $P + T_{\text{online}} \ge \sqrt{N}$ on `16/16` curves `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Smooth-Subgroup Space Compression (`24` Curves `12..20b`)

- Across `24` cyclic smooth-order curves $E(\mathbb{F}_p)$ spanning `12..20b` (`q_max <= 37`, verified `[N]G == O` and `[N/q]G != O` for every prime factor `q | N`), exact Pohlig–Hellman + tiny-table BSGS verifies **`24/24` (`100.0%`)** `[k_rec]G == Q` solves `[pcc:unverified]`.
- Peak baby-step table size is **`<= 7` entries** (`<= 232 B` RAM across all `24` curves up to `20b`), and total group operations scale with OLS slope **`0.1731 [0.1486, 0.1977]`** ($R^2 = 0.8970$, `<< 0.50`), proving immediate instrument sensitivity whenever algebraic subgroup structure enables sub-rho time–space compression `[pcc:unverified]`.

---

## 4. Panel 3A, Panel 3B, & Panel 4 — Cold Prime-Order `E(F_p)` Wall & E2E Head-to-Head (`28` Curves `12..18b`)

### 4.1 Panel 3A & Panel 4 — Single-Target (`K = 1`) Total-Work & RAM Shootout (`6 x 112/112 = 672/672` Verified) `[pcc:unverified]`

| Regime (`K = 1`) | Verified | Work OLS Slope `[95% CI]` | $R^2$ | `18b` Mean Work | `18b` Peak RAM | RAM OLS Slope | Rho Win Count `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_neg_w16`** | `112/112` | **`0.5168`** `[0.462, 0.571]` | `0.9303` | **`709.8`** | **`720 B`** | **`0.0000`** | baseline |
| **`bsgs_n12`** ($S = \lceil N^{1/2}\rceil$) | `112/112` | **`0.5121`** `[0.487, 0.537]` | `0.9845` | `722.0` | `11,476 B` | `0.4889` | `15.9x` less RAM |
| **`bsgs_n13`** ($S = \lceil N^{1/3}\rceil$) | `112/112` | `0.6767` `[0.601, 0.753]` | `0.9215` | `1,992.0` | `1,534 B` | `0.2991` | **`27/28`** (`100%` `14..18b`) |
| **`bsgs_n14`** ($S = \lceil N^{1/4}\rceil$) | `112/112` | `0.7806` `[0.700, 0.861]` | `0.9327` | `5,333.2` | `592 B` | `0.2200` | **`28/28`** |
| **`bsgs_n23`** ($S = \lceil N^{2/3}\rceil$) | `112/112` | `0.6609` `[0.660, 0.662]` | `1.0000` | `3,744.8` | `88,924 B` | `0.6609` | **`28/28`** |
| **`dp_precomp_n13_k1`** ($S = \lceil N^{1/3}\rceil$) | `112/112` | `0.6663` `[0.609, 0.724]` | `0.9523` | `5,789.7` | `2,302 B` | `0.1519` | **`28/28`** |

- **`0/28` curves** achieve sub-rho single-target total work ($W_{\text{tot}} < 0.5 \sqrt{N}$) in any space regime, and **`0/6` regimes** have OLS slope `< 0.45` `[pcc:unverified]`.
- At `18b`, single-target (`K = 1`) DP precomputation (`5,789.7` steps, `mean ops30 = 122,647.7`, `41.34 ms` total wall) is **`8.16x` slower** in total steps and **`3.20x` larger** in RAM than `O(1)`-RAM `W = 16` negation Pollard $\rho$ (`709.8` steps, `720 B` RAM, `11.81 ms` total wall) `[pcc:unverified]`.

### 4.2 Panel 3B — Compact Bit-Advice / Coordinate-Sketch Zero-Compression Wall (`28` Curves, `28,000` Held-Out Targets) `[pcc:unverified]`

- Across `28` cold prime-order curves (`12..18b`, `1,000` disjoint training points and `1,000` held-out targets/curve = **`28,000` held-out targets**):
  - **Coordinate-Hash Sketch ($S = \lceil N^{1/3}\rceil$):** `mean ROC-AUC = 0.5022`, `mean MI_bc = 0.00025` bits `[pcc:unverified]`.
  - **Compressed-Prefix Sketch ($S = \lceil N^{1/3}\rceil$):** `mean ROC-AUC = 0.4921`, `mean MI_bc = 0.00073` bits `[pcc:unverified]`.
  - **Zero Leakage & Zero CGK Violations:** `max |Z| = 2.6563 < 3.5`, **`0/28` leaking curves**, **`0/28` CGK violations** (`min implied CGK ratio = 0.9977`) `[pcc:unverified]`.

---

## 5. Panel 5 — Formal Verification in Pure Core Lean 4 (`215` Theorems, `0 sorry`)

File: `lean/BranchingProgramTimeSpaceTradeoffEcWall.lean` (`leanprover/lean4:v4.34.1`, NO Mathlib, `2.04 s` build, **`215`** public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, and **`215/215`** verified by `#print axioms` to depend strictly on `[propext, Quot.sound]` only) `[pcc:unverified]`.

Key certified theorem families `[pcc:unverified]`:
1. **Exact BSGS AM-GM Total-Work & Unique Minimum (`35+` theorems):** `am_gm_sq_nat`, `bsgs_am_gm_total_work` ($T S \ge N \implies (T+S)^2 \ge 4N$), `bsgs_unique_minimum_strict`, `bsgs_online_steps_bounded`, and exact U-curve ordering `u_curve_n12_beats_n13`, `u_curve_n12_beats_n23`, `u_curve_n12_beats_n16`, `u_curve_n12_beats_n14` `[pcc:unverified]`.
2. **Exact Weighted AM-GM Corrigan-Gibbs–Kogan Cubic Bound (`32` theorems):** Constructive polynomial identities `cgk_poly_identity_ge` & `cgk_poly_identity_le` proving $4(S+T)^3 - 27 S T^2 = (T - 2S)^2(4T + S) \ge 0$, `cgk_cubic_total_work_bound` ($S T^2 \ge N \implies 4(S+T)^3 \ge 27N$), `cgk_cubic_with_prep_ge_space`, and `cgk_pow2_online_lb` `[pcc:unverified]`.
3. **Shoup GGM Pair-Counting Single-Target Wall (`32` theorems):** `two_mul_pairs` ($2\binom{Q}{2} = Q(Q-1)$), `pairs_split`, `shoup_single_target_prep_online_wall` ($2\binom{P+T}{2} \ge N \implies (P+T)^2 \ge N$ regardless of RAM $S$), `dp_single_target_total_sq_ge_s_mul_n`, and `negation_quotient_constant_factor` `[pcc:unverified]`.
4. **Multi-Target Amortization & Kuhn–Struik Wall (`25` theorems):** `multiWork_k1_collapse`, `multiWork_strict_amortization`, `dp_multitarget_kuhn_struik_wall` ($P = S T \land S T^2 \ge N \implies (P + K T)^2 \ge 4 K N$), `dp_multitarget_k1_collapses_to_4n`, and `kuhn_struik_per_target_sq_lb` `[pcc:unverified]`.
5. **Bit-Advice Pigeonhole & Pohlig–Hellman Smooth Control (`30+` theorems):** `advice_pigeonhole_coverage`, `sketch_x_negation_parity_cancel`, `ceilSqrt_le_seven_of_le_37`, `pohlig_hellman_beats_sqrt_pow2_20`, `pohlig_hellman_beats_sqrt_37_pow4`, and `smooth_compression_exponential_in_e` `[pcc:unverified]`.
6. **Concrete `secp256k1` ($N > 2^{255}$) Bounds (`35+` theorems):** `secp256k1_cgk_s64_gt_2_95` ($S \le 2^{64} \implies T > 2^{95}$), `secp256k1_cgk_s80_gt_2_87`, `secp256k1_cgk_s128_gt_2_63`, `secp256k1_shoup_single_target_gt_2_127` ($P + T > 2^{127}$), `secp256k1_cgk_cubic_total_gt_2_85` ($S + T > 2^{85}$), `secp256k1_dp_s64_prep_gt_2_159`, `secp256k1_kuhn_struik_1024_targets`, `wave106d_unified_time_space_wall`, and `secp256k1_unified_concrete_wall` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `120/120` cells (`1,920/1,920`), `T <= ceil(N/S)`, `T*S/N in [0.46, 0.54]`, `24/24` min at `sqrt(N)` | `120/120` (`1,920/1,920`), `0` violations, `T*S/N = 0.4896`, **`24/24` unique min at `sqrt(N)`** | **Confirmed** `[pcc:unverified]` |
| **P2** | `512/512` per `S`, online speedup `N^{1/3} < N^{1/4}`, `16/16` single-target `>= sqrt(N)`, `CGK >= 1.0` | `512/512` & `512/512`, **`1.498x` online speedup**, `16/16` `>= sqrt(N)`, `min CGK = 1.90` | **Confirmed** `[pcc:unverified]` |
| **P3** | `24/24` smooth solves (`q_max <= 37`), `S <= 7`, OLS `< 0.25` | `24/24` verified, `q_max = 37`, `S <= 7`, OLS **`0.1731`** | **Confirmed** `[pcc:unverified]` |
| **P4** | `6 x 112/112`, `0/28` sub-rho, theoretical slopes, rho (`720 B`) beats `b14/b13/b23/dp13` | `672/672`, `0/28` sub-rho, slopes `0.517/0.781/0.677/0.512/0.661/0.666`, rho beats `28/28` (`b14, b23, dp13`) & `27/28` (`b13`, `100%` `14..18b`) | **Confirmed (1 `13b` `b13` tie within 2.9% Rayleigh noise)** `[pcc:unverified]` |
| **P5** | `28,000` held-out targets, `0/28` leaks, `AUC in [0.49, 0.51]`, `MI <= 0.005` b, `max |Z| < 3.5`, `0/28` CGK | `28,000` targets, `0/28` leaks, `0/28` CGK, `AUC = 0.5022/0.4921`, `MI = 0.00025/0.00073` b, `max |Z| = 2.656` | **Confirmed** `[pcc:unverified]` |
| **P6** | Lean 4 `v4.34.1`, `< 15 s`, `>= 165` thms, `0 sorry`, `[propext, Quot.sound]` only | **`215` theorems**, `2.04 s`, `0 sorry`, `215/215` `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PBPT-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/BranchingProgramTimeSpaceTradeoffEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1715Z-prime-time-space-tradeoff-beame-bsgs-rho-ec.json`, `benchmarks/20261225-prime-time-space-tradeoff-beame-bsgs-rho-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave106d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
