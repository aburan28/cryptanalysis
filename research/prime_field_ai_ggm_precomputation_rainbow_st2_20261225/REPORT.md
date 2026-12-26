# Prime-Field `E(F_p)` Auxiliary-Input Generic Group Model (`AI-GGM`), Live Hellman & Oechslin Rainbow-Table Precomputation (`S T^2 = Omega(N)`), Single-Target `P + T >= 2 sqrt(N)` Optimality, and `L`-Target Amortization vs Kuhn–Struik Pollard Rho

- **Study ID:** `PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225`
- **Expspec ID:** `EXP-AIGGM-001`
- **Branch:** `research/prime-ai-ggm-precomputation-rainbow-st2-20261225`
- **Measured Clean-Tree Commit:** `ce0f753fb0` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T0702Z-prime-ai-ggm-precomputation-rainbow-st2.json` (`wall_s = 0.741 s`, `results_sha256 = 3243fec0a35e8958d5d78b2d764c02c076405effdc51bf76a174ef5e62484ec0`) `[pcc:unverified]`
- **Otto Certificate Audit:** `otto audit --reverify` exit `0` (`accept`, `otto_lab/check_wave77b.py`) `[pcc:unverified]`
- **Core Lean 4 Formalization:** `lean/AiGgmPrecomputationRainbow.lean` (`leanprover/lean4:v4.34.1`, `118` constructive theorems, `0 sorry`, standard axioms only, zero external dependencies) `[pcc:unverified]`
- **Verdict:** **`CLOSED_OBSTRUCTED_AI_GGM_OPTIMAL`** — Live additive-walk Hellman and Oechslin Rainbow tables deliver genuine sub-$\sqrt{N}$ online ECDLP recovery on prime-field $E(\mathbb{F}_p)$ (`4.16x` faster online than cold `<-1>`-rho at `18b`), yet obey the Corrigan–Gibbs–Kogan $S T^2 = \Omega(N)$ lower bound with `0` violations across all `128` cells and `4` strategies, strictly lose in single-target total work $P + T \ge 2\sqrt{N}$ on `32/32` (`100%`) curves, and strictly lose in $L$-target amortized total work to live Kuhn–Struik multi-target Pollard rho on `50/50` (`100%`) batches (`[pcc:unverified]`).

![AI-GGM Precomputation, S T^2 Tradeoff, Kuhn-Struik Amortization, and 256-Bit Wall](REPORT.svg)

---

## 1. Executive Summary & Decision Table

Across `32` deterministic prime-order prime-field curves $E(\mathbb{F}_p)$ (`12b..18b`, `#E(F_p) = N` strictly prime, `N != p`, cofactor `h = 1`) and **`9,636/9,636` (`100%`)** curve-verified `[k_rec]G == Q` ECDLP recoveries (`0` failures), every pre-registered prediction `P1..P5` in `PREDICTIONS.md` passed cleanly (`[pcc:unverified]`):

| Panel / Question | Key Metric (Clean-Tree `benchrec`) | Pre-Registered Gate | Verdict |
|---|---|---|---|
| **Panel 1 (Positive Control A, `32` curves `12b..18b`)** | `768/768` verified; 1-pass coverage `73.83%` (Rainbow) / `71.09%` (Hellman); online OLS slopes `0.277` (Rainbow) & `0.293` (Hellman) vs `0.506` (cold `W=16` `<-1>`-rho); `18b` Rainbow online **`4.16x`** faster than cold rho `[pcc:unverified]` | `100%` verified, `>= 65%` coverage, online slope `< 0.40`, `18b` speedup `>= 3.0x` | **CONFIRMED** `[pcc:unverified]` |
| **Panel 2A (`AI-GGM` `S T^2 = Omega(N)` Sweep, `128` cells)** | `2,048/2,048` verified; **`0` violations** (`min S*T^2/N = 0.366`); OLS `S*T^2` slopes `1.008` (Rainbow) & `0.995` (Hellman); Rainbow beats Hellman `4.82x` (`11.89` vs `57.34`); BSGS & `small-x` obey `S*T = Theta(N)` (`1.008` / `1.005`, `small-x` `S*T/N = 0.949`) `[pcc:unverified]` | `0` violations, `S*T^2` slope in `[0.90, 1.12]`, `small-x` `S*T/N` in `[0.80, 1.25]` | **CONFIRMED** `[pcc:unverified]` |
| **Panel 2B (Single-Target `P + T >= 2 sqrt(N)` Barrier)** | `0` violations (`min (P+T)/(2 sqrt(N)) = 4.30`); `S = N^{1/3}` Rainbow total-work OLS slope **`0.671`** (`R^2 = 0.975`); loses to cold `<-1>`-rho on **`32/32` (`100%`)** curves (`45.99x` slower at `18b`) `[pcc:unverified]` | `32/32` loss vs rho, total slope in `[0.60, 0.74]`, `>= 1.0` on all cells | **CONFIRMED** `[pcc:unverified]` |
| **Panel 3 (`L`-Target Amortization vs Kuhn–Struik & `256`-Bit Wall)** | `6,820/6,820` verified across `50` batches (`L in {1..256}`); live Kuhn–Struik `<-1>`-rho scales at **`-0.547`** vs `log2(L)` (`17.65x` speedup `L=1 -> 256`) and beats amortized Rainbow on **`50/50` (`100%`)** batches; exact AM-GM minimum ratio near `L* ~ N^{1/3}` (`> 2^{85.3}` at `256`b) `[pcc:unverified]` | `100%` verified, KS slope in `[-0.58, -0.42]`, KS dominates all batches | **CONFIRMED** `[pcc:unverified]` |
| **Panel 4 (Core Lean 4 `v4.34.1` Formalization)** | `118` constructive theorems, `0 sorry`, `0` custom axioms, zero external deps, `lake build` in `8.15 s` `[pcc:unverified]` | `>= 80` theorems, `0 sorry`, `< 15 s` | **CONFIRMED** `[pcc:unverified]` |

---

## 2. Panel 1: Live Positive Control A — Sub-$\sqrt{N}$ Online Rainbow & Hellman Solvers on `E(F_p)`

Using `O(1)`-addition-per-step additive random-walk maps $F_j(P) = P + [s_{j, h_j(P)}]G$ with exact discrete-log offset tracking, distinguished-point (`DP`) termination, and Bernstein–Lange heavy-basin selection (retaining the `S` distinct endpoints with highest hit count), both `rainbow_dp` (`K = 2` colored DP-Rainbow table) and `hellman_dp` (`r = 4` independent DP subtables) achieve exact recovery on `768/768` targets across `32` prime-order curves (`12b..18b`) and live sub-$\sqrt{N}$ online scaling (`[pcc:unverified]`):

| Bits (`k` curves) | Mean `N` | Mean `S` | `P_rb` ops | `rb` 1-Pass Cov | `rb` Online Ops | `hl` Online Ops | Cold `W=16` Rho | `rho / rb_on` (`[pcc:unverified]`) | `rb` Total / Rho |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` (`5`) | `2,853` | `14.6` | `1,248` | `80.0%` | `34.3` | `61.0` | `51.0` | `1.76x` | `25.20x` |
| `13` (`5`) | `6,485` | `19.2` | `2,013` | `65.0%` | `40.0` | `66.9` | `66.1` | `1.75x` | `31.20x` |
| `14` (`5`) | `12,025` | `23.6` | `3,152` | `67.5%` | `54.8` | `103.3` | `97.4` | `1.90x` | `35.32x` |
| `15` (`5`) | `28,223` | `30.8` | `6,069` | `67.5%` | `70.0` | `150.6` | `160.0` | `2.38x` | `38.62x` |
| `16` (`4`) | `56,318` | `38.8` | `8,335` | `71.9%` | `93.4` | `122.4` | `167.1` | `2.00x` | `50.57x` |
| `17` (`4`) | `105,950` | `47.8` | `14,658` | `81.2%` | `77.4` | `164.5` | `297.7` | `4.62x` | `50.11x` |
| `18` (`4`) | `207,338` | `59.2` | `20,928` | `87.5%` | `113.4` | `223.0` | `461.3` | **`4.16x`** | **`45.99x`** |

- **OLS scaling (`log_2(ops)` vs `log_2(N)`, `n = 32` curves):**
  - `rainbow_dp` online: **`0.2770`** (`95% CI [0.1933, 0.3607]`, `R^2 = 0.604`) — strictly sub-`0.50` (`[pcc:unverified]`).
  - `hellman_dp` online: **`0.2929`** (`95% CI [0.2218, 0.3640]`, `R^2 = 0.702`) — strictly sub-`0.50` (`[pcc:unverified]`).
  - `cold_neg_rho_w16`: **`0.5059`** (`95% CI [0.4560, 0.5558]`, `R^2 = 0.935`) — matching exact $\Theta(\sqrt{N})$ (`[pcc:unverified]`).
  - `rainbow_dp` single-target total work ($P + T_{\text{online}}$): **`0.6711`** (`95% CI [0.6313, 0.7110]`, `R^2 = 0.975`) — matching exact $\Theta(N^{2/3})$ and losing to cold `<-1>`-rho on **`32/32` (`100%`)** of curves (`[pcc:unverified]`).

---

## 3. Panel 2: Corrigan–Gibbs–Kogan `S * T^2 = Omega(N)` Sweep Across `4` Strategies & `4` Storage Regimes

Across all `128` curve-storage cells (`32` curves $\times$ $S \in \{N^{1/6}, N^{1/4}, N^{1/3}, N^{1/2}\}$, `2,048/2,048` verified solves), **`0` cells** violate $S T_{\text{online}}^2 = \Omega(N)$ (`min S*T^2/N = 0.3661`) and **`0` cells** violate $(P + T_{\text{online}}) \ge 2\sqrt{N}$ (`min (P+T)/(2 sqrt(N)) = 4.2985`) (`[pcc:unverified]`):

| Storage Regime | Rainbow `S*T^2/N` | Hellman `S*T^2/N` | BSGS `S*T^2/N` | `small-x` `S*T^2/N` | BSGS `S*T/N` | `small-x` `S*T/N` | Rainbow `(P+T)/(2 sqrt(N))` | Rainbow Total Slope |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `N^(1/6)` | `28.45` | `138.75` | `2,028.86` | `5,819.47` | `0.539` | `0.795` | `9.59x` | `0.484` |
| `N^(1/4)` | `8.03` | `51.39` | `767.69` | `7,278.37` | `0.514` | `1.072` | `12.21x` | `0.609` |
| `N^(1/3)` | `6.45` | `21.99` | `305.33` | `1,015.37` | `0.504` | `0.860` | `16.80x` | `0.639` |
| `N^(1/2)` | `4.64` | `17.23` | `57.86` | `241.52` | `0.482` | `1.069` | `36.81x` | `0.780` |

- **Exact `S * T^2 = Theta(N)` tightness (pooled `n = 128` cells):**
  - `rainbow_dp`: OLS `log_2(S T^2)` vs `log_2(N)` slope **`1.0084`** (`[0.874, 1.143]`), mean `S*T^2/N = 11.89` (`[pcc:unverified]`).
  - `hellman_dp`: OLS `log_2(S T^2)` vs `log_2(N)` slope **`0.9947`** (`[0.833, 1.156]`), mean `S*T^2/N = 57.34` (`rainbow_dp` beats `hellman_dp` by **`4.82x`** in normalized `S*T^2/N` across all `4` regimes) (`[pcc:unverified]`).
- **Strict inferiority of `bsgs_precomp` and coordinate-biased `small_x_index`:**
  - `bsgs_precomp` obeys $S T_{\text{online}} \approx N / 2$ (OLS slope **`1.0077 [0.964, 1.051]`**, mean `S*T/N = 0.5099`), inflating `S*T^2/N` to `305.3x` at `N^{1/3}` and `2,028.9x` at `N^{1/6}` (`[pcc:unverified]`).
  - Even with an idealized full-group offline scan (`P = N - 1`) storing the exact `S` globally smallest-$x$ points on $E(\mathbb{F}_p)$, `small_x_index` obeys $S T_{\text{online}} \approx N$ (OLS slope **`1.0049 [0.937, 1.073]`**, mean `S*T/N = 0.9490`), confirming **zero coordinate shortcut** from small affine `x`-coordinates (`[pcc:unverified]`).

---

## 4. Panel 3: Live `L`-Target Amortization vs Kuhn–Struik Multi-Target Pollard Rho & `256`-Bit Wall

Across `10` curves (`2` each at `14b..18b`) and `5` batch sizes $L \in \{1, 4, 16, 64, 256\}$ (`50` batches, **`6,820/6,820`** verified solves), live signed-Union-Find Kuhn–Struik `<-1>`-rho achieves exact $O(\sqrt{N / L})$ per-target scaling (OLS slope of `log_2(W_KS / sqrt(N))` vs `log_2(L)` = **`-0.5466 [-0.596, -0.498]`**, `R^2 = 0.915`, **`17.65x`** per-target speedup from `L = 1` to `L = 256`) and **strictly dominates amortized Rainbow total work `(P + L * T_online) / L` on `50/50` (`100%`) of batches** (`[pcc:unverified]`):

| Batch Size `L` | Mean KS Rho Ops / Target | Mean Rainbow Amortized `(P+LT)/L` | Mean Rainbow Online-Only `T` | Rainbow Amort / KS Rho | Rainbow Online / KS Rho | KS / `sqrt(N)` |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `278.5` | `11,111.4` | `70.3` | `43.24x` | `0.331x` | `1.035` |
| `4` | `247.2` | `2,878.0` | `117.7` | `11.48x` | `0.482x` | `0.953` |
| `16` | `87.0` | `773.3` | `83.2` | `9.12x` | `1.195x` | `0.319` |
| `64` (`~ L*`) | `34.3` | `262.6` | `90.0` | **`7.63x` (min)** | `2.839x` | `0.129` |
| `256` | `15.2` | `130.2` | `87.1` | `8.85x` | `6.211x` | `0.059` |

**Exact AM-GM Separation (Theoretical + Empirical):** By constructive AM-GM (`multi_target_st2_amgm_total_work` in Lean 4), ANY preprocessing table obeying $S T^2 \ge N$ and $P \ge S T$ satisfies $(P + L T)^2 \ge 4 L N$ for **every** $L \ge 1$. Consequently, amortized Rainbow total work **never** beats simultaneous Kuhn–Struik multi-target Pollard rho ($\Theta(\sqrt{N / L})$ per target, `O(L)` RAM, `P = 0`), reaching its **minimum penalty ratio** precisely at $L^* = P / T = N^{1/3}$ (`L = 64` above: `7.63x`, rising back to `8.85x` at `L = 256`!) (`[pcc:unverified]`). Only when targets arrive **sequentially** (preventing simultaneous batching) can Rainbow beat independent single-target rho ($\sqrt{N}$/target) once $L > N^{1/6}$ (`2^{42.7}` targets at `256`-bit), reaching full amortization $P / L \le T$ at $L^* = N^{1/3}$ (`[pcc:unverified]`).

### Exact `256`-Bit (`secp256k1` / `P-256`) `AI-GGM` Resource Wall

Even ignoring constant factors (`S * T^2 = N`, `P = S * T`, conservative `16` bytes per stored endpoint), attacking a `256`-bit prime-order curve requires astronomical offline work and storage (`[pcc:unverified]`):

| Advice `S` | `T_online` Lower Bound | `P_offline` Lower Bound | `16` B/Entry Storage | Full-Amortization `L* = P/T` |
|---:|---:|---:|---:|---:|
| `2^{32}` | `2^{112}` | `2^{144}` | `68.7 GB` | `2^{32}` |
| `2^{48}` | `2^{104}` | `2^{152}` | `4.50 PB` | `2^{48}` |
| **`2^{64}`** | **`2^{96}`** | **`2^{160}`** | **`295.15 EB` (`> 2` EB even at `1` bit/entry)** | **`2^{64}`** |
| `2^{80}` | `2^{88}` | `2^{168}` | `1.93 x 10^7 EB` | `2^{80}` |
| **`2^{85.33}` (`N^{1/3}`)** | **`2^{85.33}`** | **`2^{170.67}`** | **`7.80 x 10^8 EB`** | **`2^{85.33}`** |
| `2^{96}` | `2^{80}` | `2^{176}` | `1.27 x 10^{12} EB` | `2^{96}` |
| `2^{128}` | `2^{64}` | `2^{192}` | `5.44 x 10^{21} EB` | `2^{128}` |

---

## 5. Panel 4: Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization

`lean/AiGgmPrecomputationRainbow.lean` compiles cleanly in `8.15 s` with zero external dependencies, **`118` constructive theorems**, **`0 sorry`**, and standard axioms only (`[pcc:unverified]`):

1. **Additive-Walk & Signed-UF Exact Recovery (`15` theorems):** `collision_exact_recovery_int`, `collision_exact_recovery_nat`, `rerandomized_target_recovery_int`, `rainbow_color0_recovery_int`, `negation_pair_relation_int`, `same_target_opposite_sign_eq`, `signed_uf_transitive_same_sign`, `signed_uf_transitive_opp_sign`.
2. **Chain Coverage & Corrigan–Gibbs–Kogan `S * T^2 = Omega(N)` (`21` theorems):** `non_colliding_chain_st2`, `cgk_factored_form`, `cgk_zero_advice_reduces_to_shoup_sqrt`, `cgk_s_n_third_implies_t_ge_n_third`, `cgk_s_n_quarter_t_bound`, `cgk_s_sqrt_n_t_bound`, `size_biased_ge_mean_two`.
3. **Single-Target Total-Work `P + T >= 2 sqrt(N)` Optimality (`22` theorems):** `int_am_gm_sq`, `nat_am_gm_strict_when_ne`, `single_target_pt_total_work`, `single_target_st2_total_work`, `single_target_sqrt_threshold`, `rainbow_n_third_total_work_strict_loss`, `precomp_online_sub_sqrt_forces_offline_super_sqrt`.
4. **BSGS & `small-x` vs Rainbow Separation (`15` theorems):** `bsgs_st_implies_st2_inflated`, `bsgs_strictly_worse_than_rainbow_small_s`, `bsgs_at_s_n_third_has_t_n_two_thirds`, `small_x_no_shortcut_when_st_ge_n`, `small_x_full_scan_loses_to_sqrt`.
5. **`L`-Target Amortization vs Kuhn–Struik Multi-Target Rho (`19` theorems):** `multi_target_st2_amgm_total_work`, `rainbow_n_third_never_beats_ks_total`, `rainbow_ks_equality_iff_L_eq_u`, `rainbow_full_amortization_iff_L_ge_u`, `rainbow_online_vs_ks_crossover`, `sequential_breakeven_requires_L_gt_n_sixth`, `sequential_breakeven_sufficient`.
6. **Exact `256`-Bit, `P-384`, and `P-521` Resource Wall Certificates (`26` theorems):** `secp256k1_s64_online_lower_bound`, `secp256k1_s64_offline_lower_bound`, `secp256k1_s64_total_work_loses_to_2_128`, `secp256k1_L_star_strictly_between_85_and_86`, `secp256k1_sequential_L_strictly_between_42_and_43`, `secp256k1_s64_storage_exceeds_2_exabytes`, `cold_ks_beats_rainbow_s64_at_L_2_64`.

---

## 6. Reproducibility & Artifacts

- **Seed Manifest:** `SEEDS.json` (immutable from Commit 1).
- **Zero-Dep Rust Crate:** `native/` (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release` `< 1.6 s`).
- **Clean-Tree Benchrec:** `benchmarks/records/20261226T0702Z-prime-ai-ggm-precomputation-rainbow-st2.json` (`wall_s = 0.741 s`, `commit_dirty: false`) and `benchmarks/20261225-prime-ai-ggm-precomputation-rainbow-st2/results.json`.
- **Otto Verification Ledger:** `otto_lab/ledger.jsonl` and `otto_lab/check_wave77b.py` (`otto audit --reverify` exit `0`).
- **Visuals:** `render_visuals.py` -> `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each).
