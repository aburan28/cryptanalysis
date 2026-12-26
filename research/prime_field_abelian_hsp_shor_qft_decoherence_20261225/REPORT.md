# Wave 88C Report: Abelian HSP, Exact Shor `QFT_{N x N}` Interference, Phase Decoherence Collapse, & Classical Statevector `Omega(N^2)` vs Pollard-Rho `Omega(sqrt(N))` Wall on Prime-Field `E(F_p)` (`PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225`)

- **Study ID:** `PRIME-ABELIAN-HSP-SHOR-QFT-DECOHERENCE-VS-CLASSICAL-20261225` (`EXP-PQHS-001`)
- **Branch:** `research/prime-abelian-hsp-shor-qft-decoherence-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1113Z-prime-abelian-hsp-shor-qft-decoherence.json` (`commit_dirty: false`, `wall_s: 3.895 s`, raw `benchmarks/20261225-prime-abelian-hsp-shor-qft-decoherence/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `7/7` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/AbelianHspShorQftDecoherence.lean`, `leanprover/lean4:v4.34.1`, `144` public theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 88C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed quantum positive controls alongside a sharp classical-vs-quantum obstruction on prime-order `E(F_p)` ECDLP `[pcc:unverified]`.**

1. **Positive Control A — Exact `QFT_{N x N}` Constructive Interference (`16` Curves, `N in [17, 127]`):** On **`16/16`** (`100.0%`) genuine non-anomalous prime-order $E(\mathbb{F}_p)$ curves (`858/858` live-EC coset points verified `[a]G + [b]Q == [r]G` without peeking at $k$), exact statevector `QFT_{N x N}` achieves exact unitarity (`max err = 8.88e-16`), **`100.0%`** dual-line concentration on $v \equiv k u \pmod N$ (`max err = 8.88e-16`, `max` off-line probability **`1.31e-33`** `< 1e-12`), and **`16/16`** exact `1`-shot `[k_rec]G == Q` recovery with exact success probability `(N - 1)/N` (`0.9412` at $N = 17$ to `0.9921` at $N = 127$) `[pcc:unverified]`.
2. **Positive Control B — Power-of-2 `QFT_{2^m}` + Continued-Fraction Recovery (`16` Curves):** Both exact 2D radix-2 `QFT_{2^m x 2^m}` ($M_{2D} \ge 4N$, **`16/16`** verified, single-shot recovery `0.8709..0.9347`, mean **`0.9018`**) and 1D radix-2 `QFT_{2^m}` ($M_{1D} > 2N^2$) with pure Legendre continued-fraction convergent extraction (**`16/16`** verified, single-shot rate `0.8171..0.9972`, mean **`0.9208`**) exceed `80.0%` on every curve and satisfy the exact Dirichlet-kernel bounds (`min` nearest-bin `0.4252 >= 4/pi^2 = 0.4053`, `min` two-bin `0.8108 >= 8/pi^2 = 0.8106`) `[pcc:unverified]`.
3. **Core Classical Obstruction (Phase Decoherence, Sub-Sampled `K`-Query Classical QFT, & `Omega(N^2)` Wall):**
   - **Dephasing Collapse (`96/96`):** Under $\rho_\gamma = (1-\gamma)|C_r\rangle\langle C_r| + \gamma\frac{1}{N} I_{C_r}$, numerical $P_{\text{dual}}(\gamma)$ matches $(1-\gamma)+\gamma/N$ to **`9.99e-16`** (and explicit $N\times N$ density-matrix trace parity to **`6.52e-16`**), collapsing strictly from `1.000000` at $\gamma = 0$ to uniform `1/N` at classical $\gamma = 1$ (mean `0.02566`, **`0.007874`** at $N = 127$) `[pcc:unverified]`.
   - **Collision-Free `K`-Query Classical QFT Collapse (`28` Cold `12b..18b` Curves):** Across $K \in \{32, 64, 128, 256\}$ (`28,672` positive + `28,672` negative frequency probes per $K$), classical empirical QFT scoring yields **`0/28`** blind key recoveries across all $K$, phase-weighted **`AUC in [0.4972, 0.5029]`**, and Miller–Madow **`MI_bc <= 4.53e-5` bits** (`0.000000` bits at $K = 256$) `[pcc:unverified]`.
   - **Classical Statevector Wall vs Pollard Rho:** Exact statevector `QFT_{N x N}` scales with OLS slope **`2.0000`** (amplitudes $N^2$), **`3.0000`** (direct coset phase ops $N^3$), **`2.2665`** (2D FFT equiv ops), and **`2.7166 [2.634, 2.799]`** (wall time), losing to $W = 16$ negation-map Pollard rho (`64/64` small + `112/112` cold verified, cold `ops30` OLS **`0.5607 [0.448, 0.673]`**, `O(1)` RAM **`784 B`**) by **`143,746x`** in steps (**`2,085x`** in `ops30`) already at $N = 127$, and by **`2^{394.2}x`** at `256b` (`2^{522}` classical 2D FFT ops vs `2^{127.8}` rho EC ops vs `2^{36.9}` Roetteler Toffoli gates on `2,330` logical qubits) `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Core Lean 4):** `lean/AbelianHspShorQftDecoherence.lean` proves **`144`** public theorems (`0 sorry`, `3.67 s` build, standard axioms only) certifying HSP coset phase factorization, dual-line constructive interference & unique key recovery, cyclotomic off-line cancellation, decoherence collapse `1 -> 1/N`, continued-fraction denominator uniqueness, and `Nat` statevector-vs-birthday separation ($N < N^4$ and $2s < N^2$) `[pcc:unverified]`.

---

## 2. Panels 1 & 2 — Quantum Positive Controls (`16` Prime-Order Curves, `N in [17, 127]`)

All `16` curves have distinct prime field modulus $p \ne N$, verified prime order $N = \#E(\mathbb{F}_p)$, and `100.0%` verified live-EC coset points `[a]G + [b]Q == [r]G` (`858/858`). Representative rows across the `5b..7b` span (`[pcc:unverified]`):

| `N` | `p` | `k` | Sampled `(u, v)` | Max Off-Line `P` | Exact `P_rec` `(N-1)/N` | `M_{2D}` | 2D `QFT` `P_rec` | `M_{1D}` | 1D CF `P_rec` | `sim_ops` (`N^3`) | Rho Steps | `sim / rho` `[pcc:unverified]` |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `17` | `19` | `6` | `(5, 13)` | `1.31e-33` | `0.9412` | `128` | `0.8908` | `1,024` | `0.9240` | `4,913` | `7.0` | `701.9x` |
| `23` | `19` | `7` | `(22, 16)` | `2.56e-34` | `0.9565` | `128` | `0.8894` | `2,048` | `0.9458` | `12,167` | `6.0` | `2,027.8x` |
| `37` | `41` | `29` | `(12, 15)` | `4.09e-34` | `0.9730` | `256` | `0.9143` | `4,096` | `0.9142` | `50,653` | `8.0` | `6,331.6x` |
| `53` | `47` | `34` | `(20, 44)` | `5.19e-34` | `0.9811` | `256` | `0.8956` | `8,192` | `0.9511` | `148,877` | `8.5` | `17,514.9x` |
| `67` | `71` | `38` | `(47, 44)` | `5.45e-34` | `0.9851` | `512` | `0.9347` | `16,384` | `0.9232` | `300,763` | `10.5` | `28,644.1x` |
| `89` | `83` | `73` | `(65, 28)` | `2.89e-34` | `0.9888` | `512` | `0.9224` | `16,384` | `0.8171` | `704,969` | `11.0` | `64,088.1x` |
| `101` | `103` | `79` | `(83, 93)` | `2.88e-34` | `0.9901` | `512` | `0.9123` | `32,768` | `0.9214` | `1,030,301` | `21.0` | `49,062.0x` |
| `127` | `131` | `67` | `(98, 89)` | `3.88e-34` | `0.9921` | `512` | `0.8946` | `32,768` | `0.9961` | `2,048,383` | `14.2` | **`143,746.2x`** |

- **Exactness:** Across all `16/16` curves, `max |sum P - 1| = 8.88e-16`, `max |P_dual - 1| = 8.88e-16`, `max P_offline = 1.31e-33`, and `16/16` sampled peaks recover `k = v * u^{-1} mod N` with `[k_rec]G == Q` in `1` quantum query `[pcc:unverified]`.
- **Power-of-2 Spectral Leakage Control:** Even when $N \nmid 2^m$, the Dirichlet kernel retains `>= 4/pi^2 = 0.4053` probability on the single nearest bin (`min` observed `0.4252`) and `>= 8/pi^2 = 0.8106` on the two bracketing bins (`min` observed `0.8108`), allowing pure Legendre continued-fraction convergents to recover `k` on `16/16` curves with single-shot probability `0.8171..0.9972` (mean `0.9208`) `[pcc:unverified]`.

---

## 3. Panel 3 — Core Classical-vs-Quantum Obstruction Audit

### 3.1 Panel 3A: Continuous Phase Decoherence Collapse (`96` Evaluations)

Under partial dephasing $\rho_\gamma = (1-\gamma)|C_r\rangle\langle C_r| + \gamma\frac{1}{N} I_{C_r}$, destroying off-diagonal phase coherences between distinct coset points $(a_x, b_x) \ne (a_y, b_y)$ collapses $P_{\text{dual}}(\gamma)$ linearly from `1.0000` to `1/N` (`max |num - exact| = 9.99e-16`, explicit $N \times N$ density-matrix trace cross-check `max err = 6.52e-16`) `[pcc:unverified]`:

| Dephasing `gamma` | `16`-Curve Mean `P_dual` (Num) | Exact `(1 - gamma) + gamma * mean(1/N)` | `N = 17` `P_dual` | `N = 127` `P_dual` | Max Abs Error `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|
| `0.0` (Pure Quantum) | **`1.000000`** | `1.000000` | `1.000000` | `1.000000` | `8.88e-16` |
| `0.2` | `0.805132` | `0.805132` | `0.811765` | `0.801575` | `9.99e-16` |
| `0.4` | `0.610263` | `0.610263` | `0.623529` | `0.603150` | `7.77e-16` |
| `0.6` | `0.415395` | `0.415395` | `0.435294` | `0.404724` | `3.89e-16` |
| `0.8` | `0.220526` | `0.220526` | `0.247059` | `0.206299` | `1.94e-16` |
| `1.0` (Pure Classical) | **`0.025658`** | `0.025658` | `0.058824` (`1/17`) | **`0.007874`** (`1/127`) | `3.64e-17` |

### 3.2 Panel 3B: Sub-Sampled `K`-Query Collision-Free Classical QFT Probe (`28` Cold `12b..18b` Curves)

When classical queries $(a_j, b_j, f(a_j, b_j))$ have no birthday collision, every query lands in a distinct coset $C_{r_j}$ with independent shift $r_j$. In the phase factorization $u a_j + v b_j \equiv u r_j + b_j (v - k u) \pmod N$, the term $u r_j$ does not factor out even on the dual line $v \equiv k u \pmod N$, scrambling all phases uniformly (`28,672` on-line vs `28,672` off-line frequency pairs per $K$) `[pcc:unverified]`:

| Queries `K` | Phase-Weighted `AUC` | Phase-Weighted `MI_bc` (bits) | Unweighted `AUC` | Mean On-Line Power | Mean Off-Line Power | Blind Recoveries `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `32` | `0.4972` | `4.53e-5` | `0.5008` | `0.03119` | `0.03126` | **`0 / 28`** |
| `64` | `0.5020` | `0.00e+0` | `0.4957` | `0.01555` | `0.01543` | **`0 / 28`** |
| `128` | `0.5029` | `0.00e+0` | `0.4963` | `0.00784` | `0.00779` | **`0 / 28`** |
| `256` | **`0.5010`** | **`0.00e+0`** | `0.4920` | `0.00390` | `0.00389` | **`0 / 28`** |

### 3.3 Panel 3C & Panel 4: Live OLS Scaling & Cryptographic `256b` Resource Wall

- **Live OLS Scaling Fits (`[pcc:unverified]`):**
  - `statevector_amplitudes` ($N^2$, `16` curves `5b..7b`): slope **`2.0000 [2.000, 2.000]`**, $R^2 = 1.0000$ `[pcc:unverified]`.
  - `classical_sim_qft_2d_ops` ($N^3$, `16` curves `5b..7b`): slope **`3.0000 [3.000, 3.000]`**, $R^2 = 1.0000$ `[pcc:unverified]`.
  - `classical_sim_fft_2d_ops` ($2 N^2 \log_2 N$, `16` curves): slope **`2.2665 [2.254, 2.279]`**, $R^2 = 0.9999$ `[pcc:unverified]`.
  - `classical_sim_wall_ms` (`16` curves, median of `3` runs): slope **`2.7166 [2.634, 2.799]`**, $R^2 = 0.9972$ `[pcc:unverified]`.
  - `pollard_rho_w16_neg` (`28` cold curves `12b..18b`, **`112/112`** verified `[k_rec]G == Q`, `O(1)` RAM **`784 B`**): `ops30` slope **`0.5607 [0.448, 0.673]`** (`0.500` inside 95% CI, $R^2 = 0.8020$), `steps` slope **`0.5825 [0.469, 0.696]`**, `wall_ms` slope **`0.5902 [0.484, 0.697]`**; on small curves (`64/64` verified), `pollard_rho_w16_neg` beats `classical_sim_qft_2d_ops` by `702x` at $N = 17$ up to **`143,746x`** in steps (**`2,085x`** in `ops30`) at $N = 127$ `[pcc:unverified]`.
- **Exact Quantum vs Classical Cryptographic Resource Table (`12b..256b`, `[pcc:unverified]`):**

| Curve Bits `n` | Roetteler Qubits | Haener Qubits | Roetteler Toffolis ($\log_2$) | Haener Toffolis ($\log_2$) | Classical Rho EC Ops ($\log_2$) | Classical `QFT` Amps ($\log_2$) | Classical `2D FFT` Ops ($\log_2$) | Classical `QFT / Rho` Penalty ($\log_2$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `126` | `132` | `23.23` | `20.38` | `5.83` | `24.0` | `29.58` | `+23.76` |
| `18` | `182` | `186` | `25.05` | `22.35` | `8.83` | `36.0` | `42.17` | `+33.34` |
| `32` | `308` | `306` | `27.63` | `25.10` | `15.83` | `64.0` | `71.00` | `+55.17` |
| `64` | `598` | `573` | `30.73` | `28.37` | `31.83` | `128.0` | `136.00` | `+104.17` |
| `128` | `1,176` | `1,095` | `33.82` | `31.59` | `63.83` | `256.0` | `265.00` | `+201.17` |
| `192` | `1,754` | `1,613` | `35.63` | `33.46` | `95.83` | `384.0` | `393.58` | `+297.76` |
| `224` | `2,042` | `1,871` | `36.31` | `34.17` | `111.83` | `448.0` | `457.81` | `+345.98` |
| **`256`** | **`2,330`** | **`2,129`** | **`36.91`** | **`34.78`** | **`127.83`** | **`512.0`** | **`522.00`** | **`+394.17`** |

---

## 4. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`144` Theorems, `0 sorry`)

File: `lean/AbelianHspShorQftDecoherence.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `3.67 s` build, `0` warnings, `0 sorry`, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

- **Section 1 (Hidden Subgroup & Cosets, `20` theorems):** `hidden_subgroup_add_closed`, `hidden_subgroup_neg_closed`, `hidden_subgroup_smul_closed`, `coset_param_in_coset`, `coset_a_unique_canonical`, `coset_disjoint_canonical_r`, `coset_list_length`, `coset_collision_recovers_slope_relation`.
- **Section 2 (HSP Phase Factorization, `18` theorems):** `int_phase_factorization_exact` ($u a + v b = u r + b(v - k u) + u q N$), `coset_phase_factorization_mod`, `dual_line_phase_collapse` ($(u a + v b) \bmod N = (u r) \bmod N$), `coset_consecutive_phase_step`, `distinct_cosets_scramble_dual_phase` (explaining Panel 3B!).
- **Section 3 (Constructive Recovery & Bezout Inverse, `17` theorems):** `dual_line_single_shot_key_recovery`, `dual_line_recovery_unique`, `dual_line_nontrivial_count`, `extGcd_bezout`, `prime_order_nontrivial_dual_recovers_k`, `dual_line_all_u_sum_unitarity`.
- **Section 4 (Cyclotomic Integral Domain & Off-Line Cancellation, `24` theorems):** `geom_sum_mul`, `root_of_unity_offline_sum_eq_zero` ($\sum_{b=0}^{N-1}\omega^{b d} = 0$ for $0 < d < N$), `qft_offline_amplitude_vanishes`, `qft_online_amplitude_eq_nsmul`, `fourier_character_orthogonality`.
- **Section 5 (Phase Decoherence Collapse, `21` theorems):** `incoherent_unit_modulus_sum`, `decoherence_gamma_zero_eq_one`, `decoherence_gamma_one_ratio_exact`, `decoherence_strictly_decreasing`, `decoherence_strict_collapse_N_ge_2`, `quantum_vs_classical_recovery_factor_N`, `decoherence_zero_offline_leakage_iff`.
- **Sections 6–8 (Classical `Omega(N^2)` Wall, CF Uniqueness, & Master Theorem, `44` theorems):** `statevector_beats_sqrt_nat` ($N < N^4$), `statevector_strictly_gt_twice_sqrt` ($2 s < N^2$), `statevector_ge_fourth_power_of_rho` ($s^4 \le N^2$), `shor_cf_unique_of_bounded_den`, `shor_nearest_bin_satisfies_cf_bound`, `crypto_256b_statevector_eq_rho_pow4`, `rho_exp_gt_quantum_cube_from_h16`, and `wave88c_master_obstruction_summary`.

---

## 5. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `16/16` exact `QFT_{N x N}` unitarity `< 1e-10`, dual-line `< 1e-10`, off-line `< 1e-12`, `1`-shot `(N-1)/N` | `16/16` verified (`858/858` coset pts), unitarity/dual err `8.88e-16`, max off-line `1.31e-33`, `16/16` `1`-shot recovery | **Confirmed** `[pcc:unverified]` |
| **P2** | `16/16` power-of-2 `QFT` + Legendre CF `[k_rec]G == Q`, single-shot `> 80%`, Dirichlet `4/pi^2` & `8/pi^2` | `16/16` 2D (`0.871..0.935`) + `16/16` 1D CF (`0.817..0.997`, mean `0.921`), nearest `>= 0.4252`, two-bin `>= 0.8108` | **Confirmed** `[pcc:unverified]` |
| **P3** | `96/96` dephasing sweep matches `(1-gamma) + gamma/N` to `< 1e-12`; `1.000 -> 1/N` | `96/96` match to `9.99e-16` (trace parity `6.52e-16`); `1.0000 -> 0.0257` mean (`0.00787` at `N = 127`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `28` cold `12b..18b` curves, `0/28` recoveries, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits | `0/28` across all `K`, phase-weighted `AUC in [0.4972, 0.5029]`, `MI_bc max = 4.53e-5` bits (`0.0` at `K=256`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Classical QFT OLS `2.0`/`3.0` loses `100x..100,000x+` to rho; `64/64` + `112/112` rho verified, `O(1)` RAM `< 2 KiB` | QFT OLS `2.000` amps / `3.000` ops / `2.717` wall (`143,746x` steps at `N=127`); `176/176` rho verified, cold `ops30` OLS `0.5607 [0.448, 0.673]`, `784 B` RAM | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build, standard axioms | `144` public theorems, `0 sorry`, `3.67 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 6. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PQHS-001.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/AbelianHspShorQftDecoherence.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1113Z-prime-abelian-hsp-shor-qft-decoherence.json`, `benchmarks/20261225-prime-abelian-hsp-shor-qft-decoherence/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave88c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
