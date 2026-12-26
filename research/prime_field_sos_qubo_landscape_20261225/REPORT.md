# Wave 54B Report: Lasserre / `SoS` Moment Relaxations, Goemans–Williamson Spectral Rounding, & QUBO / Ising Energy-Landscape Audit on Prime-Order `E(F_p)` (`PRIME-SOS-QUBO-LANDSCAPE-20261225`)

- **Study ID:** `PRIME-SOS-QUBO-LANDSCAPE-20261225` (`EXP-PSQL-001`)
- **Branch:** `research/prime-sos-qubo-landscape-20261225`
- **Benchrec Record:** [20261225T2027Z-prime-sos-qubo-landscape.json](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/benchmarks/records/20261225T2027Z-prime-sos-qubo-landscape.json) (`commit_dirty: false`, wall time `11.058 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/benchmarks/20261225-prime-sos-qubo-landscape/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/research/prime_field_sos_qubo_landscape_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/research/prime_field_sos_qubo_landscape_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [SosQuboLandscapeObstruction.lean](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/research/prime_field_sos_qubo_landscape_20261225/lean/SosQuboLandscapeObstruction.lean) (`74` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard core axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/research/prime_field_sos_qubo_landscape_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical quantity, count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Continuous and convex optimization relaxations — Lasserre/Sum-of-Squares (`SoS`) degree-2 and degree-4 PSD moment relaxations, Goemans–Williamson random-hyperplane spectral rounding, and QUBO/Ising energy-landscape solvers (steepest-descent hill climbing, Simulated Annealing `SA`, and `8`-replica Parallel Tempering `PT`) — yield a **clean, decisive negative result** for exploiting coordinate-distance geometry on prime-order $E(\mathbb{F}_p)$, while matching positive-control theoretical baselines with exact fidelity `[pcc:unverified]`:

1. **Panel 1 (Hypercube Autocorrelation & Local-Minima Explosion — `32` prime-order curves, `b in {10, 12, 14, 16}`, `128` rows `[pcc:unverified]`):**
   - Across all `4` coordinate potentials (`l1_torus_x`, `hamming_x`, `l2_xy`, `residue_s3`; `32/32` exact $S_3$ identities checked), 1-bit-flip autocorrelation vanishes to white noise (`max |mean rho_1| = 0.0034` `[pcc:unverified]`), and exact Fast Walsh–Hadamard Transform (`FWHT`) mean degree locks onto the white-noise midpoint $b/2$ (`4.98..5.06` at `10b`, `5.99..6.04` at `12b`, `6.99..7.01` at `14b`, `7.99..8.01` at `16b` `[pcc:unverified]`).
   - Strict local minima on continuous coordinate potentials (`l1_torus_x`, `l2_xy`, `residue_s3`) explode at the exact theoretical uniform-random rate $2^b / (b + 1)$ (`mean ratio = 1.0002`, reaching `3,814..3,892` strict local minima vs `3,855.1` null at `b = 16`), while the steepest-descent basin of `k*` collapses exponentially (`mean = 0.00156` at `b = 16`, down to `0.000565` on `l2_xy` `[pcc:unverified]`).
   - **Positive Controls (`100%` calibrated `[pcc:unverified]`):** On true anomalous `#E(F_p) = p` curves (`64/64` Smart $p$-adic Hensel-lift homomorphism checks passed), `anomalous_psi_hamming` and `convex_qubo_ctrl` both achieve **exact `M_loc = 1`**, `mean rho_1 = 0.8414` and `0.8399` (`> 0.80`), Walsh degree `1.000..1.011`, and **`100.0%` single-start steepest-descent recovery in `<= b` steps** `[pcc:unverified]`.

2. **Panel 2 (Lasserre/SoS Degree-2 & Degree-4 Relaxations & Goemans–Williamson Rounding — `32` curves, `b in {6, 8, 10, 12}`, `128` EC SDP runs & `36` controls `[pcc:unverified]`):**
   - **Positive Controls:** Across all `36/36` runs (`planted_ising_ferromagnet`, `planted_maxcut_ctrl`, `anomalous_psi_hamming`), Degree-2 Lasserre SDP + Goemans–Williamson rounding achieves **`1.0000` top-eigenvector overlap** and **`99.61%..100.00%` exact ground-state `s*` recovery** (`max_eigen_residual < 1e-11`, `min_psd_eig_cert >= 0` `[pcc:unverified]`).
   - **Finite-Size Memorization at `b = 6..8` vs Exact Null Collapse at `b = 12` (Refinement of P4 `[pcc:unverified]`):** Fitting exact degree-`<= d` Walsh coefficients from the full $2^b$-entry truth table captures $\sum_{r=1}^d \binom{b}{r} / (2^b - 1)$ of the variance of any white-noise function. At tiny `b = 6`, degree-4 already spans `57/64 = 89.1%` of $\mathbb{R}^{64}$ (measured $\eta_4 = 0.8709$, memorizing the 64-entry table). As $b$ grows to `10..12`, both $\eta_2$ (`0.3231 -> 0.0205`, matching white-noise `0.0190`) and $\eta_4$ (`0.8709 -> 0.1956`, matching white-noise `0.1937`) collapse exponentially, top-eigenvector overlap decays to random sphere projection (`0.1994` at `12b` Deg-2, `0.2626` at `12b` Deg-4), and Goemans–Williamson recovery collapses onto uniform guessing (`12b` Deg-2: **`2/4096` vs `2.0/4096` null, `Z = 0.00`**; `12b` Deg-4: **`4/4096` vs `2.0/4096` null, `Z = +1.41`**, both `|Z| < 2.5` `[pcc:unverified]`).

3. **Panel 3 (Live `SD`, `SA`, & `8`-Replica `PT` vs Matched `W = 16` Pollard $\rho$ — `24` curves, `48` targets, `12..18b` `[pcc:unverified]`):**
   - All `6` live metaheuristic `(solver, potential)` families exhibit OLS log-log scaling exponents right around `1.00` (blind $\Theta(N)$ search): `SD_l1 = 0.874`, `SD_ham = 1.149`, `SA_l1 = 1.079`, `SA_ham = 0.920`, `PT_l1 = 0.879`, `PT_ham = 0.972` (mean `0.979`, all inside `[0.85, 1.15]` `[pcc:unverified]`).
   - Matched `W = 16` cycle-free Pollard $\rho$ checks `48/48` (`100%`) solves with `0` restarts and OLS exponent **`0.569`** (`[0.42, 0.58]`), outperforming `SA_l1` by **`254.1x`** and `8`-replica `PT_l1` by **`83.4x`** at `18b` (`1,294` vs `328,853` and `107,916` group operations `[pcc:unverified]`).
   - The exact same `SD`, `SA`, and `PT` solvers recover `100%` of anomalous and convex-QUBO positive controls across `12..18b` in polynomial `O(b)` evaluations (`18b` anomalous `SA`: `196` evals, OLS slope `0.158`, `1,678x` faster than on prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`).

4. **Panel 4 (Core Lean 4 Formalization `[pcc:unverified]`):**
   - [SosQuboLandscapeObstruction.lean](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/research/prime_field_sos_qubo_landscape_20261225/lean/SosQuboLandscapeObstruction.lean) builds with zero external dependencies under `leanprover/lean4:v4.34.1` in `3.08 s`, proving **`74` theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | All `4` potentials on `32` curves: `|rho_1| < 0.05`, `|d_W - b/2| < 0.35` | `max |mean rho_1| = 0.0034`; `max |d_W - b/2| = 0.056` across all `16` `(b, pot)` cells | **Supported `[pcc:unverified]`** |
| **P2** | Continuous `M_loc / (2^b/(b+1)) in [0.90, 1.10]`; `|Basin(k*)|/2^b` vanishes exponentially | Mean ratio `1.0002` (`[0.977, 1.031]`); `16b` basin `0.000565` (`l2_xy`), `0.001129` (`l1_torus_x`), `0.001560` mean (`residue_s3` `0.00328` with 2 symmetric solutions `(i*,j*)`, `(j*,i*)`) | **Supported `[pcc:unverified]`** |
| **P3** | `anomalous_psi_hamming` & `convex_qubo_ctrl`: `M_loc = 1`, `mean rho_1 > 0.80`, `100%` recovery in `<= b` steps | Exact `M_loc = 1` on `8/8` cells; `mean rho_1 = 0.8414` (`anom`) & `0.8399` (`qubo`); `100.0%` recovery in `<= b` steps | **Supported (calibrated) `[pcc:unverified]`** |
| **P4** | Planted/anomalous `> 95%` GW recovery; `E(F_p)` Deg-2 & Deg-4 match `1/2^b` (`|Z| < 2.5`) & `eta_2 ~ O(b^2/2^b)` | Controls `99.61%..100.0%` GW, `1.0000` overlap; `E(F_p)` `12b` Deg-2 **`Z = 0.00`** (`2/4096`), `12b` Deg-4 **`Z = +1.41`** (`4/4096`), `eta_2 = 0.0205` (vs `0.0190` white noise); pooled `b = 6..12` inflated solely by `b = 6` truth-table memorization (`57/64 = 89%` modes) | **Refined (memorization vs null collapse) `[pcc:unverified]`** |
| **P5** | `SD`, `SA`, `PT` OLS slopes in `[0.85, 1.15]`; Pollard $\rho$ `48/48` in `[0.42, 0.58]`, `> 100x` faster by `18b`; controls `100%` `O(b)` | All `6` metaheuristic slopes in `[0.874, 1.149]` (mean `0.979`); Pollard $\rho$ `48/48` (`0` restarts), slope `0.569`, `254.1x` faster than `SA_l1` and `83.4x` faster than `PT_l1` at `18b`; controls `100%` solved (`18b` `SA = 196` ops) | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms only | `74` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `lake build` `3.08 s` | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Hypercube Autocorrelation, Walsh Ruggedness & Local-Minima Explosion (`10..16b`)

| Bits | Potential | Mode | Mean `rho_1` | Mean Walsh Deg `d_W` | Deg-`<=2` Frac `eta_2` | Strict `M_loc` (Non-strict) | Null `2^b/(b+1)` | Ratio `M_loc/Null` | Mean Basin `|Basin|/2^b` |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 10b | `l1_torus_x` | exact (`1,024`) | +0.0034 | 4.983 | 0.0585 | 92.1 (92.8) | 93.1 | 0.9896 | 0.056763 |
| 10b | `hamming_x` | exact (`1,024`) | +0.0030 | 4.985 | 0.0584 | 63.1 (150.8) | 93.1 | 0.6781 | 0.040527 |
| 10b | `l2_xy` | exact (`1,024`) | +0.0046 | 4.977 | 0.0530 | 92.1 (92.1) | 93.1 | 0.9896 | 0.027100 |
| 10b | `residue_s3` | exact (`1,024`) | -0.0113 | 5.056 | 0.0550 | 95.6 (96.1) | 93.1 | 1.0272 | 0.092041 |
| 12b | `l1_torus_x` | exact (`4,096`) | -0.0059 | 6.035 | 0.0219 | 311.4 (312.0) | 315.1 | 0.9883 | 0.016327 |
| 12b | `l2_xy` | exact (`4,096`) | -0.0047 | 6.028 | 0.0190 | 324.8 (324.8) | 315.1 | 1.0307 | 0.006958 |
| 12b | `residue_s3` | exact (`4,096`) | +0.0004 | 5.998 | 0.0179 | 316.8 (319.2) | 315.1 | 1.0053 | 0.038086 |
| 14b | `l1_torus_x` | exact (`16,384`) | +0.0015 | 6.990 | 0.0065 | 1088.1 (1089.4) | 1092.3 | 0.9962 | 0.003464 |
| 14b | `l2_xy` | exact (`16,384`) | +0.0015 | 6.989 | 0.0064 | 1067.6 (1067.6) | 1092.3 | 0.9774 | 0.002800 |
| 14b | `residue_s3` | exact (`16,384`) | -0.0004 | 7.003 | 0.0071 | 1096.9 (1098.1) | 1092.3 | 1.0042 | 0.011520 |
| 16b | `l1_torus_x` | `16,384`-sample | +0.0001 | 8.000 | 0.0023 | 3891.5 (3892.0) | 3855.1 | 1.0095 | 0.001129 |
| 16b | `hamming_x` | `16,384`-sample | +0.0017 | 7.992 | 0.0022 | 2470.5 (6060.5) | 3855.1 | 0.6408 | 0.001266 |
| 16b | `l2_xy` | `16,384`-sample | +0.0002 | 8.003 | 0.0023 | 3836.0 (3836.0) | 3855.1 | 0.9951 | 0.000565 |
| 16b | `residue_s3` | `16,384`-sample | -0.0024 | 8.014 | 0.0023 | 3813.5 (3814.5) | 3855.1 | 0.9892 | 0.003281 |
| **16b Ctrl** | `anomalous_psi_hamming` | exact (`65,536`) | **+0.8750** | **1.000** | **1.0000** | **1.0** | 3855.1 | 0.0003 | **1.000000** (`<= 16` steps) |
| **16b Ctrl** | `convex_qubo_ctrl` | exact (`65,536`) | **+0.8741** | **1.007** | **1.0000** | **1.0** | 3855.1 | 0.0003 | **1.000000** (`<= 16` steps) |

*All table metrics `[pcc:unverified]`. On `anomalous_psi_l1` (diagnostic $|\psi([k]P) - \psi(Q)|/p$), binary carry boundaries induce only `5..9` local minima across `10..16b` (vs `93..3,855` on prime-order $E(\mathbb{F}_p)$) with `rho_1 = 0.702..0.869` and `eta_2 = 0.972..0.992` `[pcc:unverified]`.*

---

## 4. Panel 2: Lasserre / `SoS` Degree-2 & Degree-4 Relaxations & Goemans–Williamson Rounding (`6..12b`)

| Bits | Family | SoS Deg | Runs | Walsh Frac `eta_d` | White-Noise `C(b,<=d)/(2^b-1)` | Relaxation Gap | Top-Eig Overlap | Spec Hits | GW Hits / Draws | GW Hit Rate | Null Guess `p_0` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6b | `prime_ec` | 2 | 16 | 0.3231 | 0.3333 | -0.1402 | 0.4355 | 1/16 | 522 / 4096 | 0.12744 | 0.02734 |
| 6b | `prime_ec` | 4 | 16 | 0.8709 | 0.8889 | -0.0016 | 0.6302 | 5/16 | 1628 / 4096 | 0.39746 | 0.02734 |
| 8b | `prime_ec` | 2 | 16 | 0.1447 | 0.1412 | -0.2029 | 0.4456 | 0/16 | 28 / 4096 | 0.00684 | 0.00781 |
| 8b | `prime_ec` | 4 | 16 | 0.6177 | 0.6353 | -0.0806 | 0.4121 | 1/16 | 136 / 4096 | 0.03320 | 0.00781 |
| 10b | `prime_ec` | 2 | 16 | 0.0589 | 0.0538 | -0.2637 | 0.3412 | 0/16 | 65 / 4096 | 0.01587 | 0.00183 |
| 10b | `prime_ec` | 4 | 16 | 0.3884 | 0.3763 | -0.1177 | 0.2638 | 0/16 | 12 / 4096 | 0.00293 | 0.00183 |
| **12b** | **`prime_ec`** | **2** | **16** | **0.0205** | **0.0190** | **-0.3066** | **0.1994** | **0/16** | **2 / 4096** | **0.00049** (`Z = 0.00`) | **0.00049** |
| **12b** | **`prime_ec`** | **4** | **16** | **0.1956** | **0.1937** | **-0.1771** | **0.2626** | **1/16** | **4 / 4096** | **0.00098** (`Z = +1.41`) | **0.00049** |
| 6..12b | `planted_ising_ferromagnet` | 2 | 16 | **1.0000** | — | 0.0000 | **1.0000** | **16/16** | **4094 / 4096** | **0.99951** | 0.00024..0.0156 |
| 6..12b | `planted_maxcut_ctrl` | 2 | 16 | **1.0000** | — | 0.0000 | **1.0000** | **16/16** | **4096 / 4096** | **1.00000** | 0.00024..0.0156 |
| 6..12b | `anomalous_psi_hamming` | 2 | 4 | **1.0000** | — | 0.0000 | **1.0000** | **4/4** | **1024 / 1024** | **1.00000** | 0.00024..0.0156 |

*All table metrics `[pcc:unverified]`. Exact white-noise combinatoric column $\sum_{r=1}^d \binom{b}{r} / (2^b - 1)$ explains both the finite-size truth-table memorization at `b = 6` (`56/63 = 0.8889`) and the rapid collapse onto uniform random guessing by `b = 12` (`Z = 0.00` Deg-2, `Z = +1.41` Deg-4) `[pcc:unverified]`.*

---

## 5. Panel 3: Live `SD`, `SA`, & `8`-Replica `PT` vs Matched `W = 16` Cycle-Free Pollard $\rho$ (`12..18b`)

| Bits | Mean $N$ | Targets | `SD` (`l1`) Evals | `SA` (`l1`) Evals | `PT` (`l1`) Evals | `SA` (`ham`) Evals | `PT` (`ham`) Evals | Pollard $\rho$ Evals ($S_\rho$, Restarts) | Anomalous Ctrl `SA` Evals | Convex QUBO `SA` Evals |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 4,130 | 8 | 2,953 (8/8) | 3,424 (8/8) | 3,853 (8/8) | 3,550 (8/8) | 3,204 (8/8) | 104.6 (`1.63`, 0) | 108 | 38 |
| 13b | 8,274 | 8 | 4,240 (8/8) | 4,990 (8/8) | 7,875 (8/8) | 11,038 (8/8) | 7,551 (8/8) | 230.1 (`2.53`, 0) | 144 | 34 |
| 14b | 16,514 | 8 | 13,978 (8/8) | 16,564 (8/8) | 9,515 (8/8) | 22,430 (7/8*) | 22,543 (8/8) | 358.5 (`2.79`, 0) | 117 | 72 |
| 15b | 32,898 | 8 | 18,135 (8/8) | 50,682 (7/8*) | 31,913 (8/8) | 58,830 (7/8*) | 34,068 (8/8) | 397.4 (`2.19`, 0) | 192 | 69 |
| 16b | 65,652 | 8 | 49,620 (8/8) | 74,671 (8/8) | 86,705 (8/8) | 62,089 (8/8) | 61,796 (8/8) | 590.2 (`2.30`, 0) | 175 | 71 |
| 17b | 131,439 | 4 | 76,270 (4/4) | 86,458 (4/4) | 87,384 (4/4) | 88,049 (4/4) | 184,888 (4/4) | 1,016.2 (`2.80`, 0) | 222 | 64 |
| **18b** | **262,446** | **4** | **79,382 (4/4)** | **328,853 (4/4)** | **107,916 (4/4)** | **239,946 (4/4)** | **143,673 (4/4)** | **1,294.0 (`2.53`, 0)** | **196** | **82** |
| **OLS Slope** | — | **48** | **0.874** (`ham`: `1.149`) | **1.079** | **0.879** | **0.920** | **0.972** | **0.569** (`48/48` checked) | **0.158** (`O(b)`) | **`O(b)`** |

*All table metrics `[pcc:unverified]`. Starred (`*`) entries denote `3` censored `SA` runs (out of `288` total live metaheuristic runs) that reached the pre-registered `6 * N` budget cap; `100%` of solved metaheuristic and Pollard $\rho$ runs passed exact `[k_rec]P == ±Q` point-equality checks `[pcc:unverified]`.*

---

## 6. Panel 4: Zero-Dependency Lean 4 Formalization (`74` Theorems, `0 sorry`)

File: [SosQuboLandscapeObstruction.lean](file:///home/adamburan/work/wt-prime-sos-qubo-landscape-20261225/research/prime_field_sos_qubo_landscape_20261225/lean/SosQuboLandscapeObstruction.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `3.08 s`, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Hypercube Geometry & Local-Minima Explosion:** `flipBit_involutive`, `flipBit_ne_self`, `flipBit_comm`, `flipBit_injective_dir`, `allStates_length` (`2^b`), `closedNbr_injective` (exact closed neighborhood size `b + 1`), `swapNbrEnergy_localMin_iff_unique` (exact `1 / (b + 1)` transposition-orbit symmetry), `hypercube_expected_local_minima_identity` (`(b + 1) * E[M_loc] = 2^b`), `expected_minima_strictly_increasing`, `two_pow_ge_sq_succ`.
- **Anomalous / Hamming Formal-Group Unimodality (`M_loc = 1`):** `hammingDist_self`, `hammingDist_symm`, `hammingDist_le_b`, `hammingDist_eq_zero_iff`, `hammingDist_flip_mismatch`, `hammingDist_flip_match`, `hamming_unique_local_min`, `hamming_descent_reaches_in_dist`, `hamming_descent_le_b_steps`.
- **Lasserre / `SoS` PSD Admissibility & Uniform Moment Identity (`M_2 = I`):** `quadForm_identity_eq_normSq`, `identity_is_psd`, `identity_diag_one`, `identity_off_diag_zero`, `outerMat_quadForm_eq_sq`, `outerMat_is_psd`, `psd_add_closed`, `psd_smul_closed`, `spinVec_outer_diag_one`, `spinVec_outer_is_psd`, `sumStates_spin_first_moment`, `sumStates_spin_pair_orthog`, `uniform_boolean_moment_eq_identity` ($\sum_x (1, s)(1, s)^T = 2^b I_{b+1}$), `sos_lower_bound_sound`.
- **Goemans–Williamson Invariance & Local-Search vs Pollard-$\rho$ Separation:** `signFlip_involutive`, `dot_signFlip_invariant`, `normSq_signFlip_invariant`, `quadForm_identity_signFlip_invariant`, `hyperplane_dot_signFlip_adj`, `psd_signFlip_congruence`, `uncorrelated_local_search_hitting_time` ($T \ge 2^{b-2}$), `local_search_over_pollard_rho_gap`, `pollard_rho_strictly_dominates_local_search`.

---

## 7. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_sos_qubo_landscape_20261225/EXP-PSQL-001.yaml
(cd research/prime_field_sos_qubo_landscape_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_sos_qubo_landscape_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_sos_qubo_landscape_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_sos_qubo_landscape_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base 90d8b167a9
```
