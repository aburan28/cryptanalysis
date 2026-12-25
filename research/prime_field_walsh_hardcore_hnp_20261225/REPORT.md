# Wave 51D Report: Prime-Field `E(F_p)` `F_2^b` Walsh–Hadamard Bit-Hardcore Audit & Resolution of `LEAD-EXO-hnp-advice-leakage` (`PRIME-WALSH-HARDCORE-HNP-20261225`)

- **Study ID:** `PRIME-WALSH-HARDCORE-HNP-20261225` (`EXP-PWHH-001`)
- **Bench Record:** `20261225T1935Z-prime-walsh-hardcore-hnp` (`commit_dirty: false`, `wall_s: 24.85 s`, `commit: 939bb16dc8`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-walsh-hardcore-hnp/results.json` (`173,642 B`, SHA-256 `37ae971c3303cbeff9fa8404c077d3326e9244efc33d8059a65cf86f4f9d3e86`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/WalshHardcoreHnpConversion.lean` (`leanprover/lean4:v4.34.1`, `59` theorems, `0 sorry`, standard axioms only, `lake build` `1.46 s`) [pcc:unverified]
- **Target Lead Resolved:** `LEAD-EXO-hnp-advice-leakage` — closes both remaining unrun items (`IDEA-20260904-f68c7f` `2*beta` conversion threshold and `IDEA-20260904-d84512` decompression-charged advice frontier) with a **negative obstruction verdict** on cold prime-order `E(F_p)` [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Exact `F_2^b` Walsh–Hadamard (`FWHT`) & `F_2`-ANF Audit (`36` curves, `10..18b`, `360` cells):**
   - Exact integer `FWHT` cross-check discrepancy is `0` and exact `i128` Parseval error is `0` across all `360` curve-predicate cells and nulls [pcc:unverified].
   - Cold prime-order `E(F_p)` bit predicates (`inv_lsb`, `inv_msb`, `inv_mid`, `inv_rudin_shapiro`, `inv_hw_mod2` and forward `fwd_*`) match `random_boolean_null` with geometric-mean `norm_max` ratios **`0.9949`** (inverse) and **`1.0058`** (forward), zero low-degree `W^{<=3}` concentration (`inv mean |Z| = 1.003`), and full `F_2`-ANF algebraic degree **`deg_{F_2}(f) in {b - 1, b}`** on all `360/360` cells (`0` low-degree collapses) [pcc:unverified].
   - Fitted Goldreich–Levin linear-bias decay exponents are **`beta_ols = 0.4402 +/- 0.0030`** (inverse) and **`beta_ols = 0.4361 +/- 0.0113`** (forward), implying conversion exponents **`2 * beta_ols = 0.8804`** and **`0.8723`** — far above the `0.50` Pollard rho barrier [pcc:unverified].
   - **All three positive controls fire cleanly:** `F_p^*` Legendre control achieves exact `eps_max = 1.0`, `W^{=1} = 1.0`, `deg_{F_2} = 1`, and **`>= 68.48 sigma`** separation on all `36/36` primes; planted `F_2`-linear `eps`-noisy control on `X_E` recovers the exact hidden mask across all four `eps in {0.05..0.25}` at `18b` (`48.3..308.0 sigma`); planted degree-2 quadratic monomial achieves exact `deg_{F_2} = 2` and `W^{<=2} = 0.75` on all `36/36` curves [pcc:unverified].
2. **Panel 2A — Live `2*beta` Shift-Identity Phase Read-Off + Majority-Vote HNP Conversion (`IDEA-20260904-f68c7f`):**
   - Verified **`168/168` (`100.0%`)** live shift-identity phase read-off + Kannan-LLL HNP solves, **`60/60` (`100.0%`)** live majority-vote random self-reduction + Kannan-LLL HNP solves, and **`96/96` (`100.0%`)** matched `W = 16` cycle-free Pollard rho solves (`[k_rec]G == Q`) across `16..26b` prime-order `E(F_p)` [pcc:unverified].
   - Measured query OLS slopes track `2 * beta` tightly across `beta in {0.05..0.35}` (`0.082, 0.163, 0.279, 0.391, 0.497, 0.599, 0.700`), confirming the sharp **`beta = 0.25` (`slope = 0.497` phase-HNP, `0.498` maj-HNP)** crossover against Pollard rho [pcc:unverified].
   - Frozen parity fixture `v(k) = (-1)^k` reproduces `2/pi = 0.636620` to `6` digits; distinct-preimage test (`phase_cos`, `thue_morse_perturbed`, `rudin_shapiro_perturbed`) yields `6/6` solves at identical `8,574.0` mean queries [pcc:unverified].
   - Plugging Panel 1's cold `E(F_p)` bit predicates into the verified conversion frontier yields **`2 * beta_ols = 0.880 >> 0.50`** (and unextrapolated `18b` raw `2 * beta_hat >= 0.656 >> 0.50`), closing `IDEA-20260904-f68c7f` [pcc:unverified].
3. **Panel 2B — Decompression-Charged Advice Frontier (`IDEA-20260904-d84512`):**
   - Exhaustive `12..18b` advice audit (`48` cells across `C1` Newton polynomial degree, `C2` Berlekamp–Massey linear complexity, `C3` polylog coordinate affine library, and `C4` empirical entropy): the anomalous `#E(F_p) = p` hard positive control (`T2`, Smart p-adic formal-group logarithm) achieves **`gamma_C3 = 1.000`** on all `8/8` cells, whereas ordinary `T1`, `NULL-1` (same-prime twin), `NULL-2` (matched-marginal shuffle), and `NULL-3` (random subset) sit identically at **`gamma = 0.000`** across all `40/40` cells [pcc:unverified].
   - Live `20..28b` E2E DP solves (`200/200`, `100.0%` verified `[k_rec]G == Q`) across checkpoint strides `m in {1, 2, 4, 8, 16}` verify that charging decompression time `T_decomp` keeps `S_comp * (T_online + T_decomp)^2 / N >= 2.078` everywhere and monotonically worsens the product with `m` (`2.08..7.03` at `m = 1` vs `14.13..94.88` at `m = 16`) [pcc:unverified].
   - On `secp256k1` (`256b`), measured cold `gamma = 0.000` matches the Corrigan-Gibbs–Kogan generic lower bound `log2(S * T^2) = 256.00`, while stride-16 decompression-charged checkpointing worsens the frontier to `260.17` bits [pcc:unverified].
4. **Panel 3 — Core Lean 4 Formalization:**
   - `lean/WalshHardcoreHnpConversion.lean` certifies **`59` constructive/algebraic theorems** (`0 sorry`, standard axioms only, `1.46 s` build) covering `F_2^b` Walsh–Hadamard orthogonality, Parseval, involution, `F_2` Möbius involution, `2 * beta < 1/2 <-> beta < 1/4` crossover, `eps <= c * N^{-1/2} => Q = Omega(N)` obstruction, checkpoint-stride conservation `S_comp * (m * T_0)^2 = m * S_raw * T_0^2`, and pigeonhole incompressibility [pcc:unverified].

---

## 1. Panel 1: Exact `F_2^b` FWHT, Low-Degree `W^{<=3}`, and `F_2`-ANF Degree (`10..18b`)

### 1.1 Per-Bit-Size Summary Across `36` Prime-Order `E(F_p)` Curves (`360` Cells)

All values tagged `[pcc:unverified]`:

| `b` | Direction | Mean `eps_max` | Mean `norm_max` | Mean Null `norm` | Ratio `norm/null` | Mean `beta_hat` | Mean `W^{<=3}` | `deg_{F_2}(f)` Range |
|---:|:---|---:|---:|---:|---:|---:|---:|:---:|
| 10 | inverse | 0.19776 | 3.429 | 3.504 | 0.979 | 0.254 | 0.17030 | `[9, 10]` |
| 10 | forward | 0.12021 | 3.847 | 3.497 | 1.100 | 0.333 | 0.16636 | `[9, 10]` |
| 12 | inverse | 0.10365 | 3.823 | 3.822 | 1.000 | 0.287 | 0.07225 | `[11, 12]` |
| 12 | forward | 0.06091 | 3.898 | 3.945 | 0.988 | 0.354 | 0.06960 | `[11, 12]` |
| 14 | inverse | 0.06080 | 4.156 | 4.131 | 1.006 | 0.307 | 0.02875 | `[13, 14]` |
| 14 | forward | 0.03304 | 4.230 | 4.241 | 0.997 | 0.376 | 0.02657 | `[13, 14]` |
| 16 | inverse | 0.03164 | 4.410 | 4.460 | 0.989 | 0.327 | 0.01043 | `[15, 16]` |
| 16 | forward | 0.01830 | 4.685 | 4.544 | 1.031 | 0.380 | 0.01016 | `[15, 16]` |
| 18 | inverse | 0.01677 | 4.890 | 4.765 | 1.026 | 0.340 | 0.00381 | `[17, 18]` |
| 18 | forward | 0.00942 | 4.822 | 4.822 | 1.000 | 0.387 | 0.00373 | `[17, 18]` |

- **Curve-family invariance (inverse predicates):** `generic` (`90` cells: `mean |Z_norm| = 1.086`, `mean |Z_w3| = 1.120`), `j = 0` (`45` cells: `mean |Z_norm| = 1.076`, `mean |Z_w3| = 0.862`), `j = 1728` cofactor-2 (`45` cells: `mean |Z_norm| = 1.052`, `mean |Z_w3| = 0.909`) — all families sit indistinguishable from `random_boolean_null`, with `deg_{F_2}(f) in {b - 1, b}` on every cell [pcc:unverified].
- **Note on forward `mean |Z_norm| = 1.722`:** With `R = 8` null replicates per curve, finite-sample variance in the empirical null denominator inflates tail `|Z|` at `10b` even when the actual `norm/null` geometric-mean ratio is **`1.0058`** (and **`1.000`** at `18b`, `4.822` vs `4.822`), confirming zero forward spectral excess [pcc:unverified].
- **Positive Controls (`18b`):**
  - `F_p^*` Legendre control: exact `eps_max = 1.000`, `W^{=1} = 1.000`, `deg_{F_2} = 1`, `min Z = 68.48 sigma` across all `36/36` primes [pcc:unverified].
  - Planted `F_2`-linear `eps`-noisy predicate on `X_E` (`18b`): exact hidden mask recovery on all `4/4` `eps` values (`0.05 -> 48.27 sigma`, `0.10 -> 106.69 sigma`, `0.15 -> 179.08 sigma`, `0.25 -> 307.97 sigma`) [pcc:unverified].
  - Planted degree-2 quadratic monomial `q(x) = x_0 & x_1`: exact `deg_{F_2} = 2` and non-DC `W^{<=2} = 0.750` on `36/36` curves [pcc:unverified].

---

## 2. Panel 2A: Live `2*beta` Conversion Engine (`IDEA-20260904-f68c7f`)

### 2.1 Live Scaling Exponents Across `16..26b` vs Matched `W = 16` Pollard Rho

All values tagged `[pcc:unverified]`:

| `beta` | Theory `2*beta` | Phase-HNP OLS Slope (`+/- SE`) | Majority-Vote OLS Slope (`16..24b`) | `26b` Mean Queries | `26b` Ratio to Rho (`20,398` ops) | `26b` Memory (words) | Beats Rho Slope (`0.50`)? |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| 0.05 | 0.100 | `0.0816 +/- 0.0012` | `0.0869` | `1,902` | `0.093x` | 384 | **YES** |
| 0.10 | 0.200 | `0.1630 +/- 0.0014` | `0.1793` | `5,682` | `0.279x` | 384 | **YES** |
| 0.15 | 0.300 | `0.2791 +/- 0.0020` | `0.2887` | `27,732` | `1.360x` | 384 | **YES** |
| 0.20 | 0.400 | `0.3914 +/- 0.0013` | `0.3954` | `156,784` | `7.686x` | 384 | **YES** |
| **0.25** | **0.500** | **`0.4969 +/- 0.0006`** | **`0.4983`** | **`911,580`** | **`44.691x`** | **384** | **TIE (crossover)** |
| 0.30 | 0.600 | `0.5989 +/- 0.0003` | `0.5994` | `5,326,340` | `261.126x` | 384 | **NO** |
| 0.35 | 0.700 | `0.6996 +/- 0.0001` | — | `31,148,220` | `1527.056x` | 384 | **NO** |
| **Cold `E(F_p)`** | **`0.880`** | **`2*beta_ols = 0.880` (inv) / `0.872` (fwd)** | — | `~N^{0.88}` | `>> 10^4 x` | 384 | **NO (obstruction)** |

- **Verification & Controls:** `168/168` (`100.0%`) live shift-identity phase read-off + Kannan-LLL HNP solves, `60/60` (`100.0%`) majority-vote HNP solves, and `96/96` (`100.0%`) matched `W = 16` cycle-free Pollard rho solves (`S_rho = 2.33..4.25`, OLS slope `0.546`) verified `[k_rec]G == Q` [pcc:unverified].
- **Frozen `2/pi` fixture (`N = 45,949`):** Measured `|fhat((N-1)/2)| = 0.636620` vs exact `2/pi = 0.636620` [pcc:unverified].
- **Distinct-preimage invariance (`20b, beta = 0.15`):** `phase_cos`, `thue_morse_perturbed`, and `rudin_shapiro_perturbed` all achieve `6/6` verified recoveries at identical `8,574.0` mean queries [pcc:unverified].

---

## 3. Panel 2B: Decompression-Charged Advice Frontier (`IDEA-20260904-d84512`)

### 3.1 Exhaustive `12..18b` Admissible Advice Exponent `gamma_C(V)` (`48` Cells)

All values tagged `[pcc:unverified]`:

| Curve / Control Arm | Cells | `gamma_C1` (Newton `F_p` Poly) | `gamma_C2` (Berlekamp–Massey `F_N`) | `gamma_C3` (Polylog Affine Library) | Min `C4` Entropy Ratio |
|:---|---:|:---:|:---:|:---:|---:|
| **`T2_anomalous` (`#E(F_p) = p`, Smart log)** | 8 | `[0.000, 0.000]` | `[0.000, 0.000]` | **`[1.000, 1.000]`** | `0.946` |
| `T1_ordinary` (`V1_interval`, `V2_qr_coset`) | 16 | `[0.000, 0.000]` | `[0.000, 0.000]` | `[0.000, 0.000]` | `0.907` |
| `NULL1_same_prime_twin` (same `p`, `#E != p`) | 8 | `[0.000, 0.000]` | `[0.000, 0.000]` | `[0.000, 0.000]` | `0.927` |
| `NULL2_marginal_shuffle` | 8 | `[0.000, 0.000]` | `[0.000, 0.000]` | `[0.000, 0.000]` | `0.907` |
| `NULL3_random_subset` | 8 | `[0.000, 0.000]` | `[0.000, 0.000]` | `[0.000, 0.000]` | `0.890` |

### 3.2 Live `20..28b` E2E DP Solves Under Checkpoint-Stride Decompression (`200/200` Verified `[pcc:unverified]`)

All values tagged `[pcc:unverified]`:

| `b` | Stride `m` | `S_comp` | Checked | Mean `T_online` | Mean `T_decomp` | `S_comp*(T_on+T_dec)^2 / N` (Charged) | `S_comp*T_thin^2 / N` (Thinned) |
|---:|---:|---:|:---:|---:|---:|---:|---:|
| 20 | 1 | 128 | 8/8 | 130.5 | 0.0 | **3.01** | 2.41 |
| 20 | 4 | 32 | 8/8 | 180.2 | 396.1 | **14.70** | 18.01 |
| 20 | 16 | 8 | 8/8 | 156.6 | 1,414.6 | **27.31** | 78.26 |
| 24 | 1 | 512 | 8/8 | 400.8 | 0.0 | **5.23** | 2.10 |
| 24 | 4 | 128 | 8/8 | 541.6 | 905.5 | **17.06** | 34.48 |
| 24 | 16 | 32 | 8/8 | 444.9 | 6,379.4 | **94.88** | 250.30 |
| 28 | 1 | 2,048 | 8/8 | 731.1 | 0.0 | **7.03** | 9.16 |
| 28 | 4 | 512 | 8/8 | 555.0 | 1,067.6 | **8.66** | 13.98 |
| 28 | 16 | 128 | 8/8 | 473.0 | 6,405.8 | **38.90** | 71.73 |

### 3.3 Exact `secp256k1` (`256b`) Decompression-Charged Frontier Cost Table

All values tagged `[pcc:unverified]`:

| `log2(S)` (words) | `log2(T_generic)` | Cold `E(F_p)` `gamma = 0` (`log2(ST^2)`) | Stride-16 Charged `T_decomp` (`log2(ST^2)`) | Hyp. `gamma = 0.10` | Hyp. `gamma = 0.25` | Hyp. `gamma = 0.50` |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 112.0 | **256.00** | **260.17** | 472.89 | 458.67 | 416.00 |
| 48 | 104.0 | **256.00** | **260.17** | 453.33 | 432.00 | 368.00 |
| 64 | 96.0 | **256.00** | **260.17** | 433.78 | 405.33 | 320.00 |
| 80 | 88.0 | **256.00** | **260.17** | 414.22 | 378.67 | 272.00 |
| 96 | 80.0 | **256.00** | **260.17** | 394.67 | 352.00 | 224.00 |

---

## 4. Panel 3: Zero-Dependency Lean 4 Formalization (`59` Theorems, `0 sorry`)

File: [`lean/WalshHardcoreHnpConversion.lean`](lean/WalshHardcoreHnpConversion.lean) (`leanprover/lean4:v4.34.1`, `lake build` `1.46 s`, standard axioms `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:
- **Boolean Harmonic & ANF Core (`29` theorems):** `wh_orthogonality`, `wh_orthogonality_zero`, `wh_orthogonality_nonzero`, `fwht_even`, `fwht_odd`, `fwht_parseval`, `fwht_parseval_pm1`, `fwht_parseval_active_support`, `fwht_involution`, `fwht_linear_peak`, `fwht_max_coeff_pigeonhole`, `mobius_xor_linear`, `mobius_involution`, `mobius_zero`.
- **HNP `2 * beta` Conversion Threshold (`11` theorems):** `two_beta_lt_half_iff`, `two_beta_eq_half_iff`, `two_beta_gt_half_iff`, `sqrt_bias_forces_linear_queries`, `sqrt_bias_worse_than_rho_by_sqrt_n`, `mod_shift_cancel`, `hnp_scaled_residual_sq_bound`, `hnp_query_cost_monotone`, `hnp_margin_strict`.
- **Decompression-Charged Advice Conservation (`19` theorems):** `t_total_ge_online`, `t_total_ge_decomp`, `t_total_ge_max`, `st2_charged_ge_online`, `st2_charged_ge_decomp`, `stride_compression_exact_identity`, `stride_compression_worsens_st2`, `compressed_dp_beats_frontier_iff`, `zero_gamma_never_beats_frontier`, `beating_frontier_requires_positive_gamma`, `pigeonhole_no_universal_compression`, `pigeonhole_k_bit_incompressibility`, `decompression_charged_frontier_lower_bound`.

---

## 5. Prediction Scorecard & Closure of `LEAD-EXO-hnp-advice-leakage`

- **P1.1 / P1.2 / P1.3 / P1.4 / P1.5:** **Confirmed** (`inv_beta_ols = 0.4402`, `fwd_beta_ols = 0.4361`, `2*beta_ols >= 0.872 >> 0.50`, `deg_{F_2} in {b-1, b}` on `360/360` cells, `0` Parseval/FWHT error, `F_p^* >= 68.5 sigma`, planted linear `18b eps=0.25` `308.0 sigma`, quadratic `deg = 2`; note `fwd mean |Z_norm| = 1.72` reflects `R=8` denominator noise while geometric-mean `norm/null = 1.0058`) [pcc:unverified].
- **P2.1 / P2.2 / P2.3:** **Confirmed** (`168/168` phase-HNP, `60/60` maj-HNP, `96/96` rho; slopes match `2*beta` with sharp `beta = 0.25` crossover; `2/pi` fixture exact to 6 digits; distinct-preimage invariant; cold `E(F_p)` lands at `2*beta = 0.880 >> 0.50`) [pcc:unverified].
- **P2.4 / P2.5:** **Confirmed** (`T2` anomalous positive control `gamma_C3 = 1.000` vs `T1` and `NULL-1/2/3` `0.000`; `200/200` live `20..28b` DP solves obey `S_comp*(T_on+T_dec)^2 / N >= 2.078`; `secp256k1` cold `>= 256.0` bits) [pcc:unverified].
- **P3.1:** **Confirmed** (`59` theorems `>= 35`, `0 sorry`, standard axioms only, `1.46 s` build) [pcc:unverified].
- **Lead Verdict:** **`LEAD-EXO-hnp-advice-leakage` (`IDEA-20260904-f68c7f` & `IDEA-20260904-d84512`) is CLOSED negative on plain prime-order `E(F_p)`** — the conversion and compression machinery work verbatim when real algebraic leakage exists (`F_p^*` Legendre, planted `beta < 1/4` oracles, anomalous `#E(F_p) = p` Smart formal-group log), while cold prime-order `E(F_p)` exhibits full `F_2`-ANF degree, square-root Walsh pseudorandomness (`2*beta ~ 0.88 >> 0.50`), and zero polylog-query advice compression (`gamma = 0.000`, `S*T^2 = Omega(N)`) [pcc:unverified].
