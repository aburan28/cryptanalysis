# Wave 93C Report: Kannan-Embedding `LLL` & Babai `CVP` on Small-Error `LWE` & Biased-Nonce ECDSA `HNP` vs Cold Prime-Order `E(F_p)` Coordinate Lattices (`PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225`)

- **Study ID:** `PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225` (`EXP-PLWE-001`)
- **Bench Record:** `20261226T1239Z-prime-lwe-kannan-hnp-vs-cold-ec` (`commit_dirty: false`, `wall_s: 0.515 s`, `commit: f519f9d9c3`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-lwe-kannan-hnp-vs-cold-ec/results.json` (`46,224 B`, SHA-256 `1ae4f67af1e94e5298cc926485ac6647e5ba0bea38ef5f5f2f915b6881c4256f`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated directly from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/LweKannanHnpVsColdEcWall.lean` (`leanprover/lean4:v4.34.1`, `158` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` `2.032 s`) [pcc:unverified]
- **Verdict:** **Negative Cold-EC Kannan-LWE/HNP Obstruction (`CLOSED_OBSTRUCTION`)** — exact zero-dependency Kannan-`LLL` + Babai `CVP` breaks both small-error `LWE` (`24/24`) and biased-nonce ECDSA `HNP` (`24/24`, `125.2x` faster in EC group ops than matched `W = 16` Pollard rho at `22b`) in `O(1)` scaling with `log2(q)` / `log2(N)`, yet collapses completely on unbiased ECDSA (`0/24`) and cold prime-order `E(F_p)` coordinate lattices (`0/280` trials across `28` curves; `27,999/28,000` = `99.996%` above `GH(L)` at `6.24..6.44x GH`) because the nonlinear `F_p`-coordinate / `F_N`-scalar mismatch eliminates the unique-SVP gap (`GH / ||e|| = 0.179` vs `17.63` for `LWE` and `6.16` for biased `HNP`) [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Live `LWE` Kannan-Embedding `LLL` + Babai `CVP` Positive Control A (`24` Primes `12b..22b`, `n = 4`, `m = 8`):**
   - In the sub-Gaussian-heuristic low-noise regime (`B = floor(q^{0.20})`), exact integer-unimodular Kannan-`LLL` (`9 x 9`) and Babai nearest-plane `CVP` (`8 x 8`) recover exact `s in F_q^4` on **`24/24` (`100.0%`)** primes (both Kannan `24/24` and Babai `24/24`) [pcc:unverified].
   - Operation scaling vs `log2(q)` sits at **`OLS = 0.0870 +/- 0.0084`** (`<< 0.50`, `O(1)` in `q`), with mean `||e||_2 / GH(L) = 0.0873`, mean `GH(L) / ||e||_2 = 17.633`, and mean unique-SVP gap `||b_2^*|| / ||v_1|| = 17.322` [pcc:unverified].
   - Across the **`240`-trial phase-transition sweep** (`24` primes x `10` noise ratios `B_ratio in {0.10..2.20}`), recovery collapses sharply across the `||e||_2 / GH(L) = 1.0` cliff: **`100.0%` (`24/24`)** through `B_ratio <= 0.70`, dropping to `91.7%` at `1.00`, `66.7%` at `1.25`, `25.0%` at `1.60`, and **`0.0%` (`0/24`)** at `2.20` [pcc:unverified].
2. **Panel 2 — Live Biased-Nonce ECDSA / `HNP` Kannan-`LLL` + Babai `CVP` Positive Control B (`24` Prime-Order Curves `14b..22b`, `m = 6`):**
   - All **`144/144` (`100.0%`)** biased ECDSA signatures verify genuinely on-curve (`x([h_i s_i^{-1}]G + [r_i s_i^{-1}]Q) mod N == r_i`) [pcc:unverified].
   - With biased nonces `1 <= k_i <= min(N/16, floor(N^{0.60}))` (`>= 4` zero MSBs), the `(m+2) x (m+2)` Boneh–Venkatesan / Nguyen–Shparlinski Kannan-`LLL` + Babai `CVP` solver achieves **`24/24` (`100.0%`)** exact `[d_rec]G == Q` recovery (both Kannan `24/24` and Babai `24/24`) with **`OLS = 0.0723 +/- 0.0112`** (`<< 0.50`), beating matched `W = 16` Pollard rho (`48/48` verified, `OLS = 0.4431 +/- 0.0366`) by **`125.15x`** in EC group ops (`28.59x` counting raw `i128` LLL swaps 1:1 with EC group inversions) at `22b` [pcc:unverified].
   - Switching the exact same `24` curves to **unbiased nonces** (`k_i in [1, N-1]`) collapses recovery to **`0/24` (`0.0%`)**, with `||v_1|| / GH(L) = 0.9956` and `GH / ||target|| = 0.1142` [pcc:unverified].
3. **Panel 3 — Core Prime-Field Cold `E(F_p)` Non-Linearity & Minkowski Wall (`28` Cold Curves `12b..18b`, `j = 0`, `j = 1728` Cofactor-2, Generic):**
   - **Panel 3A (`28,000` cold targets):** Across all three natural coordinate encodings (`enc1_linear_x`, `enc2_mult_lwe`, `enc3_add_defect`), centered residual norms sit squarely on the uniform random-noise ceiling (`R_unif = 0.9829, 0.9790, 0.9813`, theoretical expectation `~1.000`), exceed `GH(L)` by `6.24x..6.44x` on **`27,999/28,000` (`99.996%`)** targets (matching the exact 6D ball-volume tail probability `~9e-5` at `12b`, expected `~0.63` hits per `7,000` `12b` uniform samples), with **`AUC in [0.4935, 0.5047]`** and **`MI_bc in [0.00026, 0.00169]` bits** [pcc:unverified].
   - **Panel 3B (`280` live cold Kannan-`LLL` + Babai `CVP` trials):** Cold `(x([i]G), x(Q+[i]G))` lattices sit at `||v_1|| / GH(L) = 1.0512` and `uSVP gap = 1.1226` (indistinguishable from random lattices) with **`0/280` (`0/28` curves)** solved [pcc:unverified].
   - **Panel 3C (Unique-SVP Gap Collapse Calibration):** `GH / ||target||` collapses by **`34x..98x`** from `17.633` (`LWE`, `100%`) and `6.162` (biased `HNP`, `100%`) down to `0.179` (cold `E(F_p)`, `0%`) and `0.114` (unbiased `HNP`, `0%`) [pcc:unverified].
4. **Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Controls):**
   - `cold_ec_pollard_rho_w16_neg` verifies **`112/112` (`100.0%`)** cold solves (`1` restart across `112` walks) with **`OLS = 0.4595 +/- 0.0295`**, mean `S_rho = 3.932`, and `O(1)` memory (`576 B`), while both `cold_ec_coord_lwe_kannan_probe` (`0/28` curves, `0/280` trials) and `cold_ec_unbiased_hnp_probe` (`0/28` curves, `0/280` trials) recover zero cold discrete logarithms [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`lean/LweKannanHnpVsColdEcWall.lean`):**
   - Certifies **`158` public constructive theorems** (`>= 120` target) in zero-dependency Lean 4 (`v4.34.1`, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build` `2.032 s`) covering exact `LWE` Kannan membership, exact ECDSA `HNP` reduction, unbiased-nonce Minkowski volume & uniform-variance identities, pure-`(G, Q)` shift simulator equivalence, LLL Lovász telescoping, `Omega(sqrt(N))` birthday wall, and exact `secp256k1` `2^256` arithmetic [pcc:unverified].

---

## 1. Panel 1: Live `LWE` Kannan-`LLL` & Babai `CVP` Phase-Transition Audit (`24` Primes, `12b..22b`)

All quantitative entries carry `[pcc:unverified]`:

### 1.1 Low-Noise `LWE` Positive Control (`B = floor(q^{0.20})`, `n = 4`, `m = 8`)

| Metric | Measured Value | Target / Barrier | Status |
|:---|---:|---:|:---|
| Exact recovery (`s_rec == s`) | `24/24` (`100.0%`) | `24/24` (`100.0%`) | Verified [pcc:unverified] |
| Kannan-`LLL` / Babai `CVP` parity | `24/24` & `24/24` | Both `100.0%` | Verified [pcc:unverified] |
| `log2(ops)` vs `log2(q)` OLS slope | `0.0870 +/- 0.0084` | `<< 0.50` (`O(1)` in `q`) | Confirmed [pcc:unverified] |
| Mean `||e||_2 / GH(L_q(A))` | `0.0873` | `<< 1.0` | Deep sub-GH [pcc:unverified] |
| Mean `GH(L) / ||e||_2` / `uSVP gap` | `17.633` / `17.322` | `>> 2.0` | Large uSVP gap [pcc:unverified] |

### 1.2 Gaussian-Heuristic Phase-Transition Cliff (`240` Instances Across `10` Noise Ratios)

| Target `B_ratio` | Mean `||e||_2 / GH` | Kannan-`LLL` Solved | Babai `CVP` Solved | Combined Rate | Mean `uSVP gap` |
|---:|---:|---:|---:|---:|---:|
| `0.10` | `0.101` | `24/24` | `24/24` | `100.0%` | `9.857` |
| `0.25` | `0.252` | `24/24` | `24/24` | `100.0%` | `4.089` |
| `0.40` | `0.389` | `24/24` | `24/24` | `100.0%` | `2.569` |
| `0.55` | `0.521` | `24/24` | `24/24` | `100.0%` | `1.909` |
| `0.70` | `0.688` | `24/24` | `24/24` | `100.0%` | `1.477` |
| `0.85` | `0.857` | `22/24` | `19/24` | `91.7%` | `1.159` |
| `1.00` | `0.997` | `22/24` | `16/24` | `91.7%` | `1.109` |
| `1.25` | `1.256` | `16/24` | `6/24` | `66.7%` | `1.066` |
| `1.60` | `1.483` | `6/24` | `4/24` | `25.0%` | `1.146` |
| `2.20` | `2.214` | `0/24` | `0/24` | `0.0%` | `1.055` |

---

## 2. Panel 2: Biased-Nonce vs Unbiased-Nonce ECDSA `HNP` (`24` Curves, `14b..22b`)

All quantitative entries carry `[pcc:unverified]`:

| Arm (`24` Prime-Order Curves, `m = 6` Sigs) | Recovery (`[d_rec]G==Q`) | OLS Slope (`+/- SE`) | `22b` Ratio vs Rho | Mean `GH / ||target||` | Mean `uSVP gap` |
|:---|---:|---:|---:|---:|---:|
| Biased-nonce ECDSA `HNP` (`k_i <= min(N/16, N^{0.60})`) | `24/24` (`100.0%`) | `0.0723 +/- 0.0112` | `125.15x` EC ops (`28.59x` total) | `6.162` | `1.655` |
| Unbiased-nonce ECDSA `HNP` (`k_i in [1, N-1]`) | `0/24` (`0.0%`) | — | N/A (`0` solves) | `0.114` | `1.114` |
| Matched `W = 16` Pollard Rho (`48` targets) | `48/48` (`100.0%`) | `0.4431 +/- 0.0366` | `1.00x` (baseline) | — | — |

---

## 3. Panel 3: Cold Prime-Order `E(F_p)` Non-Linearity & Minkowski Wall (`28` Curves `12b..18b`)

### 3.1 Panel 3A — Residual Norm, `GH(L)` Ceiling, `AUC`, and `MI_bc` (`28,000` Targets)

All quantitative entries carry `[pcc:unverified]`:

| Encoding (`m = 6`, `28,000` Targets) | Mean `R_unif` | Mean `||e||_2 / GH(L)` | Count `> GH(L)` | `AUC` (`k >= N/2`) | `MI_bc` (bits) |
|:---|---:|---:|---:|---:|---:|
| `enc1_linear_x`: `x([k+i]G) - x([i]G)*k mod N` | `0.9829` | `6.241` | `27,999/28,000` (`99.996%`) | `0.4964` | `0.00156` |
| `enc2_mult_lwe`: `x([(i+1)]Q) - (i+1)*x(Q) mod p` | `0.9790` | `6.424` | `27,999/28,000` (`99.996%`) | `0.5047` | `0.00026` |
| `enc3_add_defect`: `x(Q) + x([i]G) - x(Q+[i]G) mod p` | `0.9813` | `6.438` | `27,999/28,000` (`99.996%`) | `0.4935` | `0.00169` |

### 3.2 Panel 3B & 3C — Live Cold Kannan-`LLL` / Babai `CVP` (`280` Trials) & Unique-SVP Gap Collapse

All quantitative entries carry `[pcc:unverified]`:

| Regime | Measured `GH / ||target||` | Mean `||v_1|| / GH` | Mean `uSVP gap` | Live Recovery |
|:---|---:|---:|---:|---:|
| `lwe_low_noise` (`24` primes `12..22b`) | `17.633` | `< 0.15` | `17.322` | `24/24` (`100.0%`) |
| `ecdsa_biased_hnp` (`24` curves `14..22b`) | `6.162` | `< 0.25` | `1.655` | `24/24` (`100.0%`) |
| `ecdsa_unbiased_hnp` (`24` curves `14..22b`) | `0.114` | `0.996` | `1.114` | `0/24` (`0.0%`) |
| `cold_ec_coord_lattice` (`28` curves, `280` trials) | `0.179` | `1.051` | `1.123` | `0/280` (`0.0%`) |

---

## 4. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Controls)

All quantitative entries carry `[pcc:unverified]`:

| Algorithm Arm | Solves / Trials | Curves Solved | OLS Slope (`+/- SE`) | Mean Ops | Mean Wall (`us`) | Peak RAM (`B`) |
|:---|---:|---:|---:|---:|---:|---:|
| `lwe_kannan_lll_o1_control` | `24/24` (`100.0%`) | `24/24` | `0.0870 +/- 0.0084` | `184.9` | `891.9` | `2,592` |
| `ecdsa_biased_hnp_lll_o1_control` | `24/24` (`100.0%`) | `24/24` | `0.0723 +/- 0.0112` | `120.9` | `342.3` | `2,048` |
| `cold_ec_pollard_rho_w16_neg` | `112/112` (`100.0%`) | `28/28` | `0.4595 +/- 0.0295` | `687.1` | `65.8` | `576` |
| `cold_ec_coord_lwe_kannan_probe` | `0/280` (`0.0%`) | `0/28` | N/A (`0` solves) | `61.6` | `225.2` | `2,048` |
| `cold_ec_unbiased_hnp_probe` | `0/280` (`0.0%`) | `0/28` | N/A (`0` solves) | `97.1` | `219.7` | `2,048` |

---

## 5. Panel 5: Core Lean 4 Formalization (`158` Constructive Theorems)

`lean/LweKannanHnpVsColdEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `2.032 s` with zero external dependencies, **`158` public theorems**, `0 sorry`, no custom `axiom`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified]:

1. **Section 1 (`LWE` & Kannan Membership):** `sqNorm_kannanEmbed`, `sqNorm_kannanEmbed_bound`, `lwe_coord_residual_exact`, `lwe_coord_mod_exact`, `lwe_kannan_membership_exact`, `lwe_babai_cvp_residual`, `cauchy_schwarz_sq`, `babai_cvp_proj_reduces_norm` [pcc:unverified].
2. **Section 2 (ECDSA & `HNP` Lattice):** `ecdsa_hnp_linear_reduction`, `ecdsa_hnp_canonical_form`, `ecdsa_hnp_zero_sum_form`, `hnp_centered_nonce_sq_le`, `hnp_kannan_target_sqNorm`, `hnp_kannan_target_bound`, `hnp_lattice_det_formula`, `hnp_biased_det_inflation`, `ecdsa_nonce_reuse_diff`, `ecdsa_known_nonce_recovers_d` [pcc:unverified].
3. **Section 3 (Unbiased-Nonce Minkowski Volume Wall):** `unbiased_box_exceeds_homog_det`, `unbiased_box_pigeonhole_factor`, `unbiased_box_multiplicity_ge_two`, `uniform_6d_rms_exceeds_det_sq`, `centered_uniform_mean_zero`, `centered_uniform_variance_exact`, `phase_transition_no_strict_usvp` [pcc:unverified].
4. **Section 4 (Pure-`(G, Q)` Simulator Equivalence & Non-Linearity):** `shiftTranscript_deterministic`, `multTranscript_deterministic`, `coldCoordSimulator_pure_gq`, `cold_ec_f13_additive_defect_nonzero`, `cold_ec_f13_multiplicative_defect_nonzero`, `ordinary_fp_fn_ring_mismatch`, `distinct_primes_coprime` [pcc:unverified].
5. **Section 5 (LLL Lovász, `Omega(sqrt(N))` Wall & `secp256k1` `2^256`):** `lll_lovasz_telescoping`, `generic_sub_sqrt_wall`, `generic_collision_requires_sqrt`, `secp256k1_p_exact`, `secp256k1_fp_fn_mismatch`, `secp256k1_sqrt_gt_2_127`, `secp256k1_hasse_bound`, `secp256k1_unbiased_6d_vol_wall`, `secp256k1_cold_6d_exceeds_gh` [pcc:unverified].
6. **Section 6 (ECDSA Verification Soundness & Concrete Witnesses):** `ecdsa_verify_algebraic_soundness`, `ecdsa_verify_point_identity`, `lwe_scalar_secret_unique`, `witness_lwe_q97_kannan_norm`, `witness_ecdsa_n101_hnp_recover` [pcc:unverified].

---

## 6. Reproducibility & Hygiene

- All seeds frozen in `SEEDS.json` at Commit 1 (`9f2f9e173e`), never modified thereafter.
- Clean-tree `benchrec` record `20261226T1239Z-prime-lwe-kannan-hnp-vs-cold-ec` (`commit_dirty: false`, `wall_s: 0.515 s`).
- Otto certificate audit (`otto_lab/check_wave93c.py`, `otto_lab/ledger.jsonl`) passes `otto verify` and `otto audit --reverify` with exit `0`; `otto lint-prose REPORT.md` passes with exit `0` [pcc:unverified].
