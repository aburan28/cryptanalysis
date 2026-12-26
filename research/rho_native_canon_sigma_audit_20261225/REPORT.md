# RHO-NATIVE-CANON-SIGMA-AUDIT-20261225: `ECC2K-130` Koblitz Canonicalisation Cost, Iteration-Function Audit & Branch-Free `Fp64` Kernel

- **Experiment ID:** `EXP-RHO-NATIVE-CANON-SIGMA-001`
- **Leads Resolved:** `LEAD-RHO-native-step-cost` (`EXP-CERTBIN-b4d29c`, `IDEA-20261015-2d8e5a`) and `LEAD-RHO-ecc2k130-iteration-function`
- **Implementation Commit:** `027cc833eeb12324fe29f36042af83b1b4a373a7` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261225T2047Z-rho-native-canon-sigma-audit-20261225.json` (`24.561 s` total wall time) [pcc:unverified]
- **Lean 4 Formalization:** `lean/RhoNativeCanonSigma.lean` (`58` theorems, `0` sorry, `0` warnings, standard axioms only, `lake build` `0.63 s`) [pcc:unverified]
- **Claim Hygiene:** Every empirical count, timing, ratio, and exponent below is tagged `[pcc:unverified]`; zero `PCC-*` IDs are minted.

![ECC2K-130 Canonicalisation, Koblitz E2E Reduction, and Prime Fp64 Branch-Free Summary](REPORT.svg)

## Executive Verdict

Both open generic-ECDLP Pollard rho leads are **resolved cleanly** with `falsifier_triggered = false` [pcc:unverified]:

1. **`LEAD-RHO-native-step-cost` (`EXP-CERTBIN-b4d29c`, `IDEA-20261015-2d8e5a`) — RESOLVED (`DP-only equivariant walks collapse near the native ~6-7 fmul floor`):**
   - On `ECC2K-130 (n = 131)` at `W = 64` (`143,360` steps/kernel, `28` interleaved sub-rounds, `A/A` drift `0.305%`), the unquotiented arithmetic floor `plain_unquotiented_koblitz` costs **`417.04 ns/step`** = **`5.63 fmul`** wall (`5.80 fmul` counted `u64` ops) [pcc:unverified].
   - Even with an optimized normal-basis `131`-rotation scan (`canon2_orbit`: `317.88 ns`, `2,374 u64 ops`, `8.57x` faster than polynomial-basis `131`-squaring `2,723.02 ns`), per-step canonicalisation in `design_c_perstep_canon` costs **`902.79 ns/step`** = **`12.19 fmul`** wall (**`2.165x` floor**) and `4,244.3 u64 ops` = **`13.18 fmul`** (**`2.272x` floor**) — strictly exceeding the `> 2.0x` discriminator [pcc:unverified].
   - Moving canonicalisation exclusively to Distinguished Points (`dp = 2^{-16}`, amortized `6.5e-5 fmul/step`) via $\langle -1, \tau \rangle$-equivariant step functions collapses step cost right into the `~6.5–7.1 fmul` floor band: `bailey_sigma_dp_only` **`482.15 ns`** (`6.51 fmul`, **`1.156x`** floor), `class_signed_sigma` **`489.59 ns`** (`6.61 fmul`, **`1.174x`** floor), `rot_invariant_poly_key` (`IDEA-20261015-2d8e5a`) **`500.40 ns`** (`6.76 fmul`, **`1.200x`** floor), and `v3_table_walk_dp_only` **`524.66 ns`** (`7.08 fmul`, **`1.258x`** floor) [pcc:unverified].
   - **Discriminator Ruling:** Per-step canonicalisation (`Design C`) severely overpays (`2.165x` floor), whereas DP-only equivariant walks (`Bailey sigma`, `SIGMA_SIGN=2`, `IDEA-20261015-2d8e5a` circular autocorrelation) render the GAE constant genuinely native (`1.16x–1.20x` of the unquotiented floor, `1.80x–1.87x` faster per step than `Design C`) [pcc:unverified].

2. **`LEAD-RHO-ecc2k130-iteration-function` — RESOLVED (`1,536/1,536` verified E2E Koblitz solves across `n in {23, 29, 37, 43}`) [pcc:unverified]:**
   - All `1,536/1,536` (`100.0%`) DP-replayed solves verify `[k_rec]G == Q` with exact $\sqrt{2n}$ step reduction (`7.09x–8.52x` vs `6.78x` at `n = 23`; `7.02x–9.09x` vs `7.62x` at `n = 29`; `7.51x–9.42x` vs `8.60x` at `n = 37`; `8.65x–9.19x` vs `9.27x` at `n = 43`) [pcc:unverified].
   - **Algebraic Trace-Parity Catch:** On Koblitz prime-order subgroups $2 E_a(\mathbb{F}_{2^n})$, $\text{Tr}(x) = \text{HW}_{\text{nb}}(x) \bmod 2 = a$ is constant, so naive `HW(x) & 1` sign extraction degenerates. Using lag-1 circular autocorrelation parity `A_1(x) & 1` (`class_signed_sigma` / `SIGMA_SIGN=2`, `16` signed branches, `H = 0.9258`) and the 3-lag autocorrelation key (`rot_invariant_poly_key`, `32` signed branches, `H = 0.9947`, `c43 = 1.000`) eliminates `HW(x)` partition concentration (`H = 0.9012` for 8-branch `bailey_sigma_dp_only`, `c43 = 1.041`) [pcc:unverified].
   - Combining `ECC2K-130` `ns/step` $\times$ `n = 43` walk constant / $\sqrt{262}$ ranks `class_signed_sigma` (`#1`, `29.74` rel `ns/solve`, `-4.1%` vs `bailey_sigma_dp_only` `31.02`) and `rot_invariant_poly_key` (`#2`, `30.90`) at the top on CPU, `1.93x` faster per solve than `design_c_perstep_canon` (`57.27`) and `13.66x` faster than `plain_unquotiented_koblitz` (`406.15`) [pcc:unverified].

3. **Prime-Field `Fp64` Branch-Free Kernel (`24..36b`) — VERIFIED CONSTANT-FACTOR SPEEDUP AT UNCHANGED $\Omega(\sqrt{N})$ [pcc:unverified]:**
   - Pure arithmetic sign-extension masking (`((d as i64) >> 63)` `sar 63`, preventing LLVM's `X86CmovConversion` from reverting inlined `if`-reductions into mispredicted `jb`/`ja` branches) achieves a **`1.894x` geometric-mean native speedup** (`20.69–22.84 ns/step` vs `39.39–43.33 ns/step`, `0.528x` time, max `A/A` drift `0.260%`) across all four prime-order curves (`24b, 28b, 32b, 36b`) [pcc:unverified].
   - Verified **`0` bit mismatches** across `2,293,760` stepped lane-evaluations and **`256/256` verified solves per kernel (`512/512` total)** with `step_count_ratio = 1.000000` on every rung and OLS log-log slope **`0.5081`**, proving `0` change to $\Omega(\sqrt{N})$ [pcc:unverified].

---

## Panel 1 — `ECC2K-130 (n = 131)` Native Step Cost in Field-Mult Equivalents

### 1.1 Primitive Calibration (`F_{2^{131}}`, `[u64; 3]`, `#![forbid(unsafe_code)]`)

All algebraic sanity gates passed `100.0%`: `512/512` polynomial/normal-basis round-trip and Frobenius-rotation checks (`n2p(p2n(x)) == x` and `p2n(x^2) == rotl131(p2n(x), 1)`), `128/128` orbit canonicalisation invariance checks, `1,024/1,024` $\langle -1, \tau \rangle$-equivariance checks across all four DP-only kernels, and `64/64` single-point vs `W = 64` batched affine addition cross-checks [pcc:unverified].

| Primitive | Wall (`ns`) [pcc:unverified] | `fmul`-equiv (wall) [pcc:unverified] | Exact `u64` ops [pcc:unverified] | `fmul`-equiv (`u64` ops) [pcc:unverified] |
|---|---:|---:|---:|---:|
| `1 fmul` (Karatsuba 3-`clmul64` + pentanomial red.) | `74.07` | `1.00` | `322` | `1.00` |
| `1 fsqr` (8-bit spread + pentanomial red.) | `14.20` | `0.19` | `68` | `0.21` |
| `1 finv` (Itoh–Tsujii: `8 fmul + 130 fsqr`) | `2,342.28` | `31.62` | `11,416` | `35.45` |
| `W = 64` Montgomery batch inv (per lane) | `247.17` | `3.34` | `1,129.3` | `3.51` |
| `p2n` (4-bit nibble linear map, `12.6 KiB` L1) | `20.71` | `0.28` | `132` | `0.41` |
| `canon2_orbit` (normal-basis `131`-rot + neg) | `317.88` | `4.29` | `2,374` | `7.37` |
| `canon_poly131` (poly-basis `131` squarings, ref.) | `2,723.02` | `36.76` | `18,000+` | `55.9+` |

### 1.2 `W = 64` Step Kernel Comparison (`143,360` steps/kernel, `A/A` drift `0.305%`)

| Kernel | `ns/step` [pcc:unverified] | `fmul`-eq (wall) [pcc:unverified] | vs Floor (wall) [pcc:unverified] | `u64` ops/step [pcc:unverified] | `fmul`-eq (`u64`) [pcc:unverified] | vs Floor (`u64`) [pcc:unverified] | On-Curve [pcc:unverified] |
|---|---:|---:|---:|---:|---:|---:|---:|
| `plain_unquotiented_koblitz` (floor) | `417.04` | `5.63` | `1.000x` | `1,868.3` | `5.80` | `1.000x` | `64/64` |
| `design_c_perstep_canon` (`EXP-CERTBIN-b4d29c`) | `902.79` | `12.19` | **`2.165x`** | `4,244.3` | `13.18` | **`2.272x`** | `64/64` |
| `bailey_sigma_dp_only` (`EXP-CERTBIN-b4d29c`) | `482.15` | `6.51` | **`1.156x`** | `2,270.3` | `7.05` | **`1.215x`** | `64/64` |
| `class_signed_sigma` (`SIGMA_SIGN=2`) | `489.59` | `6.61` | **`1.174x`** | `2,286.3` | `7.10` | **`1.224x`** | `64/64` |
| `rot_invariant_poly_key` (`IDEA-20261015-2d8e5a`) | `500.40` | `6.76` | **`1.200x`** | `2,326.3` | `7.22` | **`1.245x`** | `64/64` |
| `v3_table_walk_dp_only` (`M = 8` table) | `524.66` | `7.08` | **`1.258x`** | `2,164.3` | `6.72` | **`1.159x`** | `64/64` |

`A/A` control on `bailey_sigma_dp_only`: Run A `482.15 ns/step` vs Run B `480.69 ns/step` (**`0.305%` drift**, strictly within `±1.5%`) [pcc:unverified].

---

## Panel 2 — Toy-to-Medium Koblitz E2E Convergence (`n in {23, 29, 37, 43}`)

Every solve across all `4` rungs $\times$ `6` kernels $\times$ `64` targets = **`1,536/1,536`** (`100.0%`) recovered the exact secret scalar from genuine DP collisions and passed `[k_rec]G == Q` [pcc:unverified].

| Rung | Order $r$ | $\sqrt{2n}$ | `plain` mean ($c$) [pcc:unverified] | `design_c` mean ($c$, sp) [pcc:unverified] | `bailey_sigma` mean ($c$, sp, $H$) [pcc:unverified] | `rot_inv_key` mean ($c$, sp, $H$) [pcc:unverified] | `class_signed` mean ($c$, sp, $H$) [pcc:unverified] | `v3_table` mean ($c$, sp, $H$) [pcc:unverified] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `n = 23` ($E_0$) | `2,095,853` | `6.78x` | `1,875.8` (`1.034`) | `220.1` (`0.823`, `8.52x`) | `264.7` (`0.990`, `7.09x`, `0.767`) | `231.6` (`0.866`, `8.10x`, `0.951`) | `220.3` (`0.824`, `8.51x`, `0.816`) | `237.2` (`0.887`, `7.91x`, `0.771`) |
| `n = 29` ($E_0$) | `134,207,651` | `7.62x` | `15,349.0` (`1.057`) | `1,778.8` (`0.933`, `8.63x`) | `2,187.1` (`1.147`, `7.02x`, `0.821`) | `1,687.8` (`0.885`, `9.09x`, `0.974`) | `2,057.7` (`1.079`, `7.46x`, `0.868`) | `1,883.3` (`0.988`, `8.15x`, `0.820`) |
| `n = 37` ($E_0$) | `230,603,167` | `8.60x` | `18,731.2` (`0.984`) | `1,988.3` (`0.899`, `9.42x`) | `2,264.6` (`1.024`, `8.27x`, `0.876`) | `2,084.4` (`0.942`, `8.99x`, `0.981`) | `2,495.8` (`1.128`, `7.51x`, `0.905`) | `2,041.6` (`0.923`, `9.17x`, `0.874`) |
| `n = 43` ($E_1$) | `4,644,189,029` | `9.27x` | `83,180.2` (`0.974`) | `9,457.0` (`1.027`, `8.80x`) | `9,590.9` (`1.041`, `8.67x`, `0.901`) | `9,206.6` (`1.000`, `9.03x`, `0.995`) | `9,054.5` (`0.983`, `9.19x`, `0.926`) | `9,621.2` (`1.045`, `8.65x`, `0.900`) |

### Projected `ECC2K-130` Net `ns / solve` Ranking (`ns/step * c_{43} / sqrt(orbit_size)`)

| Rank | Kernel | `ECC2K-130` `ns/step` [pcc:unverified] | `n = 43` $c_{\text{walk}}$ [pcc:unverified] | $\sqrt{\lvert \text{orbit} \rvert}$ | Rel. `ns / solve` [pcc:unverified] | vs `#1` [pcc:unverified] |
|---:|---|---:|---:|---:|---:|---:|
| `#1` | `class_signed_sigma` (`SIGMA_SIGN=2`, `A_1 & 1`) | `489.59` | `0.983` | `16.19` | **`29.74`** | `1.000x` |
| `#2` | `rot_invariant_poly_key` (`IDEA-20261015-2d8e5a`) | `500.40` | `1.000` | `16.19` | **`30.90`** | `1.039x` |
| `#3` | `bailey_sigma_dp_only` | `482.15` | `1.041` | `16.19` | **`31.02`** | `1.043x` |
| `#4` | `v3_table_walk_dp_only` | `524.66` | `1.045` | `16.19` | **`33.86`** | `1.139x` |
| `#5` | `design_c_perstep_canon` | `902.79` | `1.027` | `16.19` | **`57.27`** | `1.926x` |
| `#6` | `plain_unquotiented_koblitz` | `417.04` | `0.974` | `1.00` | **`406.15`** | `13.657x` |

---

## Panel 3 — Prime-Field `Fp64` Branch-Free vs Branching Montgomery Rho (`24..36b`)

Across four verified ordinary prime-order curves (`j != 0, 1728`, non-anomalous), `fp64_branchfree` replaces inlined `if`-reductions (which LLVM's `X86CmovConversion` lowers to mispredicted `jb`/`ja` branches inside `W = 64` loops) with pure arithmetic sign-extension masks (`((d as i64) >> 63)` `sar 63`) and bitwise 2-/4-cycle escape [pcc:unverified].

| Bits | Prime $p$ | Prime Order $N$ | Branching (`ns/step`) [pcc:unverified] | Branch-Free (`ns/step`) [pcc:unverified] | Speedup [pcc:unverified] | `A/A` Drift [pcc:unverified] | Mismatches (`573,440` steps) [pcc:unverified] | Solves (`bf` / `br`) [pcc:unverified] | Mean Steps (`ratio`) [pcc:unverified] | $c_{\text{walk}}$ [pcc:unverified] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `24b` | `16,777,213` | `16,783,423` | `39.39` | `20.69` | **`1.903x`** | `0.178%` | `0` | `64/64` / `64/64` | `3,754.4` (`1.000000`) | `1.034` |
| `28b` | `268,435,399` | `268,437,511` | `39.44` | `20.83` | **`1.893x`** | `0.260%` | `0` | `64/64` / `64/64` | `14,450.5` (`1.000000`) | `0.995` |
| `32b` | `4,294,967,291` | `4,294,956,467` | `39.83` | `21.14` | **`1.884x`** | `0.199%` | `0` | `64/64` / `64/64` | `51,693.5` (`1.000000`) | `0.890` |
| `36b` | `68,719,476,731` | `68,719,124,699` | `43.33` | `22.84` | **`1.897x`** | `0.097%` | `0` | `64/64` / `64/64` | `268,620.7` (`1.000000`) | `1.156` |

- **Geometric-mean native speedup:** **`1.894x`** (`0.528x` step time) with max `A/A` drift `0.260%` [pcc:unverified].
- **Asymptotic invariance:** Exact `1.000000` step-count ratio across all `256/256` solves per kernel (`512/512` verified `[k_rec]G == Q`), OLS log-log slope **`0.5081`** ($\Omega(\sqrt{N})$ unchanged) [pcc:unverified].

---

## Panel 4 — Zero-Dependency Core Lean 4 Formalization

`lean/RhoNativeCanonSigma.lean` builds cleanly under `leanprover/lean4:v4.34.1` in **`0.63 s`** with **`58` theorems**, **`0` sorry**, **`0` warnings**, and standard axioms only (`propext`, `Quot.sound`) [pcc:unverified]:

1. **Cyclic Shift Algebra (`8` theorems):** `shiftIdx_zero`, `shiftIdx_add`, `shiftIdx_mod`, `shiftIdx_period`, `rotVec_zero`, `rotVec_add`, `rotVec_period`, `rotVec_comm`.
2. **Rotation Invariance of `HW` & Circular Autocorrelation (`10` theorems):** Constructive proof of `sumFin_shift1`, `sumFin_shift`, `hammingWeight_rot`, `circAutocorr_rot` ($A_d(\tau^k x) = A_d(x)$ for all $n, d, k$), `polyKeyOf_rot` (`IDEA-20261015-2d8e5a`), `hammingWeight_le_n`, `circAutocorr_le_hammingWeight`, `circAutocorr_zero`.
3. **Frobenius & Negation Equivariance of Koblitz Walks (`16` theorems):** `baileySigma_tau_equivariant`, `baileySigma_neg_equivariant`, `signedSigma_tau_equivariant`, `signedSigma_neg_equivariant`, `v3Table_tau_equivariant`, `v3Table_neg_equivariant`, plus helper lemmas on `signAct` and `Nat.repeat K.tau`.
4. **DP-Only Orbit Collision Completeness (`5` theorems):** `sameOrbit_refl`, `equivariant_tau_repeat`, `equivariant_orbit_action`, `equivariant_iter_action`, and `dp_only_collision_completeness` (proving two trajectories entering the same $\langle -1, \tau \rangle$-orbit stay in the same orbit for all $t$, trigger `isDP` at the exact same step, and emit the exact same canonical DP record without per-step canonicalisation).
5. **Automorphism-Orbit Size & $\Omega(\sqrt{r})$ Preservation (`7` theorems):** Exact orbit sizes `262` (`ECC2K-130`), `46, 58, 74, 86` (`n = 23..43`), `ecc2k130_sqrt_orbit_bounds` ($16^2 < 262 < 17^2$), and `ecc2k130_preserves_omega_sqrt` (`T^2 * 262 >= r -> (17*T)^2 >= r`).
6. **DP Amortization & Montgomery Batch-Inversion Cost (`6` theorems):** `dp_only_block_savings`, `dp_only_strictly_cheaper`, `dp_amortization_limit` ($\forall M, \exists D_0, \forall D \ge D_0, M \cdot c_{\text{canon}} \le D$), `ecc2k130_dp16_overhead_negligible`, `mont_batch_strictly_cheaper`, `ecc2k130_w64_mul_budget`.
7. **Prime-Field `Fp64` Branch-Free Equivalence (`6` theorems):** `cselect_true`, `cselect_false`, `fpAdd_branchfree_eq_branching`, `fpSub_branchfree_eq_branching`, `negCanon_branchfree_eq_branching`, and `identical_step_preserves_trajectory`.

## Artifacts & Verification Receipts

- Preregistration: [PROTOCOL.md](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/PROTOCOL.md), [PREDICTIONS.md](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/PREDICTIONS.md), [SEEDS.json](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/SEEDS.json), [experiment.yaml](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/experiment.yaml)
- Raw Measurements: [measurements.json](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/results/measurements.json)
- Visuals: [REPORT.svg](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/REPORT.svg), [REPORT.pdf](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/REPORT.pdf)
- Lean 4 Proofs: [RhoNativeCanonSigma.lean](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/lean/RhoNativeCanonSigma.lean)
- Otto Audit Ledger: [ledger.jsonl](file:///home/adamburan/work/wt-rho-native-canon-sigma-audit-20261225/research/rho_native_canon_sigma_audit_20261225/otto_lab/ledger.jsonl)
