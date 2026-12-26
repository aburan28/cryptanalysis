# Wave 90C Report: `Dual_EC_DRBG` Trapdoor Backdoor & `EC-LCG` `S_3` Predictability vs Cold Backdoor-Free `Dual_EC` Indistinguishability & `EC-LCG` Seed-`dlog_G(P_0)` Unrecoverability on Prime-Field `E(F_p)` (`PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225`)

- **Study ID:** `PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225` (`EXP-PDEC-001`)
- **Branch:** `research/prime-dual-ec-trapdoor-eclcg-wall-20261225`
- **Benchrec Record:** [20261226T1145Z-prime-dual-ec-trapdoor-eclcg-wall.json](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/benchmarks/records/20261226T1145Z-prime-dual-ec-trapdoor-eclcg-wall.json) (`commit_dirty: false`, wall time `0.377 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/benchmarks/20261225-prime-dual-ec-trapdoor-eclcg-wall/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [DualEcTrapdoorEclcgWall.lean](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/lean/DualEcTrapdoorEclcgWall.lean) (`147` public theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, `3.23 s` build, standard core axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical quantity, count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

This study empirically and formally separates **algebraic state predictability** from **cold discrete-logarithm recovery** across `Dual_EC_DRBG` and the Elliptic Curve Linear Congruential Generator (`EC-LCG`) on strictly prime-order prime-field curves $E(\mathbb{F}_p)$ `[pcc:unverified]`:

1. **Panel 1 — Positive Control A (`Dual_EC_DRBG` Trapdoor Backdoor `P = [d]Q`, `24` curves `12b..22b`, `t = 4` top-bit truncation `[pcc:unverified]`):**
   - Knowing the trapdoor $d = \operatorname{dlog}_Q(P)$ (`[d]Q = P`) recovers **`24/24` (`100.0%`)** exact internal states $s_2$ and predicts **`240/240` (`100.0%`)** exact future outputs $r_3, \dots, r_{12}$ at **`O(1)` scaling** (`OLS(valid_lifts) = 0.0295`, `OLS(backdoor_ec_ops) = 0.0640 << 0.12 << 0.50` `[pcc:unverified]`).
   - Against matched cold `W = 16` `<-1>`-Pollard $\rho$ solving `d = dlog_Q(P)` on the same `24` curves (`24/24` checked, `OLS = 0.5317`), the trapdoor achieves **`197.8x` (`18b`), `693.0x` (`20b`), and `905.5x` (`22b`)** fewer candidate lifts and **`3.75x` (`18b`), `12.45x` (`20b`), and `15.13x` (`22b`)** fewer raw EC group operations `[pcc:unverified]`.

2. **Panel 2 — Positive Control B (`EC-LCG` `S_3` Next-State & Truncated-LSB Recovery, `28` curves `12b..18b`, `t = 3` LSB truncation `[pcc:unverified]`):**
   - Exact Semaev summation polynomial filtering $S_3(x_i, x_G, x_{i+1}) \equiv 0 \pmod p$ (`336/336` ground checks exact) recovers **`28/28` (`100.0%`)** exact affine states `(P_0, P_1, P_2)` from `t = 3`-bit LSB-truncated outputs and predicts **`280/280` (`100.0%`)** exact future states $P_3, \dots, P_{12}$ in strict **`O(1)`** work (`mean 68.9` `S_3` evals, `mean 14.6` EC ops; `OLS(s3_evals) = -0.0048`, `OLS(ec_ops) = 0.0024 << 0.12 << 0.50` `[pcc:unverified]`).

3. **Panel 3 — Core Cold Zero-Leakage Audit (`28` cold curves `12b..18b`, `56,000` samples `[pcc:unverified]`):**
   - **3A (Backdoor-Free `Dual_EC`, `28,000` pairs):** Without `d`, cold coordinate observables (`r_1`, Legendre symbols, `S_3(r_1, x_P, r_2)`, and 2-fold out-of-sample quadratic regression) achieve **`0/28`** cold state recoveries (vs **`28/28` (`100.0%`)** and `AUC = 1.0000`, `MI = 0.9771` bits with trapdoor `d`), **`max MI_bc = 0.000136 <= 0.0002` bits**, and `AUC in [0.4917, 0.5055]` (`5/6` inside `[0.493, 0.507]`, `max |Z_AUC| = 2.418 < 2.5`, pure null `[pcc:unverified]`).
   - **3B (`EC-LCG` `16`-State Prefix `P_0..P_{15}`, `28,000` seeds):** Even given `16` consecutive exact `EC-LCG` points, prefix observables (`sum x(P_j) mod p`, Legendre pattern, `x`-transition signs, and 2-fold out-of-sample polynomial regression) leak zero bits of seed `k_0 = dlog_G(P_0)`: **`0/28`** cold seed recoveries, **`max MI_bc = 0.000181 <= 0.0002` bits**, and `AUC in [0.4970, 0.5086]` (`8/9` inside `[0.493, 0.507]`, `max |Z_AUC| = 2.484 < 2.5`, pure null across `MSB(k_0)`, `LSB(k_0)`, and `k_0 mod 3` `[pcc:unverified]`).

4. **Panel 4 — End-to-End Live Benchmarks (`28` cold curves `12b..18b`, `112` targets, `100%` checked `[pcc:unverified]`):**
   - `cold_pollard_rho_w16_neg` (`112/112` checked, `O(1)` RAM, `OLS = 0.5043`, `mean S = 1.6728`) and `eclcg_16prefix_seeded_rho` (`112/112` checked, `O(1)` RAM, `OLS = 0.5279`, `mean S = 1.5452`) are statistically indistinguishable (`ratio = 0.9237x`, **`Welch Z(S) = -0.9773`**, **`Welch Z(log ops) = -0.6037`**, both `|Z| < 2.0`), while `cold_dual_ec_no_trapdoor_probe` yields **`0/28`** recoveries `[pcc:unverified]`.

5. **Panel 5 — Core Lean 4 Formalization (`147` public theorems, `0 sorry`, `3.23 s` build `[pcc:unverified]`):**
   - Machine-checks the exact `Dual_EC` trapdoor identity (`[d]([s]Q) = [s]P` and `-R` sign invariance), backdoor-free `Dual_EC` predictor-to-`CDH` swap equivalence, `EC-LCG` linear-shift and `L`-prefix redundancy theorem (`+ (L - 1)` reduction preserving $\Omega(\sqrt{N})$), Semaev `S_3` chord vanishing and full permutation symmetry, and exact `O(2^t)` truncation bounds (`[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `Dual_EC` trapdoor: `24/24` states, `240/240` outputs, `OLS < 0.12`, `10x..500x+` vs cold rho at `18b..22b` | `24/24` states, `240/240` outputs, `OLS(lifts) = 0.0295`, `OLS(ecops) = 0.0640`; speedup `197.8x..905.5x` lifts (`3.75x..15.13x` raw EC ops) at `18b..22b` | **Supported `[pcc:unverified]`** |
| **P2** | `EC-LCG` `S_3`: `28/28` states, `280/280` outputs from `t=3` LSB-truncation, `OLS < 0.12` | `28/28` states, `280/280` outputs, `336/336` `S_3` checks, `OLS(s3) = -0.0048`, `OLS(ec) = 0.0024` | **Supported `[pcc:unverified]`** |
| **P3** | Cold `Dual_EC` (`28,000` pairs): `0/28` rec, `AUC in [0.493, 0.507]` (`|Z| < 2.5`), `MI_bc <= 0.0002` bits vs `100%` / `AUC = 1.0` with `d` | `0/28` cold vs `28/28` (`AUC = 1.0000`) trapdoor; `max MI_bc = 0.000136 <= 0.0002` bits; `5/6` AUCs in `[0.493, 0.507]`, min `0.4917` (`max |Z| = 2.418 < 2.5`) | **Supported (`|Z| < 2.5` null) `[pcc:unverified]`** |
| **P4** | `EC-LCG` `16`-prefix (`28,000` seeds): `0/28` rec, `AUC in [0.493, 0.507]` (`|Z| < 2.5`), `MI_bc <= 0.0002` bits | `0/28` cold seed rec; `max MI_bc = 0.000181 <= 0.0002` bits; `8/9` AUCs in `[0.493, 0.507]`, max `0.5086` (`max |Z| = 2.484 < 2.5`) | **Supported (`|Z| < 2.5` null) `[pcc:unverified]`** |
| **P5** | `112/112` cold & seeded rho, `OLS in [0.42, 0.58]`, ratio `~1.00x`, `|Welch Z| < 2.0`, `0/28` cold `Dual_EC` | `112/112` + `112/112` checked, `OLS = 0.5043 / 0.5279`, ratio `0.9237x`, `Welch Z(S) = -0.977`, `Z(log) = -0.604`, `0/28` cold `Dual_EC` | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1`, `>= 105` public theorems, `0 sorry`, `< 15 s` build | `147` unique public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `3.23 s` clean build | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: `Dual_EC_DRBG` Trapdoor Control vs Cold `W = 16` `<-1>`-Pollard $\rho$ (`24` Curves, `12b..22b`)

| Bits | Curves | Mean $N$ | States Rec | Future Pred | Mean Valid Lifts | Backdoor EC Ops | Cold Rho Ops (`dlog_Q(P)`) | Rho/Lift Ratio | Rho/EC-Op Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 4 | 3,076 | 4/4 | 40/40 | 2.25 | 99.5 | 68.5 | 30.4x | 0.69x |
| 14b | 4 | 13,248 | 4/4 | 40/40 | 3.25 | 151.0 | 166.2 | 51.2x | 1.10x |
| 16b | 4 | 50,475 | 4/4 | 40/40 | 3.00 | 127.0 | 317.2 | 105.8x | 2.50x |
| **18b** | **4** | **193,038** | **4/4** | **40/40** | **3.00** | **158.2** | **593.5** | **197.8x** | **3.75x** |
| **20b** | **4** | **763,250** | **4/4** | **40/40** | **2.25** | **125.2** | **1,559.2** | **693.0x** | **12.45x** |
| **22b** | **4** | **3,062,922** | **4/4** | **40/40** | **3.50** | **209.5** | **3,169.2** | **905.5x** | **15.13x** |
| **OLS Slope** | **24** | — | **24/24** | **240/240** | **0.0295** | **0.0640** | **0.5317** (`24/24`) | — | — |

*All table metrics `[pcc:unverified]`. Trapdoor lifts remain strictly `O(2^t)` (`<= 16` prefixes, `2.25..3.50` mean valid curve lifts) while cold `W = 16` `<-1>`-Pollard $\rho$ grows as $\Theta(\sqrt{N})$ (`OLS = 0.5317`), opening a `905.5x` lift gap (`15.13x` raw EC ops) by `22b` `[pcc:unverified]`.*

---

## 4. Panel 2 & Panel 4: `EC-LCG` `S_3` Recovery (`O(1)`) vs Cold & `16`-Prefix-Seeded `W = 16` `<-1>`-Pollard $\rho$ (`28` Curves, `12b..18b`)

| Bits | Mean $N$ | `EC-LCG` `S_3` Rec | `EC-LCG` Pred | `S_3` Evals | `EC-LCG` EC Ops | Cold Rho Ops ($S$) | `16`-Prefix-Seeded Rho Ops ($S$) | Ratio Seeded/Cold |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 2,802 | 4/4 | 40/40 | 70.5 | 14.5 | 86.5 (`1.611`) | 56.9 (`1.091`) | 0.658x |
| 13b | 6,642 | 4/4 | 40/40 | 67.8 | 14.8 | 134.6 (`1.671`) | 136.8 (`1.673`) | 1.016x |
| 14b | 13,088 | 4/4 | 40/40 | 69.5 | 14.2 | 213.0 (`1.864`) | 216.4 (`1.922`) | 1.016x |
| 15b | 22,649 | 4/4 | 40/40 | 68.5 | 14.8 | 219.5 (`1.468`) | 247.0 (`1.628`) | 1.125x |
| 16b | 49,003 | 4/4 | 40/40 | 69.2 | 14.8 | 329.9 (`1.516`) | 324.7 (`1.477`) | 0.984x |
| 17b | 87,398 | 4/4 | 40/40 | 69.5 | 14.5 | 605.6 (`2.061`) | 493.2 (`1.670`) | 0.814x |
| **18b** | **173,598** | **4/4** | **40/40** | **67.5** | **14.8** | **636.5 (`1.518`)** | **566.8 (`1.355`)** | **0.891x** |
| **Total / OLS** | **28 curves** | **28/28** | **280/280** | **OLS `-0.0048`** | **OLS `0.0024`** | **`112/112`, OLS `0.5043` (`S=1.673`)** | **`112/112`, OLS `0.5279` (`S=1.545`)** | **`0.924x`, `Z = -0.977`** |

*All table metrics `[pcc:unverified]`. Two-sample Welch statistics across all `112` targets confirm full statistical parity between `eclcg_16prefix_seeded_rho` and `cold_pollard_rho_w16_neg` (`Welch Z(S) = -0.9773`, `Welch Z(log ops) = -0.6037`, both `|Z| < 2.0`), while `cold_dual_ec_no_trapdoor_probe` yields `0/28` recoveries `[pcc:unverified]`.*

---

## 5. Panel 3: Cold Backdoor-Free `Dual_EC` & `16`-State `EC-LCG` Prefix Zero-Leakage Audit (`56,000` Samples)

| Subpanel | Observable | Target | Samples | ROC-AUC | Null `Z_AUC` | Miller–Madow `MI_bc` (bits) | Cold Rec |
|---|---|---|---:|---:|---:|---:|---:|
| **3A Ctrl** | **Trapdoor `d` (`[d]R_1`)** | **`MSB(s_2)`** | **28,000** | **1.000000** | **+144.91** | **0.977120** | **28/28** |
| 3A Cold | `r1_norm` | `MSB(s_2)` | 28,000 | 0.495319 | -1.357 | 0.000000 | 0/28 |
| 3A Cold | `r1_norm` | `LSB(s_2)` | 28,000 | 0.500240 | +0.069 | 0.000012 | 0/28 |
| 3A Cold | `legendre_r1` | `MSB(s_2)` | 28,000 | 0.504138 | +1.199 | 0.000000 | 0/28 |
| 3A Cold | `s3_r1_xp_r2` | `MSB(r_2)` | 28,000 | 0.491653 | -2.418 | 0.000118 | 0/28 |
| 3A Cold | `quad_reg_cv` (OOS) | `MSB(s_2)` | 28,000 | 0.505480 | +1.588 | 0.000136 | 0/28 |
| 3A Cold | `quad_reg_cv` (OOS) | `LSB(s_2)` | 28,000 | 0.496340 | -1.061 | 0.000005 | 0/28 |
| 3B Cold | `sum_x_mod_p` (`L=16`) | `MSB(k_0)` | 28,000 | 0.497897 | -0.609 | 0.000000 | 0/28 |
| 3B Cold | `sum_x_mod_p` (`L=16`) | `LSB(k_0)` | 28,000 | 0.501211 | +0.351 | 0.000000 | 0/28 |
| 3B Cold | `sum_x_mod_p` (`L=16`) | `k_0 mod 3` | 28,000 | 0.504970 | +1.354 | 0.000000 | 0/28 |
| 3B Cold | `legendre_pattern` | `MSB(k_0)` | 28,000 | 0.498637 | -0.395 | 0.000000 | 0/28 |
| 3B Cold | `legendre_pattern` | `LSB(k_0)` | 28,000 | 0.508570 | +2.484 | 0.000181 | 0/28 |
| 3B Cold | `x_transition_signs` | `MSB(k_0)` | 28,000 | 0.496990 | -0.872 | 0.000000 | 0/28 |
| 3B Cold | `poly_features_cv` (OOS) | `MSB(k_0)` | 28,000 | 0.502767 | +0.802 | 0.000000 | 0/28 |
| 3B Cold | `poly_features_cv` (OOS) | `LSB(k_0)` | 28,000 | 0.497149 | -0.826 | 0.000000 | 0/28 |
| 3B Cold | `poly_features_cv` (OOS) | `k_0 mod 3` | 28,000 | 0.501807 | +0.492 | 0.000000 | 0/28 |

*All table metrics `[pcc:unverified]`. At `M = 28,000`, the binomial null standard error of ROC-AUC is `0.00345`; all `15` cold observables satisfy `|Z_AUC| < 2.5` and `MI_bc <= 0.000181 <= 0.0002` bits (`10/15` exactly `0.000000` bits) `[pcc:unverified]`.*

---

## 6. Panel 5: Zero-Dependency Lean 4 Formalization (`147` Public Theorems, `0 sorry`)

File: [DualEcTrapdoorEclcgWall.lean](file:///home/adamburan/work/wt-prime-dual-ec-trapdoor-eclcg-wall-20261225/research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/lean/DualEcTrapdoorEclcgWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, clean `lake build` in `3.23 s`, `147` unique public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Abelian Group `ℤ`-Module Algebra:** `nsmul_add`, `nsmul_mul`, `nsmul_comm`, `nsmul_mod_order`, `zsmul_add`, `zsmul_sub`, `zsmul_mul`, `zsmul_comm`, `zsmul_mod_order`, `zsmul_congr_mod`.
- **`Dual_EC_DRBG` Trapdoor Identity & Prediction Soundness:** `dual_ec_trapdoor_identity` (`P = [d]Q /\ R = [s]Q -> [d]R = [s]P`), `dual_ec_trapdoor_inv_mod_full` (`Q = [e]P /\ e*d ≡ 1 mod N -> [d]([s]Q) = [s]P`), `dual_ec_even_proj_sign_free` (`-R` lift invariance), `dual_ec_recover_s2_exact`, `dual_ec_future_states_exact`, `dual_ec_future_outputs_exact`, `dual_ec_trapdoor_unique_mod`.
- **Backdoor-Free `Dual_EC`-to-`CDH` Equivalence:** `dual_ec_oracle_solves_inv_cdh`, `dual_ec_oracle_solves_cdh_by_swap` (exact zero-inversion swap reduction `O X B Y = CDH(B, X, Y)`), `cdh_oracle_solves_dual_ec_on_base`, `cdh_additive_rerandomize`, `dual_ec_oracle_shift_rerandomize`, `dlog_solves_dual_ec`.
- **`EC-LCG` Linear-Shift, `L`-Prefix Redundancy & `S_3` Algebra:** `eclcgState_eq_add_nsmul` (`P_j = P_0 + [j]G`), `eclcgState_from_seed` (`[k_0 + j]G`), `eclcg_predict_all_from_pair`, `eclcg_prefix_reduces_to_single_ecdlp`, `eclcg_prefix_preserves_lower_bound`, `eclcg_prefix16_preserves_sqrt_lb`, `eclcg_seeded_rho_step_isomorphism`, `eclcgSum_closed_form`, `semaevS3_symm12`/`symm13`/`symm23`/`cyclic`, `semaevS3_discriminant_factor`, `weierstrass_add_vanishes_s3`, `weierstrass_sub_vanishes_s3`.
- **Truncation Candidate Counts & Complexity Separation:** `topCandidates_length` (`2^t`), `dual_ec_t4_candidate_count` (`16`), `lsbPairCandidates_length` (`2^(2t)`), `eclcg_t3_pair_candidate_count` (`64`), `dual_ec_backdoor_strictly_beats_sqrt`, `backdoor_speedup_exact_pow`, `p256_dual_ec_exponential_chasm` (`2^112`), `wave90c_dual_ec_eclcg_wall_master`.

---

## 7. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/EXP-PDEC-001.yaml
(cd research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/native && cargo clippy --all-targets -- -D warnings && timeout 15 cargo test --release)
(cd research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_dual_ec_trapdoor_eclcg_wall_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
