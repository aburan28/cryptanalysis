# Wave 89D Report: Silverman's `Xedni` Calculus, JKSSST Height Blowup, Generic Rank-`r` Independence Wall, & Mestre–Nagao Filtering on Cold Prime-Order `E(F_p)` (`PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225`)

- **Study ID:** `PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225` (`EXP-PXED-001`)
- **Branch:** `research/prime-silverman-xedni-height-rank-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T1138Z-prime-silverman-xedni-height-rank.json` (`commit_dirty: false`, `wall_s: 0.729 s`, raw `benchmarks/20261225-prime-silverman-xedni-height-rank/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/SilvermanXedniHeightRankWall.lean`, `leanprover/lean4:v4.34.1`, `133` theorems, `0 sorry`, `2.03 s` build, standard axioms `[propext, Quot.sound, Classical.choice]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 89D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed double JKSSST obstruction on cold prime-order `E(F_p)` alongside `100.0%` verified positive controls (`28/28` planted `37a1` `O(1)` recoveries and `3/3` monotonic Mestre–Nagao rank calibrations) `[pcc:unverified]`.**

1. **Positive Control A (Exact `4`-Point `Xedni` Lifter & Planted `37a1` `O(1)` Recovery):** Our zero-dependency `BigInt` general-Weierstrass `Xedni` `4`-point solver (exact Column Hermite Normal Form + 1D coefficient norm minimization) achieves **`280/280` (`100.0%`)** exact lift parity across `28` cold curves (`12b..18b`)—verifying both $E_{\text{lift}}(X_i, Y_i) = 0$ in $\mathbb{Z}$ for all $i=1..4$ and $E_{\text{lift}} \bmod p \equiv E(\mathbb{F}_p)$—and recovers **`28/28` (`100.0%`)** exact `[k_rec]G == Q` discrete logs on planted small-height dependent lifts from rank-`1` LMFDB `37a1` (`Y^2 = X^3 - 16X + 16`) with flat `O(1)` scaling (OLS `work_ops` slope **`0.0000`**, wall-time slope **`0.0010 [-0.0075, 0.0096]`**, `0.80..0.84 ms` per curve across `12b..18b`) `[pcc:unverified]`.
2. **Positive Control B (Exact Mestre–Nagao Sum Calibration):** Across all three prime bounds $B \in \{100, 250, 500\}$, our zero-dependency Mestre–Nagao sum $S(E, B) = \sum_{q \le B,\; q\text{ good}} (1 - (q-1)/\#E(\mathbb{F}_q)) \ln q = \sum_{q \le B,\; q\text{ good}} (-a_q + 2)/\#E(\mathbb{F}_q) \ln q$ (`max` identity error `6.66e-16`) strictly orders **`S(11a1) < S(37a1) < S(389a1) < S(5077a1)`** (`3/3` bounds, `100.0%`), climbing from `4.32` (`r = 0`) to `20.52` (`r = 3`) at `B = 500` `[pcc:unverified]`.
3. **Cold JKSSST Double Obstruction (`280` Cold `r = 4` Lifts + `28` LLL `r = 5` Lifts):**
   - **Height Explosion:** On cold prime-order `E(F_p)`, forcing `4` random centered lifts onto $E_{\text{lift}}/\mathbb{Q}$ explodes $\log_2(\max |a_i|)$ at OLS slope **`7.138 [6.802, 7.475]`** (`mean 5.93x` of $\log_2 p$, reaching `107.41` bits at `18b`) and $\log_2 |\Delta(E_{\text{lift}})|$ at OLS slope **`38.33 [36.27, 40.38]`** (`min 21.09x`, `mean 31.01x`, `max 37.42x >> 4.0`, reaching `566.34` bits at `18b`, versus constant `17.21` bits on planted `37a1`). Exact 5D LLL on `28` cold `r = 5` general plane-cubic lifts compresses coefficient bit-length by **`6.5x`** (`21.47x -> 3.29x` of $\log_2 p$), yet still explodes linearly in $b$ (OLS slope **`3.703 [3.416, 3.991]`**, $R^2 = 0.9643$) `[pcc:unverified]`.
   - **Multi-Prime Certified `Z`-Linear Independence (`0%` Cold Relations):** Across all `280` cold `Xedni` lifts and all `(7^4 - 1)/2 = 1,200` canonical nontrivial vectors $m \in [-3, 3]^4 \setminus \{0\}$ (`336,000` candidate relations total), reduction modulo `8` good auxiliary primes $q_1, \dots, q_8 \ge 101$ produces the geometric survivor cascade **`336,000 -> 3,252 -> 36 -> 1 -> 0 -> 0 -> 0 -> 0 -> 0`**, certifying **`0 / 336,000`** (`0/280` lifts, `0/28` curves) global Mordell–Weil relations (`rank(E_lift) >= 4` generically) `[pcc:unverified]`.
   - **Mestre–Nagao High-Rank Bias & Filtering Failure:** Every single cold `Xedni` lift (`280/280`, `100.0%`) has positive Mestre–Nagao sum `S(E_lift, 200)` with mean **`+14.54`** (`[+7.31, +22.40]`, pure Nagao **`+8.57`**), matching rank-`3` `5077a1` (`S(200) = +14.68`, Nagao `+8.60`) automatically just by containing `4` forced points. Filtering a `20`-lift pool (`560` exact lifts) per curve for minimum `S(E_lift, 200)` lowers the mean only to `~9.5` (still above rank-`1` `37a1` = `8.10`) and scanning `[-4, 4]^4 \ {0}` (`91,840` additional vectors) still yields **`0/28`** cold relations `[pcc:unverified]`.
4. **End-to-End Benchmarks & Lean 4 Certification:** Cycle-free `W = 16` negation Pollard $\rho$ (`cold_pollard_rho_w16_neg`) verifies **`112/112`** (`28 x 4`) cold ECDLP solves with `0` restarts, OLS step slope **`0.4981 [0.4205, 0.5757]`**, `720 B` RAM, and **`4.89 ms`** total wall time—winning all cold arms decisively against `0/28` for both cold `Xedni` arms. Core Lean 4 (`lean/SilvermanXedniHeightRankWall.lean`) machine-checks **`133` constructive theorems (`0 sorry`)** in `2.03 s` `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2 — Positive Controls

### 2.1 Panel 1: Exact `4`-Point `Xedni` Lifter & Planted `37a1` `O(1)` Control (`12b..18b`)

On all `28` prime-order reductions of `37a1_short: Y^2 = X^3 - 16X + 16` (`4` primes per bit-length `12..18`), feeding ONLY `(p, A mod p, B mod p, G, Q)` and the blinded tuples `{(P_i, u_i, v_i)}` of `(0,4), (4,4), (-4,4), (8,20)` into the exact `Xedni` `4`-point solver uniquely recovers $E_{\text{lift}}: Y^2 = X^3 - 16X + 16$, detects the exact global Mordell–Weil relations (`P_1 + P_2 + P_3 = O`, `2 P_2 + P_4 = O`, verified both modulo `8` good primes and exactly in $E_{\text{lift}}(\mathbb{Q})$), and recovers `[k_rec]G == Q` on **`28/28` (`100.0%`)** instances in constant time (`0.798..0.836 ms`/curve, OLS `work_ops` slope **`0.0000`**, OLS `wall_ms` slope **`0.0010`**) `[pcc:unverified]`.

### 2.2 Panel 2: Exact Mestre–Nagao Sum Calibration on LMFDB `r = 0, 1, 2, 3`

| Curve | Rank `r` | Minimal $\Delta$ | $S(E, 100)$ | $S(E, 200)$ | $S(E, 250)$ | $S(E, 500)$ | Nagao $S_{\text{Nagao}}(E, 500)$ `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`11a1`** | `0` | `-161,051` | `3.9802` | `4.7350` | `3.5745` | `4.3242` | `-4.3239` |
| **`37a1`** | `1` | `37` | `6.4968` | `8.0977` | `8.9529` | `8.5754` | `+0.3673` |
| **`389a1`** | `2` | `389` | `11.5694` | `12.2160` | `12.9850` | `14.4530` | `+6.3610` |
| **`5077a1`** | `3` | `5,077` | `13.5843` | `14.6798` | `16.0468` | `20.5184` | `+12.7705` |

Monotonicity `S(11a1) < S(37a1) < S(389a1) < S(5077a1)` holds strictly at **`3/3`** calibrated bounds (`B in {100, 250, 500}`) and at `B = 200`, with exact algebraic identity agreement `max |S - S_alt| = 6.66e-16` `[pcc:unverified]`.

---

## 3. Panel 3 — Cold Prime-Field `E(F_p)` JKSSST Double Obstruction (`28` Curves, `12b..18b`)

### 3.1 Per-Bit-Length Height Blowup, Mestre–Nagao Bias, & Pollard $\rho$ Scaling

| Bits `b` | Cold `r=4` `log2(max|a_i|)` | Cold `r=4` `log2|Delta|` | `log2|Delta|/log2 p` | `r=5` LLL `log2(max|c_k|)` (Unred.) | Cold Mean `S(200)` | Filtered Min `S(200)` | Cold Rel. | Rho Steps (`S = steps/sqrt(N)`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `65.43` | `339.60` | `29.52x` | `35.86` (`231.96`) | `14.25` | `9.58` | `0` | `109.2` (`2.017`) |
| `13b` | `71.44` | `370.59` | `29.45x` | `41.32` (`265.11`) | `14.68` | `10.91` | `0` | `136.7` (`1.740`) |
| `14b` | `78.72` | `410.44` | `30.43x` | `43.44` (`267.47`) | `14.33` | `8.46` | `0` | `232.3` (`2.129`) |
| `15b` | `87.78` | `462.04` | `31.66x` | `48.30` (`319.50`) | `15.54` | `9.31` | `0` | `399.6` (`2.492`) |
| `16b` | `94.80` | `499.83` | `31.82x` | `53.03` (`359.22`) | `14.76` | `10.55` | `0` | `516.1` (`2.204`) |
| `17b` | `101.57` | `528.72` | `32.03x` | `56.05` (`382.49`) | `14.55` | `8.96` | `0` | `592.9` (`1.920`) |
| `18b` | `107.41` | `566.34` | `32.12x` | `58.01` (`376.58`) | `13.63` | `9.16` | `0` | `827.1` (`1.848`) |

- **3A (Height Explosion Mechanism):** For cold points $(X_i, Y_i) \in (-p/2, p/2)^2$, the `3 x 4` integer congruence matrix $M_3$ has entries of scale $p^2$ and $p$, so its primitive kernel vector $v$ has components of scale $(p^4, p^4, p^5, p^5, p^6)$, forcing $a_6 \sim p^7$ (`OLS = 7.138 [6.802, 7.475]`) and $\Delta(E_{\text{lift}}) = -b_2^2 b_8 - 8 b_4^3 - 27 b_6^2 + 9 b_2 b_4 b_6 \sim p^{37}$ (`OLS = 38.33 [36.27, 40.38]`, `min 21.09x >> 4.0`). Even expanding to a 10-coefficient general plane cubic for `r = 5` points and running exact 5D LLL + Babai reduction (`28/28` verified exact vanishing and mod-$p$ congruence) compresses coefficients from `21.47x` to `3.29x` of $\log_2 p$ yet remains linearly exploding (`OLS = 3.703 [3.416, 3.991]`, $R^2 = 0.9643$) `[pcc:unverified]`.
- **3B (Multi-Prime Certified Independence):** Across `280` cold lifts $\times$ `1,200` canonical vectors in `[-3, 3]^4 \ {0}` (`336,000` candidates), survivors drop geometrically across good auxiliary primes $q_1, \dots, q_8 \ge 101$: **`336,000 -> 3,252 -> 36 -> 1 -> 0 -> 0 -> 0 -> 0 -> 0`**. Every single candidate vector is certified nonzero in $E_{\text{lift}}(\mathbb{Q})$ by at least one good-prime homomorphism (`0/336,000` survive), establishing generic `Z`-linear independence (`rank(E_lift) >= 4`) `[pcc:unverified]`.
- **3C (Mestre–Nagao Filtering Ineffectiveness):** Because $E_{\text{lift}}$ is constructed to pass through `4` generic rational points, its Frobenius traces $a_q$ are automatically biased negative (`mean S(200) = +14.54`, `100.0%` positive, `Nagao = +8.57`, matching rank-`3` `5077a1`). Selecting the lowest-$S(E_{\text{lift}}, 200)$ curve from `20` exact lifts per curve (`560` lifts total) reduces `S(200)` only to `~9.5`, and testing all `3,280` canonical vectors in `[-4, 4]^4 \ {0}` per filtered curve (`91,840` checks) still yields **`0/28`** cold relations `[pcc:unverified]`.

---

## 4. Panel 4 — Head-to-Head End-to-End Live Benchmarks (`28` Curves, `12b..18b`)

| Arm | Regime | Verified Recoveries | Scaling Slope (`OLS` `[95% CI]`) | Peak RAM | Total Wall (`ms`) `[pcc:unverified]` |
|---|---|---:|---|---:|---:|
| **`planted_xedni_dep_control`** | Planted `37a1` (`r = 1`) | **`28/28` (`100.0%`)** | `0.0000` ops (`0.0010` ms) — `O(1)` | `< 4 KiB` | `22.92` |
| **`cold_pollard_rho_w16_neg`** | Cold `E(F_p)` (`28 x 4`) | **`112/112` (`100.0%`)** | **`0.4981 [0.421, 0.576]`** steps (`0` restarts) | **`720 B`** | **`4.89`** |
| **`cold_xedni_4pt_probe`** | Cold `E(F_p)` (`280` lifts) | **`0/28` (`0.0%`)** | N/A (`0/336,000` relations) | `< 16 KiB` | `59.62` |
| **`cold_xedni_mestre_filtered_probe`** | Cold `E(F_p)` (`560` pool) | **`0/28` (`0.0%`)** | N/A (`0/91,840` filtered rels) | `< 32 KiB` | `55.98` |

*(Note: on `cold_pollard_rho_w16_neg`, full `ops30` including the fixed `W = 16` table-setup cost scales at `0.3476 [0.292, 0.403]` across `12..18b` because setup is `O(W)` constant overhead relative to `109` steps at `12b`, while pure walk steps scale at exact `0.4981 [0.421, 0.576]` matching $\Theta(\sqrt{N})$ `[pcc:unverified]`.)*

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`133` Theorems, `0 sorry`)

File: `lean/SilvermanXedniHeightRankWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`133` public theorems**, **`0 sorry`**, `2.03 s` build, `#print axioms` verified strictly within standard `[propext, Quot.sound, Classical.choice]`) `[pcc:unverified]`.

Key machine-checked theorem families:
- **`Xedni` Global-to-Mod-`p` Relation Soundness:** `xedniLinComb_eq_split`, `xedni_global_to_modp_recovery_sound`, `xedni_recovery_unique_mod_N`, `nat_bezout`, `coprime_exists_mod_inv`, `xedni_recovery_from_coprime`, and concrete `37a1` recovery corollaries `xedni_planted_37a1_collinear_recovery` and `xedni_double_rel_recovery` `[pcc:unverified]`.
- **Good-Prime Local-Obstruction Witness Soundness:** `hom_nsmulG`, `hom_zsmulG`, `hom_linCombG`, `good_prime_local_obstruction_witness` ($\operatorname{red}_q(x) \ne 0 \implies x \ne 0$), `good_prime_lincomb_obstruction`, `multi_prime_exists_witness_obstruction`, and `finite_box_multi_prime_certification` `[pcc:unverified]`.
- **`Z`-Linear Independence Zero-Relation Wall:** `zlinindep_zero_relation_all_zero`, `zlinindep_forces_sv_zero`, `zlinindep_gcd_sv_eq_N` ($\gcd(\sum m_i v_i, N) = N$), `zlinindep_not_coprime` ($\ne 1$ for $N > 1$), `zlinindep_no_mod_inv`, `zlinindep_zero_linear_equations_on_k`, `zlinindep_of_hom_image`, and `xedni_full_obstruction_summary` `[pcc:unverified]`.
- **General-Weierstrass Invariants & Weight-`12` Discriminant Scaling:** `b2_scale`, `b4_scale`, `b6_scale`, `b8_scale`, `c4_scale`, `c6_scale`, `disc_scale_weight12` ($\Delta(u a_1, u^2 a_2, u^3 a_3, u^4 a_4, u^6 a_6) = u^{12}\Delta$), `four_b8_eq_b2_b6_sub_b4_sq`, `weierstrass_1728_disc_eq_c4_cubed_sub_c6_sq` ($1728\Delta = c_4^3 - c_6^2$), `disc_short_weierstrass`, `disc_scale_height_lower_bound` ($|u| \ge 2^k \implies |\Delta_{\text{scaled}}| \ge 2^{12k}$), and exact concrete LMFDB verifications (`11a1`, `37a1`, `37a1_short`, `389a1`, `5077a1`, plus all `4` planted `37a1` points) `[pcc:unverified]`.
- **Congruence-Lift Residual & Mestre–Nagao Algebra:** `xedni_lift_residual_decomposition`, `xedni_lift_exact_implies_modp_on_curve`, `xedni_lift_kernel_invariance`, `mestre_num_eq_two_sub_aq`, `mestre_term_strict_mono_in_neg_aq`, `nagao_term_strict_mono_in_neg_aq`, and combinatorial box identities (`336,000` and `91,840`) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `280/280` exact lifts; `28/28` planted `37a1` `O(1)` (`OLS < 0.10`) | `280/280` exact parity; `28/28` verified, `ops OLS = 0.0000`, `ms OLS = 0.0010` | **Confirmed** `[pcc:unverified]` |
| **P2** | `S(11a1) < S(37a1) < S(389a1) < S(5077a1)` at `B in {100,250,500}` | Strictly monotonic at `3/3` bounds (`max` identity err `6.66e-16`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `r=4` coeff slope `[5.5, 8.0]`, `delta/log2 p >> 4.0` (`[28,40]`); `r=5` LLL slope `[3.0, 5.0]` | `r=4` coeff slope `7.138`, `delta` slope `38.33` (`min 21.09x`); `r=5` LLL slope `3.703` (`6.5x` cut) | **Confirmed** `[pcc:unverified]` |
| **P4** | `0/336,000` cold rels; `mean S(200) > 0`; `0/28` filtered (`91,840` checks) | `0/336,000` (`336000->3252->36->1->0`); `S(200) = +14.54` (`100% > 0`); `0/91,840` filtered (`0/28`) | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `W=16` rho (`OLS [0.42, 0.58]`, `< 2 KiB`), wins cold arms vs `0/28` Xedni | `112/112` (`0` restarts), steps OLS `0.4981 [0.421, 0.576]`, `720 B` RAM, `4.89 ms` vs `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s`, standard axioms | `133` theorems, `0 sorry`, `2.03 s` build, `[propext, Quot.sound, Classical.choice]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PXED-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/SilvermanXedniHeightRankWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1138Z-prime-silverman-xedni-height-rank.json`, `benchmarks/20261225-prime-silverman-xedni-height-rank/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave89d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
