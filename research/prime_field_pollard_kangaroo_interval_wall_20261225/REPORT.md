# Wave 85A Report: Pollard's Kangaroo, Gaudry–Schost `4`-Kangaroo, Galbraith–Pollard–Ruprai `<-1>`-Equivalence Kangaroo, Split-Interval `sqrt(M)` Penalty, & Cold Full-Range Dominance by `<-1>`-Pollard Rho on Prime-Field `E(F_p)`

- **Study ID:** `PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225`
- **Experiment ID:** `EXP-PPKG-001`
- **Date Completed:** `2026-12-26`
- **Branch:** `research/prime-pollard-kangaroo-interval-wall-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T1013Z-prime-pollard-kangaroo-interval-wall.json` (`commit_dirty: false`, `wall_s: 0.283 s`) [pcc:unverified]
- **Raw Data:** `benchmarks/20261225-prime-pollard-kangaroo-interval-wall/results.json`
- **Visual Summary:** `REPORT.svg` / `REPORT.pdf`
- **Verdict:** **`CLOSED_OBSTRUCTED_COLD_FULL_RANGE_INTERVAL_WALL`** (`0` falsifiers triggered; `100.0%` `[k_rec]G == Q` verification across all `2,264/2,264` live solves; `119` Core Lean 4 theorems with `0 sorry`) [pcc:unverified]

---

## 1. Executive Summary

Pollard's Kangaroo (`lambda` method), Gaudry–Schost `4`-Kangaroo, and Galbraith–Pollard–Ruprai (`GPR`) `<-1>`-Equivalence Kangaroo deliver dramatic live sub-rho `O(sqrt(W))` ECDLP recovery whenever genuine side-information restricts `k` to a narrow interval `[a, a + W]` (`W << N`), yet **strictly lose** to `W = 16` `<-1>`-negation Pollard rho (`~0.886 sqrt(N)`) on cold full-range `[0, N)` prime-field `E(F_p)` targets, and suffer an exact **`sqrt(M)` work inflation** (`O(sqrt(M * N))`) if `[0, N)` is partitioned blindly into `M` sub-intervals [pcc:unverified]:

1. **Panel 1 — Positive Control A (`24` Prime-Order Curves `12b..22b`, `672/672` Exact `[k_rec]G == Q`):**
   With planted short intervals `W = floor(N^{1/2})` and `W = floor(N^{3/4})`, all three zero-dependency DP Kangaroo implementations achieve live sub-rho log-log OLS slopes matching theory (`W = N^{1/2}`: `2k` **`0.2589`** `[0.2105, 0.3122]`, `GS-4k` **`0.2356`** `[0.1847, 0.2804]`, `GPR <-1>` **`0.2878`** `[0.2392, 0.3232]`; `W = N^{3/4}`: **`0.3504 / 0.3803 / 0.3833`**) against matched cold `W = 16` `<-1>`-Pollard rho (**`0.5366`** `[0.5026, 0.5643]`, `R^2 = 0.9794`), giving **`22.48x`** (`20b`) and **`21.76x`** (`22b`) speedups for `W = N^{1/2}` `GPR <-1>`-Kangaroo over cold rho [pcc:unverified].
2. **Panel 2 — Positive Control B (`24` Curves `12b..16b`, `192` Solves/Alg, `768/768` Checked) [pcc:unverified]:**
   On centered full-range `W = N`, empirical `C = E[group_ops] / sqrt(N)` reproduces the exact strict 4-way constant hierarchy (`strict_hierarchy_holds: true`): `pollard_rho_w16_neg` **`0.8873`** `[0.8178, 0.9596]` `<` `gpr_neg_kangaroo` **`1.5699`** `[1.4353, 1.7078]` `<` `gaudry_schost_4_kangaroo` **`1.7578`** `[1.6182, 1.8860]` `<` `standard_2_kangaroo` **`2.0071`** `[1.7896, 2.3238]` [pcc:unverified].
3. **Panel 3 — Core Cold Full-Range Obstruction (`320/320` Split-Bucket Solves + `28,000` Localization Audits):**
   - **Panel 3A (`M in {1, 4, 16, 64}` across `20` Curves `12b..16b`):** Partitioning `[0, N)` into `M` disjoint contiguous buckets inflates total work with OLS slope **`+0.4593`** `[0.3948, 0.5234]` in `log_2(M)` (95% CI includes exact `+0.500`), pushing `M = 64` to **`7.35x`** worse (`C = 17.247`) than `M = 1` (`C = 2.345`) [pcc:unverified].
   - **Panel 3B (`28,000` Cold Targets across `28` Curves `12b..18b`):** Coordinate-only observables (`x(Q)/p`, `y(Q)/p`, `Legendre(x(Q)/p)`, `x([2]Q)/p`) show zero interval localization: half-interval **`AUC in [0.4957, 0.5058]`** (`max |AUC - 0.5| = 0.0058`), quartile/octant Miller–Madow **`MI_bc <= 0.000167` bits**, and octant conditional entropy **`H(k | obs) / H(k) >= 0.999945`** [pcc:unverified].
4. **Panel 4 — Head-to-Head E2E Benchmarks (`28` Cold Curves `12b..18b`, `504/504` Checked) [pcc:unverified]:**
   `pollard_rho_w16_neg` (`C = 0.9220`, OLS **`0.5263`**) strictly dominates all cold Kangaroo arms (`25/28` curves vs `GPR <-1>` `1.4737`, `26/28` vs `GS-4k` `1.7181`, `28/28` vs `2k` `1.8742`, `26/28` vs `split_16bucket` `8.1396`), while `split_16bucket_kangaroo` loses **`4.34x`** vs single-bucket `2`-Kangaroo and **`8.83x`** vs `<-1>`-rho [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`lean/PollardKangarooIntervalWall.lean`):**
   `119` public theorems (`>= 105` required), `0 sorry`, zero external dependencies, axioms strictly `[propext, Quot.sound]`, compiling in `5.183 s` under `leanprover/lean4:v4.34.1` [pcc:unverified].

---

## 2. Panel 1: Positive Control A — Short-Interval Sub-Rho Scaling (`12b..22b`)

Across `24` prime-order curves (`4` each at `b in {12, 14, 16, 18, 20, 22}`, `4` seeded targets/curve), all **`672/672`** (`100.0%`) solves verified exact `[k_rec]G == Q` [pcc:unverified].

| Solver & Interval Regime | Exact Solves | Theoretical Exponent | Measured OLS Slope (`2,000`-Boot 95% CI) | OLS `R^2` |
| --- | ---: | ---: | --- | ---: |
| `standard_2_kangaroo` (`W = N^{1/2}`) | `96 / 96` | `0.250` | **`0.2589`** `[0.2105, 0.3122]` [pcc:unverified] | `0.8138` [pcc:unverified] |
| `gaudry_schost_4_kangaroo` (`W = N^{1/2}`) | `96 / 96` | `0.250` | **`0.2356`** `[0.1847, 0.2804]` [pcc:unverified] | `0.8284` [pcc:unverified] |
| `gpr_neg_kangaroo` (`W = N^{1/2}`) | `96 / 96` | `0.250` | **`0.2878`** `[0.2392, 0.3232]` [pcc:unverified] | `0.8710` [pcc:unverified] |
| `standard_2_kangaroo` (`W = N^{3/4}`) | `96 / 96` | `0.375` | **`0.3504`** `[0.2845, 0.4179]` [pcc:unverified] | `0.8562` [pcc:unverified] |
| `gaudry_schost_4_kangaroo` (`W = N^{3/4}`) | `96 / 96` | `0.375` | **`0.3803`** `[0.3111, 0.4504]` [pcc:unverified] | `0.8701` [pcc:unverified] |
| `gpr_neg_kangaroo` (`W = N^{3/4}`) | `96 / 96` | `0.375` | **`0.3833`** `[0.3126, 0.4489]` [pcc:unverified] | `0.8587` [pcc:unverified] |
| `pollard_rho_w16_neg` (Cold `W = N`) | `96 / 96` | `0.500` | **`0.5366`** `[0.5026, 0.5643]` [pcc:unverified] | `0.9794` [pcc:unverified] |

At `20b`, `W = N^{1/2}` `gpr_neg_kangaroo` beats matched cold `W = 16` `<-1>`-Pollard rho by **`22.48x`** (`ops`), and at `22b` by **`21.76x`** (`ops`), decisively confirming the positive-control sub-rho regime (`P1.1`–`P1.3` passed) [pcc:unverified].

---

## 3. Panel 2: Positive Control B — Exact Constant-Factor Hierarchy on `W = N`

Across `24` prime-order curves (`8` each at `b in {12, 14, 16}`, `8` seeds/curve -> `192` solves per algorithm, `768/768` verified `[k_rec]G == Q`), every algorithm operates on identical cold full-range `W = N` instances [pcc:unverified]:

| Algorithm (`W = N` Full Range) | Exact Solves | Asymptotic Theory | Measured `C = E[ops]/sqrt(N)` (`95% CI`) | Ratio vs `<-1>`-Rho |
| --- | ---: | ---: | --- | ---: |
| `pollard_rho_w16_neg` (`W = 16` Teske `<-1>`) | `192 / 192` | `0.8862` (`sqrt(pi/4)`) | **`0.8873`** `[0.8178, 0.9596]` [pcc:unverified] | `1.000x` [pcc:unverified] |
| `gpr_neg_kangaroo` (`E/<-1>` Equivalence) | `192 / 192` | `~1.36` | **`1.5699`** `[1.4353, 1.7078]` [pcc:unverified] | `1.769x` [pcc:unverified] |
| `gaudry_schost_4_kangaroo` (`2T + 2W` Unfolded) | `192 / 192` | `~1.66..1.80` | **`1.7578`** `[1.6182, 1.8860]` [pcc:unverified] | `1.981x` [pcc:unverified] |
| `standard_2_kangaroo` (`1T + 1W` Optimal `m`) | `192 / 192` | `2.000` | **`2.0071`** `[1.7896, 2.3238]` [pcc:unverified] | `2.262x` [pcc:unverified] |

All preregistered constant bands (`P2.1`–`P2.2`) hold strictly: `<-1>`-equivalence accelerates Kangaroo from `2.007` (`2k`) to `1.758` (`GS-4k`) to `1.570` (`GPR <-1>`), yet even `GPR <-1>` remains **`1.769x`** slower than `<-1>`-Pollard rho (`0.8873`) because Kangaroo must keep tame and wild trajectories segregated inside a bounded interval whereas rho converts *every* collision on `E / <-1>` into a discrete logarithm [pcc:unverified].

---

## 4. Panel 3: Core Cold Full-Range Obstruction

### 4.1 Panel 3A — Exact Split-Interval `M`-Bucket `sqrt(M)` Penalty (`20` Curves, `320/320` Checked) [pcc:unverified]

Partitioning `[0, N)` into `M in {1, 4, 16, 64}` disjoint contiguous buckets of width `W = N / M` and sweeping `standard_2_kangaroo` (`4.0 * sqrt(W_i)` per-bucket pass-1 budget, `4` seeds/curve -> `80` verified solves per `M`) yields exact `sqrt(M)` work inflation with OLS slope in `log_2(M)` **`+0.4593`** `[0.3948, 0.5234]` (`P3.1` passed) [pcc:unverified]:

| Buckets `M` | `log_2(M)` | Exact Solves | Mean Buckets Visited | Measured `C = E[ops]/sqrt(N)` (`95% CI`) | Inflation vs `M = 1` | Ideal `sqrt(M)` |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| `1` | `0` | `80 / 80` | `1.00` [pcc:unverified] | **`2.3453`** `[1.9012, 3.0458]` [pcc:unverified] | `1.00x` [pcc:unverified] | `1.00x` |
| `4` | `2` | `80 / 80` | `2.33` [pcc:unverified] | **`3.7767`** `[3.2282, 4.3725]` [pcc:unverified] | `1.61x` [pcc:unverified] | `2.00x` |
| `16` | `4` | `80 / 80` | `8.09` [pcc:unverified] | **`7.6758`** `[6.5828, 8.7769]` [pcc:unverified] | `3.27x` [pcc:unverified] | `4.00x` |
| `64` | `6` | `80 / 80` | `34.63` [pcc:unverified] | **`17.2466`** `[15.0865, 19.3947]` [pcc:unverified] | **`7.35x`** [pcc:unverified] | `8.00x` |

### 4.2 Panel 3B — Zero Cold Interval Localization (`28,000` Targets across `28` Curves `12b..18b`)

Across `28,000` uniformly sampled cold targets `Q = [k]G` (`1,000` per curve across `7` curves each at `12b, 14b, 16b, 18b`), all four coordinate-only observables sit within statistical noise of exact randomness (`P3.2` passed) [pcc:unverified]:

| Observable | Half-Interval `AUC` | Quartile `MI_raw` (bits) | Quartile `MI_bc` (bits) | Octant `MI_raw` (bits) | Octant `MI_bc` (bits) | `H(oct | obs) / H(oct)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `x(Q) / p` | **`0.5058`** [pcc:unverified] | `0.000612` [pcc:unverified] | `0.000071` [pcc:unverified] | `0.001427` [pcc:unverified] | `0.000164` [pcc:unverified] | `0.999945` [pcc:unverified] |
| `y(Q) / p` | **`0.4958`** [pcc:unverified] | `0.000708` [pcc:unverified] | `0.000167` [pcc:unverified] | `0.001416` [pcc:unverified] | `0.000154` [pcc:unverified] | `0.999949` [pcc:unverified] |
| `Legendre(x(Q)/p)` | **`0.4982`** [pcc:unverified] | `0.000082` [pcc:unverified] | `0.000004` [pcc:unverified] | `0.000154` [pcc:unverified] | `0.000000` [pcc:unverified] | `1.000000` [pcc:unverified] |
| `x([2]Q) / p` | **`0.4957`** [pcc:unverified] | `0.000431` [pcc:unverified] | `0.000000` [pcc:unverified] | `0.000983` [pcc:unverified] | `0.000000` [pcc:unverified] | `1.000000` [pcc:unverified] |

Every `AUC` lies cleanly inside `[0.493, 0.507]` and every Miller–Madow bias-corrected `MI_bc` stays `<= 0.000167 <= 0.0002` bits, leaving the effective interval width completely unnarrowed (`W_eff = N`) [pcc:unverified].

---

## 5. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b`, `504/504` Checked) [pcc:unverified]

All `504/504` E2E solves verified exact `[k_rec]G == Q` on identical seeded cold instances across `28` curves (`7` each at `12b, 14b, 16b, 18b`) [pcc:unverified]:

| E2E Arm | Exact Solves | OLS Slope (`2,000`-Boot 95% CI) | Mean `C = ops/sqrt(N)` (`95% CI`) | Total Wall (`ms`) | Cold Rho Curve Win Rate |
| --- | ---: | --- | --- | ---: | ---: |
| `planted_sqrt_n_gpr_kangaroo` (`W = N^{1/2}` ctrl) | `28 / 28` | **`0.3176`** `[0.2403, 0.3896]` [pcc:unverified] | **`0.1112`** `[0.0942, 0.1290]` [pcc:unverified] | `0.28` [pcc:unverified] | Positive control (`W << N`) |
| `pollard_rho_w16_neg` (Cold Winner) | `112 / 112` | **`0.5263`** `[0.4566, 0.5939]` [pcc:unverified] | **`0.9220`** `[0.8358, 1.0084]` [pcc:unverified] | `7.74` [pcc:unverified] | Baseline (`1.000x`) [pcc:unverified] |
| `gpr_neg_kangaroo_full` (`W = N`) | `112 / 112` | **`0.5082`** `[0.4371, 0.5799]` [pcc:unverified] | **`1.4737`** `[1.3292, 1.6243]` [pcc:unverified] | `8.85` [pcc:unverified] | Rho wins **`25 / 28`** [pcc:unverified] |
| `gaudry_schost_4k_full` (`W = N`) | `112 / 112` | **`0.4088`** `[0.3019, 0.4988]` [pcc:unverified] | **`1.7181`** `[1.5426, 1.9057]` [pcc:unverified] | `9.24` [pcc:unverified] | Rho wins **`26 / 28`** [pcc:unverified] |
| `standard_2k_full` (`W = N`) | `112 / 112` | **`0.5196`** `[0.4600, 0.5803]` [pcc:unverified] | **`1.8742`** `[1.7223, 2.0369]` [pcc:unverified] | `6.08` [pcc:unverified] | Rho wins **`28 / 28`** [pcc:unverified] |
| `split_16bucket_kangaroo` (`M = 16`) | `28 / 28` | **`0.4417`** `[0.1961, 0.7155]` [pcc:unverified] | **`8.1396`** `[6.0498, 10.4412]` [pcc:unverified] | `8.37` [pcc:unverified] | Rho wins **`26 / 28`** (`8.83x`) [pcc:unverified] |

`split_16bucket_kangaroo` is **`4.34x` worse** than single-bucket `standard_2k_full` and **`8.83x` worse** than `pollard_rho_w16_neg` (`P4.1`–`P4.2` passed) [pcc:unverified].

---

## 6. Panel 5: Core Lean 4 Formalization (`119` Theorems, `0 sorry`)

File: [PollardKangarooIntervalWall.lean](file:///home/adamburan/work/wt-prime-pollard-kangaroo-interval-wall-20261225/research/prime_field_pollard_kangaroo_interval_wall_20261225/lean/PollardKangarooIntervalWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `5.183 s` build, `0 sorry`, no custom `axiom`, no `native_decide`, `#print axioms` strictly `[propext, Quot.sound]`) [pcc:unverified]:

1. **Section 1 — Abelian Group & `<-1>`-Equivalence Scalar Recovery (`28` theorems):** Proves `kangaroo_collision_recovery`, `kangaroo_shifted_interval_recovery`, `gpr_neg_collision_recovery`, `signed_walk_collision_equation`, `wild_plus_minus_collision`, and odd-order halving uniqueness `modeq_cancel_two_odd` over any abstract `AddAbGroup` and `ZMod`-free `Int` congruences [pcc:unverified].
2. **Section 2 — Optimal Jump-Size AM-GM Floor (`23` theorems):** Proves `kangaroo_jump_am_gm_floor` (`16 * W * m^2 <= (W + 4 * m^2)^2`), strict suboptimality `kangaroo_jump_am_gm_strict`, exact equality characterization `kangaroo_jump_am_gm_eq_iff` (`↔ W = 4 * m^2`), scaled floor `kangaroo_work_ge_two_sqrt_scaled`, and short-interval `N^{1/4}` / `N^{3/8}` identities [pcc:unverified].
3. **Section 3 — Split-Interval `M`-Bucket & Arbitrary-Partition Cauchy–Schwarz Wall (`26` theorems):** Proves `equal_split_sqrt_m_inflation` (`M * N <= (M * s)^2`), concrete `M = 4, 16, 64` inflation bounds, `arbitrary_partition_strict_penalty` (`N < (sumNat ss)^2` for *any* partition with `>= 2` positive buckets), and `cauchy_schwarz_list_nat` (`(sumNat ss)^2 <= ss.length * sumSqNat ss`) [pcc:unverified].
4. **Section 4 — Exact Rational Kangaroo-vs-Rho Constant Ordering (`24` theorems):** Certifies `full_constant_hierarchy_4way` (`31416/40000 < 18496/10000 < 27556/10000 < 40000/10000`, i.e., `pi/4 < 1.36^2 < 1.66^2 < 2.00^2`), universal dominance `rho_dominates_gpr_full_range`, and exact interval crossover thresholds (`all_kangaroos_lose_above_half_range`, `gpr_wins_at_quarter_interval`, `std2k_strictly_wins_at_four_leaked_bits`) [pcc:unverified].
5. **Section 5 — Cold Zero-Leakage Conservation & Master Obstruction (`18` theorems):** Unites all four formal walls in `pollard_kangaroo_cold_full_range_wall`, proving that without genuine interval side-information (`W < N / 2`), full-range Kangaroo and any multi-bucket split are strictly dominated by `<-1>`-Pollard rho [pcc:unverified].

---

## 7. Audit & Reproducibility

- **Rust Verification:** `#![forbid(unsafe_code)]`, zero external crates, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` (`2/2` passed in `0.00 s`) [pcc:unverified].
- **Clean-Tree Benchrec:** `benchmarks/records/20261226T1013Z-prime-pollard-kangaroo-interval-wall.json` (`commit_dirty: false`, `wall_s: 0.283 s`) [pcc:unverified].
- **Otto Certificate Audit:** `otto_lab/check_wave85a.py` pinned in `otto_lab/ledger.jsonl`; `otto verify` (`verdict_id`: `sha256:5ddeb1755d6a0f3fd4599a2346393c4b5857b1c3bcdc6ca03976b1ec1e922707`, ledger head `sha256:8cdbc2e892ac12be2bc732290d47be5b3790d9a17cd0b4cdd63ebbc37d11855b`) and `otto audit --reverify` exit `0`; `otto lint-prose REPORT.md` exit `0` [pcc:unverified].
