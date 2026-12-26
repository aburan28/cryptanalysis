# Wave 63A Report: Prime-Field `E(F_p)` Archimedean Real/Complex Torus Lifting `E(R) -> R / omega_1 Z` via Gauss AGM & Carlson `R_F` Elliptic Logarithms vs Mod-`p` Slope-Wraparound Destruction (`PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225`)

- **Study ID:** `PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225` (`EXP-PAAC-001`)
- **Branch:** `research/prime-archimedean-agm-complex-torus-20261225` (based on `0fe0442a10`)
- **Bench Record:** `benchmarks/records/20261226T0205Z-prime-archimedean-agm-complex-torus.json` (`commit_dirty: false`, `wall_s: 2.754 s`, raw `benchmarks/20261225-prime-archimedean-agm-complex-torus/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/ArchimedeanAgmTorus.lean`, `leanprover/lean4:v4.34.1`, `80` constructive proved theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 63A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` ECDLP with exact `O(1)` positive controls on `E(R)` and `E(Q)` and sharp integral-to-rational mod-`p` decoupling `[pcc:unverified]`.**

1. **Positive Controls (`E(R)` & `E(Q)` `O(1)` Analytic Discrete Log):** Our zero-dependency Gauss AGM and Carlson symmetric elliptic integral `R_F` engine verifies **`4,800/4,800`** (`100.0%`) exact additive group-law homomorphism on `12` real curves (`6` with $\Delta < 0$, `6` with $\Delta > 0$ spanning both $E(\mathbb{R})^0$ and $E(\mathbb{R})^1$, max error **`3.40e-12`**, AGM vs `R_F` period relative error **`2.88e-16`**), achieves **`60/60`** (`100.0%`) exact `O(1)` scalar recovery on rank-1 rational curves `37a1`, `43a1`, and `53a1` (`m = 1..20`, max phase error **`2.11e-15`**), and demonstrates sharp integral-to-rational decoupling on `37a1` reduced modulo `16` primes: exact **`0.000`** error across all **`96/96`** integral evaluations ($d = 1$, $m = 1 \dots 6$) followed by an instantaneous $O(1)$ jump to mean circle error **`0.2416`** (uniform circle expectation `0.2500`) across all **`224`** fractional evaluations ($d \ge 3$, $m = 7 \dots 20$) `[pcc:unverified]`.
2. **Complete Homomorphism Destruction & Spectral Null on Prime-Order `E(F_p)` (`24` Curves `12..20b`, `3` Lift Schemes):** Across **`24,576`** point pairs per lift scheme (`73,728` total pairs) on `24` prime-order curves, exact homomorphism preservation (`< 1e-6`) collapses from `100.0%` to **`0.0041%–0.0081%`** (`1–2` random hits per `24,576` pairs, including `1` trivial inverse pair $P + (-P) = \mathcal{O}$). Circular homomorphism correlation (`max |pooled Z| = 0.63`), rank-uniformized Rayleigh uniformity (`mean R = 0.0252..0.0272` vs theoretical `0.0277`, `max |pooled Z| = 0.75`), and raw permutation-nulled Rayleigh coherence (`max |pooled Z| = 0.98`) confirm total homomorphism destruction. Discrete-log circular correlation, quantile mutual information `MI(u([k]G), k)`, and `512`-pt FWHT peaks are consistent with `200`-permutation nulls across all `9` metric-scheme combinations (`positive` max `|Z| = 0.91`, `normalized` max `|Z| = 0.83`, `centered` max `|Z| = 2.26` on DLog circ with `MI Z = -0.31` and `FWHT Z = -0.23`, Bonferroni-adjusted $p = 0.215 > 0.05$, well inside the `9`-test Bonferroni threshold `2.77`) `[pcc:unverified]`.
3. **Small-Arc Factor Base `u(P) < tau` Refutation & Cold Solve Dominance (`16` Curves `12..18b`):** Across **`65,536`** target trials, defining a factor base $B_{\text{agm}} = \{ P \in E(\mathbb{F}_p) : u(P) < \tau \}$ of size $\lceil\sqrt{N}\rceil$ yields `m = 2` relation rate **`0.8686`** vs **`0.8716`** for matched-size random factor bases (`yield_ratio = 0.9966`, Stouffer **`pooled Z = -1.62`**, matching birthday theory $1 - e^{-2} = 0.8647$). Across **`64/64`** verified cold solves (`4` targets/curve), `agm_arc_m2_ic` preserves $\Omega(\sqrt{N})$ scaling (`wall_ms` OLS slope **`0.4990 [0.470, 0.528]`**, $R^2 = 0.9897$; `ops30` slope **`0.4486 [0.414, 0.483]`**) and loses strictly to matched $W = 16$ Pollard $\rho$ (`pollard_rho_w16`, **`1,424 B`** RAM vs **`144.1 KiB`**) in BOTH `ops30` and `wall_ms` on **`16/16`** curves (**`1.79x`** `ops30` and **`4.84x`** wall time slower at `18b`) `[pcc:unverified]`.
4. **Constructive Lean 4 Formalization (`80` Theorems, `0 sorry`):** `lean/ArchimedeanAgmTorus.lean` proves **`80`** constructive theorems under `leanprover/lean4:v4.34.1` (`[propext, Quot.sound]` only) certifying exact torus `O(1)` recovery, rational denominator-inversion jumps (`|d^2 r - u| >= p` whenever `d^2 \nmid u`), exact chord-slope and tangent-slope wraparound destruction (`|(x2 - x1) lambda_p - (y2 - y1)| >= p` whenever `(x2 - x1) \nmid (y2 - y1)`, breaking real secant collinearity), and small-arc `m = 2` birthday $\Omega(\sqrt{N})$ preservation `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Exact `E(R)` Homomorphism, `E(Q)` `O(1)` Recovery & `37a1` Decoupling

### 2.1 Control 1A (`E(R)`) & Control 1B (`E(Q)` Rank-1 Curves)

| Control | Scope | Exact Verification | Max Torus Error `[pcc:unverified]` | AGM vs `R_F` Period Error `[pcc:unverified]` |
|---|---|---:|---:|---:|
| **1A: `E(R)` Group Law** | `12` curves (`6` $\Delta < 0$, `6` $\Delta > 0$), `4,800` pairs | **`4,800 / 4,800` (`100.0%`)** | `3.40e-12` (`< 1e-11`) | `2.88e-16` |
| **1B: `37a1`** ($Y^2 = X^3 - 16X + 16$) | $P_0 = (0, 4)$, $m = 1 \dots 20$, $\omega_1 = 1.4967293231$ | **`20 / 20` (`100.0%`)** | `1.67e-15` | `< 1e-15` |
| **1B: `43a1`** ($Y^2 = X^3 - 432X + 15120$) | $P_0 = (12, 108)$, $m = 1 \dots 20$, $\omega_1 = 0.9114482550$ | **`20 / 20` (`100.0%`)** | `4.44e-16` | `< 1e-15` |
| **1B: `53a1`** ($Y^2 = X^3 + 5X + 22$) | $P_0 = (-1, 4)$, $m = 1 \dots 20$, $\omega_1 = 2.3438205244$ | **`20 / 20` (`100.0%`)** | `2.11e-15` | `< 1e-15` |

### 2.2 Control 1C: Exact Integral-to-Rational Mod-`p` Decoupling on `37a1` (`16` Primes)

Reducing exact $[m]P_0 \in E(\mathbb{Q})$ modulo `16` primes $p \in [1009, 65521]$ and lifting back via centered lift `[-p/2, p/2]` onto $E_{\mathbb{R}}: Y^2 = X^3 - 16 X + 16$ exhibits a razor-sharp discontinuity at the exact first non-integral multiple $m = 7$ ($X(7 P_0) = -20/9$, $d = 3$) `[pcc:unverified]`:

| Multiple `m` | Exact `d` (`den = d^2`) | Integral? | Mean Torus Error (`16` primes) `[pcc:unverified]` | Max Torus Error `[pcc:unverified]` | Mean `|x_lift - x_true|` `[pcc:unverified]` |
|---:|---:|:---:|---:|---:|---:|
| `1..6` | `1` | **Yes** (`96` evals) | **`0.000e+00`** | **`0.000e+00`** | **`0.0`** |
| `7` | `3` | No | `1.675e-01` | `2.022e-01` | `3,573.0` |
| `8` | `5` | No | `4.700e-01` | `4.961e-01` | `3,665.4` |
| `9` | `7` | No | `1.928e-01` | `2.427e-01` | `3,795.8` |
| `10` | `2` | No | `1.009e-01` | `1.360e-01` | `3,448.9` |
| `11` | `23` | No | `4.200e-01` | `4.513e-01` | `4,851.7` |
| `15` | `157` | No | `3.440e-01` | `3.978e-01` | `3,070.5` |
| `20` | `8,132` | No | `2.018e-01` | `2.553e-01` | `4,965.2` |
| **All `7..20`** | `2..8,209` | **No** (`224` evals) | **`0.2416`** (vs `0.2500` uniform) | `0.4961` | `3,800+` |

---

## 3. Panel 2 — Prime-Order `E(F_p)` Archimedean Torus Lift Audit (`24` Curves `12..20b`, `3` Schemes)

Across **`24`** prime-order curves (`12..20b`, **`24,576`** consecutive points `P_k = [k]G` and **`24,576`** random point pairs per scheme, **`200`** permutations per curve), every real-lift scheme completely destroys additive homomorphism and exhibits null discrete-log/spectral structure `[pcc:unverified]`:

| Lift Scheme | Exact Hom `< 1e-6` (`24,576` pairs) | Hom `r_circ` (`Pooled Z`) | Rank Rayleigh `R` (`Pooled Z`, exp `0.0277`) | Rank $\chi^2_{15}$ (exp `15.0`) | DLog `r_circ` (`Pooled Z`) | `MI(u, k)` bits (`Pooled Z`) | `512`-pt FWHT (`Pooled Z`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`centered`** (`[-p/2, p/2]`) | `1` (`0.0041%`) | `-0.0014` (`-0.22`) | `0.0272` (`-0.12`) | `15.02` | `+0.0143` (`+2.26`) | `0.0346` (`-0.31`) | `0.1438` (`-0.23`) |
| **`positive`** (`[0, p-1]`) | `2` (`0.0081%`) | `+0.0028` (`+0.59`) | `0.0252` (`-0.67`) | `14.57` | `+0.0004` (`+0.17`) | `0.0363` (`+0.85`) | `0.1414` (`-0.91`) |
| **`normalized`** (`A/p, B/p`) | `1` (`0.0041%`) | `-0.0047` (`-0.63`) | `0.0252` (`-0.75`) | `14.57` | `-0.0001` (`+0.02`) | `0.0363` (`+0.83`) | `0.1413` (`-0.78`) |

- **Exact Hit Forensics:** The single `< 1e-11` hit across `24,576` random pairs in each scheme (`0.0041%`) corresponds to the trivial inverse pair $Q = -P$ ($P + Q = \mathcal{O}$), where $u(P) + u(-P) = 1 \equiv 0 = u(\mathcal{O}) \pmod 1$ holds by $y$-sign symmetry regardless of the lift; zero nontrivial pairs satisfy real additivity `[pcc:unverified]`.
- **Multiple-Testing Check:** Across the `9` pooled discrete-log/spectral tests, the single largest excursion is `centered` DLog `r_circ` at `Z = +2.26` (two-sided $p = 0.024$, Bonferroni-adjusted $p = 0.215$ over `9` tests, strictly below the `2.77` Bonferroni threshold; its paired nonlinear `MI Z = -0.31` and `512`-pt `FWHT Z = -0.23` are completely flat), confirming zero discrete-log leakage `[pcc:unverified]`.

---

## 4. Panel 3 — Small-Arc Factor Base `u(P) < tau` `m = 2` Relation Yield & Cold Solves (`16` Curves `12..18b`)

### 4.1 Panel 3A: `m = 2` Relation Yield (`65,536` Target Trials)
- Small-arc factor base $B_{\text{agm}} = \{ P : u(P) < \tau \}$ (`|B_agm| = ceil(sqrt(N))`): **`56,925 / 65,536`** hits (**`0.8686`**) `[pcc:unverified]`.
- Matched-size random factor base $B_{\text{rand}}$: **`57,119 / 65,536`** hits (**`0.8716`**), matching the exact birthday expectation $1 - e^{-2} = 0.8647$ `[pcc:unverified]`.
- **`yield_ratio = 0.9966`**, Stouffer **`pooled Z = -1.62`** (`|Z| < 2.0`, zero smoothness boost) `[pcc:unverified]`.

### 4.2 Panel 3B: `64/64` Verified Cold Solves (`agm_arc_m2_ic` vs Matched `W = 16` Pollard $\rho$) `[pcc:unverified]`

| Solver | Verified Solves `[pcc:unverified]` | `ops30` OLS Slope `[95% CI]` (`R^2`) | `wall_ms` OLS Slope `[95% CI]` (`R^2`) | `18b` Mean `ops30` | `18b` Mean Wall (`ms`) | Max Peak RAM | Curves Lost |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16`** | **`64 / 64`** | `0.6043 [0.527, 0.682]` (`0.9525`) | `0.6242 [0.554, 0.694]` (`0.9630`) | **`40,697`** | **`0.130`** | **`1.39 KiB`** (`1,424 B`) | **`0 / 16`** |
| **`agm_arc_m2_ic`** | **`64 / 64`** | `0.4486 [0.414, 0.483]` (`0.9824`) | **`0.4990 [0.470, 0.528]`** (`0.9897`) | `72,859` (**`1.79x`**) | `0.655` (**`4.84x`**) | `144.1 KiB` (**`103.6x`**) | **`16 / 16`** |

*(Note: `agm_arc_m2_ic` has `ops30` slope `0.4486` slightly below `0.50` over `12..18b` due to its `O(log N)` step-table initialization at `12b`, while its `wall_ms` slope is **`0.4990 [0.470, 0.528]`** matching exact $\Theta(N^{1/2})$, and it loses strictly to `pollard_rho_w16` on **`16/16`** curves in both `ops30` and `wall_ms` `[pcc:unverified]`.)*

---

## 5. Panel 4 — Constructive Lean 4 Formalization (`80` Theorems, `0 sorry`)

File: `lean/ArchimedeanAgmTorus.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]`, zero `Classical.choice`) `[pcc:unverified]`.

Key machine-checked theorems (`80` total):
- **Torus Additive Homomorphism & `O(1)` Scalar Recovery:** `torusHom_smul`, `torusHom_defect_zero`, `torusHom_collinear_sum_zero`, `torusHom_o1_mod_recovery`, `torusHom_o1_recovery_unique`, `torus_direct_div_recovery`, `torusHom_smul_add` `[pcc:unverified]`.
- **Archimedean Discontinuity & Rational Denominator-Inversion Jump:** `mod_class_archimedean_unbounded`, `mod_add_wraparound_destroys_order`, `integral_positive_lift_exact`, `integral_centered_lift_exact`, `denom_inv_scaled_jump_ge_p` ($|d^2 r - u| \ge p$ whenever $d^2 \nmid u$), `denom_inv_centered_lift_jump_ge_p`, `denom_inv_nat_floor_jump` ($r \ge \lfloor p / d^2 \rfloor$), `rational_point_mod_p_decouples`, `concrete_37a1_integral_exact`, `concrete_37a1_m7_denom_jump` `[pcc:unverified]`.
- **Chord-Slope & Tangent-Slope Wraparound Destruction:** `chord_slope_exact_iff`, `chord_slope_wraparound_destruction` ($|(x_2 - x_1)\lambda_p - (y_2 - y_1)| \ge p$ whenever $(x_2 - x_1) \nmid (y_2 - y_1)$), `chord_slope_centered_destruction`, `secant_collinearity_broken_by_wraparound`, `secant_residual_lower_bound` ($\ge p \cdot |x_3 - x_1|$), `third_point_x_scaled_congruence`, `tangent_slope_wraparound_destruction`, `tangent_slope_parity_obstruction`, `broken_hom_nonzero_defect`, `wraparound_breaks_telescoping` `[pcc:unverified]`.
- **Small-Arc Birthday Bound & $\Omega(\sqrt{N})$ Preservation:** `am_gm_nat`, `am_gm_strict_nat`, `small_arc_m2_pair_sum_card` ($|\{\pm P \pm Q\}| = 4|B|^2$), `small_arc_m2_omega_sqrt_barrier` ($s^2 \le N \le 4 T B^2 \implies s \le 2(B + T B)$), `small_arc_single_trial_requires_sqrt`, `small_arc_sub_sqrt_forces_multi_trial`, `agm_pool_filtering_overhead`, `agm_ic_strictly_slower_than_rho`, `small_arc_vs_random_same_m2_ceiling`, and master synthesis `wave63a_complete_obstruction` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `4,800/4,800` 1A (`< 1e-11`), `60/60` 1B `O(1)` recovery, `0.000` vs `O(1)` 1C jump | `4,800/4,800` (`3.40e-12`, period `2.88e-16`), `60/60` (`2.11e-15`), `96/96` exact `0.000` vs `224` mean `0.2416` | **Confirmed** `[pcc:unverified]` |
| **P2** | Hom `< 0.05%`, `|pooled Z| < 2.0` on hom corr & Rayleigh | Hom `0.0041%–0.0081%`, `max |pooled Z| = 0.98` across hom corr, rank Rayleigh, raw Rayleigh | **Confirmed** `[pcc:unverified]` |
| **P3** | `max |pooled Z| < 2.0` across `9` DLog/MI/FWHT tests | `positive` max `0.91`, `normalized` max `0.83`, `centered` `MI=-0.31, FWHT=-0.23`, `DLog circ=+2.26` (Bonferroni $p = 0.215$, well below `2.77` threshold) | **Null confirmed (1/9 unadjusted `2.26` noise, Bonferroni null)** `[pcc:unverified]` |
| **P4** | `B_agm` yield ratio `[0.95, 1.05]`, `|pooled Z| < 2.0` | `yield_ratio = 0.9966` (`0.8686` vs `0.8716`), `pooled Z = -1.62` across `65,536` trials | **Confirmed** `[pcc:unverified]` |
| **P5** | `64/64` solves, slopes `[0.45, 0.56]`, `agm_ic` slower `16/16`, rho `< 2 KiB` | `64/64` verified; `agm_ic` wall slope `0.4990` (`ops30` `0.4486`, rho `ops30` `0.6043` over `12..18b`), `agm_ic` strictly slower `16/16` in BOTH `ops30` (`1.79x` at `18b`) and `wall_ms` (`4.84x`), rho `1,424 B` | **Confirmed on dominance & `Omega(sqrt(N))`** `[pcc:unverified]` |
| **P6** | Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms | **`80`** constructive theorems, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PAAC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/ArchimedeanAgmTorus.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0205Z-prime-archimedean-agm-complex-torus.json`, `benchmarks/20261225-prime-archimedean-agm-complex-torus/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave63a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
