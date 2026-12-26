# Wave 96A Report: Marsaglia Hyperplane Collapse, Coveyou–MacPherson Spectral Test & Weyl–Koksma–Hlawka Discrepancy vs Prime-Order `E(F_p)` (`PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225`)

- **Study ID:** `PRIME-MARSAGLIA-HYPERPLANE-WEYL-DISCREPANCY-SPECTRAL-EC-20261225` (`EXP-PVDC-001`)
- **Branch:** `research/prime-marsaglia-weyl-discrepancy-ec-20261225` (base commit `0f676a343`)
- **Bench Record:** `benchmarks/records/20261226T1327Z-prime-marsaglia-weyl-discrepancy-ec.json` (`commit_dirty: false`, `wall_s: 0.182 s`, raw `benchmarks/20261225-prime-marsaglia-weyl-discrepancy-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/MarsagliaWeylDiscrepancyEcWall.lean`, `leanprover/lean4:v4.34.1`, `140` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 96A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed equidistribution and $\Omega(\sqrt{N})$ cryptographic wall on prime-order `E(F_p)` despite `100.0%` exact algebraic Semaev `S_3` curve incidence, sharply separated from `100.0%` Marsaglia hyperplane collapse on `LCG` and `F_p^+` positive controls `[pcc:unverified]`.**

1. **Panel 1 — Marsaglia & Spectral Positive Control A (`24` Primes `12b..22b`):** Both additive $\mathbb{F}_p^+$ progressions and Linear Congruential Generators (`LCG`, small $a \in [2, 8]$ and full-range random $a$) suffer **`24/24` (`100.0%`)** exact Marsaglia hyperplane collapse with unit-modulus dual-lattice Weyl phase coherence **`|W(v*)| = 1.000000`** (`24/24` across all three families), severe 2D `16x16` grid collapse (`12.3%` occupancy / $\chi^2 = 9,937.19$ for $\mathbb{F}_p^+$; `32.6%` / $\chi^2 = 3,165.76$ for small-$a$ `LCG`), and **`24/24` (`100.0%`)** exact $O(1)$ key/parameter recovery (OLS `ops30` slope **`0.0000`**, `31..32 ops30`) `[pcc:unverified]`.
2. **Panel 2 — Exact Algebraic `S_3` Curve-Incidence Positive Control B (`28` Cold Curves `12b..18b`):** Across **`28,000`** consecutive elliptic-curve pairs `(x([k]G), x([k+1]G))`, the third Semaev summation polynomial vanishes **`28,000/28,000` (`100.0%`)** (`S_3(x([k]G), x([k+1]G), x(G)) == 0 (mod p)`), and exact $O(1)$ quadratic root extraction from `(x(Q), x(G))` alone (without `k`) recovers `{x([k-1]G), x([k+1]G)}` **`28,000/28,000` (`100.0%`)** `[pcc:unverified]`.
3. **Panel 3 — Weyl–Koksma–Hlawka Equidistribution & Marsaglia Non-Existence Wall (`28` Cold Curves `12b..18b`):** Despite `100.0%` exact `S_3` algebraic incidence, mod-$p$ wrap-around of the nonlinear degree-`2` curve completely equidistributes `(x([k]G)/p, x([k+1]G)/p)` in $[0, 1)^2$:
   - **3A (1D/2D Discrepancy & Grid Occupancy):** Mean 1D star discrepancy $D_M^*(1\mathrm{D}) = \mathbf{0.0253 \pm 0.0076}$ (max `0.0443 < 0.0515` KS $\alpha = 0.01$ critical value; uniform mean `0.0274`), `8x8` occupancy **`100.0%`** (`28/28` curves, mean $\chi^2 = 62.41$ vs `df = 63`), `16x16` occupancy **`98.16%`** (min `95.70%`, matching Poisson `97.99%`, mean $\chi^2 = 251.02$ vs `df = 255`), and `0/28` Marsaglia-line clustering `[pcc:unverified]`.
   - **3B (2D & 3D Dual-Lattice Weyl Audit):** Across all `288` 2D vectors (`[-8, 8]^2 \ {0}`) and `728` 3D vectors (`[-4, 4]^3 \ {0}`), **`0/28` cold curves** show any Marsaglia hyperplane peak: 2D `max |W(h)| = 0.0730 +- 0.0111` (global max `0.1013`, **`83.64 sigma`** below `1.0000`) and 3D `max |W(h)| = 0.0784 +- 0.0091` (global max `0.1049`, **`101.44 sigma`** below `1.0000`) `[pcc:unverified]`.
   - **3C (Pure-`(G, Q)` Simulation & Zero `k`-Leakage):** Forward `S_3` chains `(x(Q), x(Q+G), x(Q+2G))` are **`28,000/28,000` (`100.0%`)** deterministically simulated from `(G, Q)` alone (`0` dependence on `k` beyond `Q`), with pooled ROC-`AUC = 0.4985` (`k >= N/2`) / `0.4991` (`k mod 2`) and bias-corrected mutual information **`MI_bc = 0.000055` bits** (2D) / **`0.000201` bits** (3D) `[pcc:unverified]`.
4. **Panel 4 — End-to-End Live Benchmarks:** `fp_plus_1output_o1_control` (`24/24`, `31 ops30`, OLS `0.0000`) and `lcg_spectral_3output_o1_control` (`24/24`, `32 ops30`, OLS `0.0000`) solve in $O(1)$; `cold_ec_pollard_rho_w16_neg` verifies **`112/112`** solves (`28` curves $\times$ `4` targets, OLS `ops30` slope **`0.5165 [0.424, 0.609]`**, `640 B` $O(1)$ RAM, `2` restarts); BOTH `cold_ec_marsaglia_spectral_probe` (**`0/28`**) and `cold_ec_s3_orbit_extrapolation_probe` (**`0/28`**, despite **`1,556/1,556` = `100.0%`** exact `S_3` orbit steps!) solve zero cold keys `[pcc:unverified]`.
5. **Panel 5 — Core Lean 4 Certification:** `lean/MarsagliaWeylDiscrepancyEcWall.lean` proves **`140`** public constructive theorems (`0 sorry`, zero external dependencies, standard axioms `[propext, Quot.sound]` only) certifying Marsaglia's hyperplane collapse, Semaev `S_3` symmetry/Vieta/discriminant factorization `16 y_1^2 y_2^2` and pure-`(G, Q)` orbit simulatability, discrete Parseval/chi-square occupancy walls, and $\Omega(\sqrt{N})$ + `2^{256}` `secp256k1` bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Marsaglia Hyperplane & Spectral Positive Control A (`24` Primes `12b..22b`)

All `24` synthetic primes across `12b..22b` were evaluated on `M = 1,000` consecutive outputs for $\mathbb{F}_p^+$, small-$a$ `LCG` ($a \in [2, 8]$), and random-$a$ `LCG` ($a \in [18, p-2]$, using Gauss–Lagrange 2D reduction on the dual lattice $\Lambda^* = \mathbb{Z}(p, 0) + \mathbb{Z}(-a, 1)$) `[pcc:unverified]`.

| Prime Bits | Modulus `p` | `F_p^+` `|W(-1,1)|` | `F_p^+` `16x16` Occ / $\chi^2$ | `LCG` Small `a` | `LCG` `|W(-a,1)|` | `LCG` `16x16` Occ / $\chi^2$ | `LCG` Rand `||v_short*|| / sqrt(p)` | `LCG` Rand `|W(v*)|` | Recovery `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `12b` | `3,607` | `1.000000` | `12.5%` / `12,387` | `7` | `1.000000` | `49.6%` / `1,361` | `0.8976` | `1.000000` | `3/3` (`O(1)`) |
| `15b` | `17,471` | `1.000000` | `12.5%` / `12,580` | `6` | `1.000000` | `43.8%` / `1,669` | `0.7263` | `1.000000` | `3/3` (`O(1)`) |
| `18b` | `149,077` | `1.000000` | `12.5%` / `8,789` | `8` | `1.000000` | `56.2%` / `1,117` | `0.6920` | `1.000000` | `3/3` (`O(1)`) |
| `21b` | `1,714,507` | `1.000000` | `12.5%` / `9,259` | `4` | `1.000000` | `31.2%` / `2,854` | `0.4382` | `1.000000` | `3/3` (`O(1)`) |
| `22b` | `4,161,221` | `1.000000` | `12.5%` / `8,642` | `3` | `1.000000` | `25.0%` / `3,661` | `0.7392` | `1.000000` | `3/3` (`O(1)`) |
| **All `24`** | **`12..22b`** | **`1.000000`** | **`12.3%` / `9,937`** | **`2..8`** | **`1.000000`** | **`32.6%` / `3,166`** | **`<= 1.075`** | **`1.000000`** | **`72/72` (`100%`)** |

---

## 3. Panels 2 & 3 — Exact `S_3` Incidence vs Cold `E(F_p)` Equidistribution (`28` Curves `12b..18b`)

Across all `28` cold non-anomalous prime-order curves (`12b..18b`, `1,000` consecutive pairs per curve = `28,000` pairs), exact algebraic incidence `S_3(x([k]G), x([k+1]G), x(G)) == 0 (mod p)` and $O(1)$ quadratic root recovery hold `100.0%` (`28,000/28,000`), yet every geometric, spectral, and information-theoretic diagnostic matches uniform i.i.d. points on $[0, 1)^2$ `[pcc:unverified]`:

| Metric (`28` Cold Curves, `M = 1,000`) | Observed Value `[pcc:unverified]` | Uniform / Random Null | Control (`F_p^+` / `LCG`) | Diagnosis |
|---|---:|---:|---:|---|
| Panel 2 `S_3 == 0 (mod p)` incidence | **`28,000 / 28,000` (`100.0%`)** | `~1/p` | N/A (linear) | Exact 1D algebraic curve holds universally |
| Panel 2 `O(1)` `S_3` root prediction | **`28,000 / 28,000` (`100.0%`)** | `0%` | `100.0%` (linear) | Recovers `{x(Q-G), x(Q+G)}` blind to `k` |
| Panel 3A 1D star discrepancy $D_M^*(1\mathrm{D})$ | **`0.0253 ± 0.0076`** (max `0.0443`) | `0.0274` ($\alpha = 0.01$: `0.0515`) | `0.01..0.49` | Exact uniform 1D equidistribution |
| Panel 3A 2D `8x8` occupancy / $\chi^2$ | **`100.0%`** / **`62.41`** | `100.0%` / `df = 63` | Collapsed | Zero hyperplane voids |
| Panel 3A 2D `16x16` occupancy / $\chi^2$ | **`98.16%`** (min `95.70%`) / **`251.02`** | `97.99%` / `df = 255` | `12.3%` / `9,937`; `32.6%` / `3,166` | Exact Poisson uniform occupancy |
| Panel 3B 2D Weyl `max |W(h)|` (`288` vecs) | **`0.0730 ± 0.0111`** (max `0.1013`) | `~0.0745` Rayleigh | **`1.000000`** (`83.64 σ`) | **`0/28`** Marsaglia peaks |
| Panel 3B 3D Weyl `max |W(h)|` (`728` vecs) | **`0.0784 ± 0.0091`** (max `0.1049`) | `~0.0805` Rayleigh | **`1.000000`** (`101.44 σ`) | **`0/28`** Marsaglia peaks |
| Panel 3C pure-`(G, Q)` chain simulation | **`28,000 / 28,000` (`100.0%`)** | `100.0%` (deterministic) | `100.0%` | Zero dependence on `k` beyond `Q` |
| Panel 3C pooled `AUC` (`high` / `LSB`) | **`0.4985`** / **`0.4991`** | `0.5000` | `1.0000` | Pure chance scalar discrimination |
| Panel 3C pooled `MI_bc` (`2D` / `3D`) | **`0.000055`** / **`0.000201` bits** | `0.0000` bits | Full key bits | Zero mutual information with `k` |

**Why `100.0%` `S_3` incidence creates zero Marsaglia clustering:** A linear relation $-a x_n + x_{n+1} \equiv c \pmod p$ has degree `1`, so lifting to $\mathbb{R}^2$ produces only $\le a + 1$ parallel hyperplanes with constant dual phase $e^{2\pi i (-a x_n + x_{n+1})/p} = e^{2\pi i c/p}$ (`|W(-a, 1)| = 1.0000`). In contrast, $S_3(x_k, x_{k+1}, x_G) \equiv 0 \pmod p$ is a **nonlinear** degree-`2` affine curve (genus `1`, double cover of $\mathbb{P}^1$), so its mod-$p$ wrap-around wraps non-linearly across $[0, 1)^2$ with Bombieri–Weil exponential-sum cancellation $O(p^{-1/2})$ (empirical `max |W| ~ 0.073` at $M = 1,000$ matches the exact random Rayleigh floor `0.0745`), leaving all `288` 2D and `728` 3D dual modes purely flat `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Live Benchmarks

| Method | Instances | Verified Solves | OLS `ops30` Slope `[95% CI]` | Peak RAM | Notes `[pcc:unverified]` |
|---|---:|---:|---:|---:|---|
| **`fp_plus_1output_o1_control`** | `24` (`12..22b`) | **`24 / 24`** | **`0.0000`** `[0.000, 0.000]` | `< 64 B` | Exact `31 ops30` (`1` inv + `1` mul) |
| **`lcg_spectral_3output_o1_control`** | `24` (`12..22b`) | **`24 / 24`** | **`0.0000`** `[0.000, 0.000]` | `< 64 B` | Exact `32 ops30` (`1` inv + `2` mul) |
| **`cold_ec_pollard_rho_w16_neg`** | `112` (`28 x 4`) | **`112 / 112`** | **`0.5165`** `[0.424, 0.609]` | **`640 B`** | `O(sqrt(N))`, `steps` slope `0.5235`, `2` restarts |
| **`cold_ec_marsaglia_spectral_probe`** | `28` (`12..18b`) | **`0 / 28`** | N/A (wall) | `~140 KiB` | `max |W| = 0.1049 << 0.50` across `1,016` vecs |
| **`cold_ec_s3_orbit_extrapolation_probe`** | `28` (`12..18b`) | **`0 / 28`** | N/A (wall) | `< 1 KiB` | `1,556/1,556` (`100%`) exact `S_3` steps; zero `k`-signal |

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`140` Public Theorems, `0 sorry`)

File: `lean/MarsagliaWeylDiscrepancyEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `140` public constructive `theorem` declarations, `0 sorry`, zero custom axioms, zero `native_decide`, `#print axioms` audited across **all `140/140` theorems** strictly within `[propext, Quot.sound]`!) `[pcc:unverified]`:
1. **Section 1 (Thms 1–24 — Exact Marsaglia Hyperplane Theorem for `LCG` & `F_p^+`):** `lcg_hyperplane_int_lift` (`(-a) x_n + x_{n+1} = c + m p`), `lcg_hyperplane_mod_const`, `lcg_dual_lattice_const_phase`, `lcg_three_output_diff_mod`, `lcg_annihilator_three_term_mod`, `lcg_two_step_hyperplane_mod`, `lcg_hyperplane_index_range` (`<= a + 1` lines in `[0, p)^2`), `fp_plus_hyperplane_int_lift` (`v* = (-1, 1)`), and `fp_plus_at_most_two_lines` `[pcc:unverified]`.
2. **Section 2 (Thms 25–44 — Abstract `FieldLike F` & Exact `O(1)` Recovery):** `fp_plus_field_o1_recovery`, `fp_plus_field_o1_unique`, `lcg_field_diff_cancels_c`, `lcg_field_three_output_a_recovery`, `lcg_field_three_output_c_recovery`, and `lcg_field_three_output_unique` `[pcc:unverified]`.
3. **Section 3 (Thms 45–72 — Semaev `S_3` Symmetry, Discriminant `16 y_1^2 y_2^2` & Pure-`(G, Q)` Orbit Simulatability):** `semaevS3_eq_elem_symm`, `semaevS3_symm_12`/`23`/`13`, `semaevS3_reduced_disc_factorization` (`b_half^2 - c2*c0 = 4 f(x1) f(x2)`), `semaevS3_full_disc_factorization` (`16 f(x1) f(x2)`), `semaevS3_disc_is_square_on_curve` (`(4 y1 y2)^2`), `semaevS3_vieta_sum_weierstrass`, `semaevS3_vieta_prod_weierstrass`, `semaevS3_exact_zero_at_add`, `semaevS3_exact_zero_at_sub`, and `s3_orbit_sim_matches_true` + `s3_orbit_sim_k_independent` (proving `x(Q + [n]G)` is constructively simulated in `O(n)` from `(G, Q)` alone without `k`) `[pcc:unverified]`.
4. **Section 4 (Thms 73–96 — Discrete Parseval & Complex Gaussian Weyl Sums):** `cint_normSq_mul`, `cint_cauchy_schwarz`, `weyl_parseval_list_energy`, `weyl_const_phase_normSq` (`|sum u|^2 = M^2 |u|^2` -> `|W(v*)| = 1`), `weyl_cauchy_schwarz_list`, `weyl_unit_modulus_upper_bound`, and `parseval_indicator_conservation` (`M^2 + M(p-M) = Mp`) `[pcc:unverified]`.
5. **Section 5 (Thms 97–116 — Grid Chi-Square Collapse & Discrepancy Walls):** `grid_counts_cauchy_schwarz`, `grid_chi2_collapse_lower_bound` ($\chi^2 \ge M(C - K)/K$), `grid_uniform_zero_chi2`, `grid_fp_plus_16x16_chi2_floor`, `star_disc_1d_single_point_lower`, `star_disc_1d_two_point_lower`, `weyl_2d_box_count_8` (`288`), and `weyl_3d_box_count_4` (`728`) `[pcc:unverified]`.
6. **Section 6 (Thms 117–140 — `Omega(sqrt(N))` Wall & `2^{256}` `secp256k1` Certification):** `am_gm_nat`, `ecdlp_omega_sqrt_wall`, `ecdlp_sub_sqrt_strict_penalty`, `birthday_pairs_lt_N`, `s3_orbit_misses_cold_target`, `s3_quarter_orbit_uncovered`, `secp256k1_hasse_trace_bound`, `secp256k1_bsgs_wall_2_128` (`secp256k1N <= B*M -> 2^128 <= B + M`), and `secp256k1_s3_orbit_negligible` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` `F_p^+` & `LCG` `|W(v*)| = 1.0000`, grid collapse, `O(1)` recovery `[-0.02, 0.02]` | `24/24` all 3 families `|W| = 1.000000`; `16x16` occ `12.3%`/`32.6%`; `O(1)` slope `0.0000` | **Confirmed** `[pcc:unverified]` |
| **P2** | `28,000/28,000` `S_3 == 0 (mod p)` & `O(1)` quadratic root recovery | `28,000/28,000` (`100.0%`) both incidence & quadratic roots | **Confirmed** `[pcc:unverified]` |
| **P3** | `28/28` cold curves uniform `D1* in [0.020, 0.040]`, `occ8 >= 95%`, `occ16 >= 90%`, `0/28` peaks (`> 25 sigma`) | `D1* = 0.0253`, `occ8 = 100.0%`, `occ16 = 98.16%` (min `95.70%`), `0/28` peaks (`83.6 σ` 2D / `101.4 σ` 3D) | **Confirmed** `[pcc:unverified]` |
| **P4** | `28,000/28,000` pure-`(G, Q)` sim, `AUC in [0.48, 0.52]`, `MI_bc < 0.005` bits | `28,000/28,000` sim, `AUC = 0.4985` / `0.4991`, `MI_bc = 0.000055` / `0.000201` bits | **Confirmed** `[pcc:unverified]` |
| **P5** | Controls `O(1)` `24/24`, rho `112/112` `[0.44, 0.56]` `< 2 KiB`, cold probes `0/28` | Controls `24/24` `0.0000`, rho `112/112` `0.5165` (`640 B`), spectral `0/28`, `S_3` orbit `0/28` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 120` public thms, `0 sorry`, `[propext, Quot.sound]` only | `140` public thms, `0 sorry`, `[propext, Quot.sound]` only across `140/140` | **Confirmed** `[pcc:unverified]` |
