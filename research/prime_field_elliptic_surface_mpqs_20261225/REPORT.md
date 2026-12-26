# Wave 53A Report: High-Rank Elliptic-Surface `E(F_p(t))` Specializations & Elliptic-MPQS Parametric Sieve Obstruction Audit (`PRIME-ELLIPTIC-SURFACE-MPQS-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-SURFACE-MPQS-20261225` (`EXP-PESM-001`)
- **Branch:** `research/prime-elliptic-surface-mpqs-20261225`
- **Benchrec Record:** [20261225T1942Z-prime-elliptic-surface-mpqs.json](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/benchmarks/records/20261225T1942Z-prime-elliptic-surface-mpqs.json) (`commit_dirty: false`, wall time `18.992 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/benchmarks/20261225-prime-elliptic-surface-mpqs/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [EllipticSurfaceMpqsAudit.lean](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/lean/EllipticSurfaceMpqsAudit.lean) (`59` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Both classic number-theoretic relation-harvesting mechanisms — (1) specializing an explicit high-rank Mestre elliptic surface $E(\mathbb{Q}(t)) \to E_{t_0}(\mathbb{F}_p)$ with known rational sections and (2) sieving MPQS-style parametric polynomials $x = g(t)$ and quadratic curve cuts $y = a x^2 + b x + c$ on prime-order $E(\mathbb{F}_p)$ — yield **clean, decisive negative results** for sub-$\sqrt{N}$ prime-field ECDLP, sharply separated from calibrated live positive controls `[pcc:unverified]`:

1. **Panel 1 (Mestre Degree-8 Elliptic Surface Specializations — `32` prime-order curves, `12..18b` `[pcc:unverified]`):**
   - **Exact On-Curve & 8-Section Symbolic Control:** All `128/128` (`100.0%`) primary sections $(P_1, P_2, P_3, P_4)$ and all `256/256` (`100.0%`) full Mestre sections $(P_1, \dots, P_8)$ lie identically on $E_{t_0}(\mathbb{F}_p)$, `32/32` (`100.0%`) satisfy $\sum_{i=1}^8 P_i(t_0) = \mathcal{O}$, and the 8D LLL positive-control detector recovers a kernel vector of norm $\le \sqrt{8} = 2.8284$ on `32/32` (`100.0%`) curves (`max = 2.828427` `[pcc:unverified]`). In addition, our unit-tested sensitivity calibration confirms that the exact 4D SVP detector immediately catches Silverman's finite $\mathbb{Q}$-exceptional rank-drop fibers (`t_0 = 23` where $P_2 + P_3 + P_4 = \mathcal{O}$ and `t_0 = 35` where $P_1 + P_2 + P_4 = \mathcal{O}$ over $\mathbb{Q}$, exact norm $\sqrt{3} = 1.7321$ `[pcc:unverified]`).
   - **Specialization Kernel Blindness:** On the `32` generic prime-order specializations, the 4D exact-SVP norm of $(1, d_2, d_3, d_4) \bmod N$ matches `random_4pt_null` (`64` replicates per curve) with geometric-mean ratio **`0.9819`** (moving-section tuple $(P_1, P_2, P_3, P_8)$ ratio **`1.0030`**), mean $\lambda_1 / N^{1/4} = 0.7141$ vs null `0.7015`, Stouffer pooled `Z = +0.389`, `0` shared short vectors across curves, and OLS log-log scaling exponent $\beta = 0.2724 \pm 0.0362$ (`95%` CI `[0.1984, 0.3463]`, spanning Minkowski `0.2500` `[pcc:unverified]`).
   - **Section-Combination Factor Base Yield & Surface Sparsity:** At $B = 48$ (`16` targets/curve = `512` targets), `section_comb` yields `1,092` target-shifted 3-point decompositions (`Z = -0.421`) and `60` nontrivial homogeneous 3-point relations (`Z = -0.347`) vs `interval_x` (`1,102` / `81`, `Z = -0.120`) and `random_pt` (`1,106.0` / `62.75` `[pcc:unverified]`). Exhaustively scanning all $t_0 \in \mathbb{F}_p$ hits `63.15%` of $j$-invariants (matching $1 - 1/e = 63.21\%$) and only `39.31%` of $\mathbb{F}_p$-isomorphism classes (missing `> 60%` of arbitrary curves), while bounded low-height specializations ($t_0 < 256$) cover just **`0.1525%`** of isomorphism classes at `16..18b` (`0.066%` at `18b` `[pcc:unverified]`).

2. **Panel 2 (Live Integer MPQS Positive Control vs Parametric Elliptic Sieve `[pcc:unverified]`):**
   - **Panel 2A — Integer MPQS `L(1/2)` Positive Control (`20` semiprimes, `24..40b`):** Achieves **`0 / 64,805`** (`100.0%` exact) $\ell$-periodicity mismatches, strong periodic DFT/$\chi^2$ signal (`min_div_dft_amp = 18.73`, `min_div_chi2_z = 415.6 sigma`), `20/20` analytic norm-compression bounds satisfied (`max |Q(t)| / N` shrinking from `0.00852` at `24b` to `0.00013` at `40b`), mean **`73.9x`** $B$-smoothness enrichment across `32..40b` (up to `138.5x` mean at `36b`, peak `346.2x` on a single semiprime), and **`20 / 20`** (`100.0%`, including `16/16` in `24..36b` and `4/4` at `40b`) live verified nontrivial factorizations via $\mathbb{F}_2$ Gaussian elimination `[pcc:unverified]`.
   - **Panel 2B — Parametric Elliptic Polynomial & Cut Sieves (`32` prime-order curves, `12..18b`):** Across all `4` families (`poly_deg1`, `poly_deg2`, `poly_deg3`, `curve_cut_deg2`), 2-point (`null = 21.26%`) and 3-point (`null = 28.74%`) decomposition yields stay within `1.5%` of `random_target_null` (`ratio in [0.9918, 1.0149]`, all `|Z| <= 1.40` `[pcc:unverified]`). All `2,781 / 2,781` (`100.0%`) 4-root parabolic cuts satisfy Bézout's identity $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$ with `0 / 2,781` full splits inside $F_2$ `[pcc:unverified]`. Across all `1,280` curve-family-prime tests ($\ell \in \{3, 5, 7, 11, 13\}$), `overall_max_dft = 3.075` (pure white noise vs `>= 18.73` in MPQS) and `overall_max_pooled_ell_z = 1.950` (vs `>= 415.6 sigma` in MPQS `[pcc:unverified]`).
   - **Panel 2C — Matched E2E Solves (`128` instances/method, `384/384` verified `[x_rec]P == Q`, `0` restarts):** `W = 16` cycle-free Pollard $\rho$ (`mean S_18b = 1.901`, OLS $\beta = 0.3974$, `95%` CI `[0.3272, 0.4675]`, **`ops30 = 21,752`**, $O(1)$ memory) beats `sieve_2pt_mitm` (`mean S_18b = 2.613`, $\beta = 0.4494$, `95%` CI `[0.4280, 0.4708]`, `ops30 = 56,845`, `2.61x` worse + $O(\sqrt{N})$ memory) and dominates `sieve_3pt_ic_style` (`mean S_18b = 7.349`, $\beta = 0.5966$, `95%` CI `[0.5833, 0.6100]`, `ops30 = 544,829`, **`25.0x` worse** `[pcc:unverified]`).

3. **Panel 3 (Core Lean 4 Formalization):**
   - [EllipticSurfaceMpqsAudit.lean](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/lean/EllipticSurfaceMpqsAudit.lean) compiles in `1.95 s` with zero external dependencies under `leanprover/lean4:v4.34.1`, proving **`59` theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard Lean core axioms only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100%` Mestre sections on-curve, `32/32` `sum8 = O`, `32/32` 8D LLL `<= sqrt(8)` | `128/128` primary & `256/256` full on-curve, `32/32` `sum8 = O`, `32/32` `ctrl8 <= 2.8284` | **Supported `[pcc:unverified]`** |
| **P2** | 4D SVP/null ratio in `[0.90, 1.10]`, pooled `|Z| < 2.5`, scaling `Theta(N^{1/4})` | `svp4/null = 0.9819` (moving `1.0030`), `Z = +0.389`, OLS `beta = 0.2724` (CI `[0.198, 0.346]`) | **Supported `[pcc:unverified]`** |
| **P3** | `section_comb` & `interval_x` 3-pt yield `|Z| < 2.5`; full scan `< 70%` `j`, low-height `< 1%` at `16..18b` | `fb_tgt_Z = -0.421` (`section`), `-0.120` (`interval`); `j_cov = 63.15%`, `iso_cov = 39.31%` (slightly above 36% due to dual-twist hits), low-height `0.1525%` | **Supported (iso refined) `[pcc:unverified]`** |
| **P4** | MPQS `0` periodicity mismatches, `> 20x` enrichment on `32..40b`, `100%` factoring on `24..36b` | `0 / 64,805` mismatches, `73.9x` mean enrichment (`32..40b`), `16/16` (`24..36b`) and `20/20` (`24..40b`) factored | **Supported (calibrated) `[pcc:unverified]`** |
| **P5** | Elliptic sieve families match null (`|Z| < 2.5`), zero `ell`-periodicity (`pooled |Z_ell| < 3.0`, `max DFT < 5.0`) | All `4` families `ratio in [0.992, 1.015]` (`|Z| <= 1.40`), `max DFT = 3.075`, `max pooled |Z_ell| = 1.950` | **Supported `[pcc:unverified]`** |
| **P6** | `128/128` verified solves across all 3 methods, Pollard $\rho$ wins `ops30`, Lean `>= 35` theorems `< 5 s` | `384/384` verified (`0` restarts); `rho ops30 = 21,752` vs `56,845` (`sieve2`) vs `544,829` (`sieve3`); `59` Lean theorems (`1.95 s`, `0 sorry`) | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: High-Rank Mestre Elliptic Surface Specializations (`12..18b`)

| Bits | Curves | Mean `svp4 / N^(1/4)` | Null `svp / N^(1/4)` | Mean `Z` | Target 3-pt (`sec / null`) | Full `j` Cov | Full Iso Cov | Low-H (`t_0 < 256`) Iso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 5 | 0.5943 | 0.7012 | -0.632 | `592 / 586.5` | 62.95% | 39.03% | 4.718% |
| 13b | 5 | 0.7627 | 0.7075 | +0.338 | `285 / 295.0` | 63.34% | 39.51% | 2.343% |
| 14b | 5 | 0.6958 | 0.7037 | -0.079 | `120 / 121.1` | 63.16% | 39.33% | 0.986% |
| 15b | 5 | 0.6877 | 0.6990 | -0.069 | `52 / 58.8` | 63.10% | 39.29% | 0.475% |
| 16b | 4 | 0.8279 | 0.7025 | +0.766 | `23 / 27.0` | 63.19% | 39.36% | 0.262% |
| 17b | 4 | 0.7751 | 0.6973 | +0.405 | `15 / 12.0` | 63.19% | 39.33% | 0.130% |
| 18b | 4 | 0.6838 | 0.6983 | -0.069 | `5 / 5.6` | 63.18% | 39.32% | 0.066% |
| **All** | **32** | **0.7141** | **0.7015** | **+0.389 (pooled)** | **`1092 / 1106.0`** | **63.15%** | **39.31%** | **0.153% (`16..18b`)** |

**Key Structural Finding (`[pcc:unverified]`):** Specializing $E(\mathbb{Q}(t)) \to E_{t_0}(\mathbb{F}_p)$ maps the free rank-4 Mordell–Weil subgroup $\mathbb{Z}^4$ surjectively onto the cyclic prime-order group $\mathbb{Z}/N\mathbb{Z}$ with kernel $\ker(\operatorname{sp})$ of index $N$ ($\det = N$). Because $\ker_{\mathbb{Q}(t)} = \{0\}$, the rational sections carry zero coordinates in $\ker(\operatorname{sp}) \setminus \{0\}$, so shortest kernel relations follow the generic Minkowski scale $\sim 0.70 N^{1/4}$ and discovering any nontrivial relation still requires generic birthday work. Conversely, on Silverman's finite exceptional set (`t_0 = 23` and `t_0 = 35` over $\mathbb{Q}$), collinear triples exist identically over $\mathbb{Q}$ and are immediately flagged at norm $\sqrt{3}$, confirming full detector sensitivity `[pcc:unverified]`.

---

## 4. Panel 2A: Live Integer MPQS `L(1/2)` Positive Control (`24..40b`)

| Bits | Semiprimes | Periodicity Mismatches | Mean `max \|Q\| / N` | Mean `log2\|Q\| / log2 N` | Mean $B$-Smooth Enrich | Min Div DFT $D_\ell$ | Min Div $\chi^2$ $Z_\ell$ | Live Factored |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 24b | 4 | `0 / 4,745` | 0.00852 | 0.6396 | `15.1x` | 20.48 | `455.7 sigma` | `4 / 4` |
| 28b | 4 | `0 / 7,215` | 0.00298 | 0.6328 | `28.1x` | 18.73 | `415.6 sigma` | `4 / 4` |
| 32b | 4 | `0 / 11,180` | 0.00121 | 0.6361 | `35.0x` | 20.46 | `455.7 sigma` | `4 / 4` |
| 36b | 4 | `0 / 16,835` | 0.00033 | 0.6305 | `138.5x` | 29.88 | `722.7 sigma` | `4 / 4` |
| 40b | 4 | `0 / 24,830` | 0.00013 | 0.6324 | `48.3x` | 25.78 | `589.5 sigma` | `4 / 4` |
| **Total** | **20** | **`0 / 64,805`** | **monotone** | **~0.633** | **`73.9x` (`32..40b`)** | **18.73** | **`415.6 sigma`** | **`20 / 20`** |

Every synthetic semiprime across `24..40b` factors cleanly via $\mathbb{F}_2$ Gaussian elimination, driven by exact $\ell$-periodicity (`0` mismatches) and $\sqrt{N}$ norm compression (`|Q(t)| / N` dropping to `0.00013` at `40b`), which amplifies $B$-smoothness density by `73.9x` on `32..40b` (up to `346.2x` on individual instances `[pcc:unverified]`).

---

## 5. Panel 2B & 2C: Elliptic-MPQS Parametric Sieve & Matched E2E Solves (`12..18b`)

### 5.1 Parametric Family Decomposition & $\ell$-Periodicity Audit (`32` Curves, `L = 2048`)

| Family | On-Curve Points | 2-pt Rate (`ratio`, `Z`) | 3-pt Rate (`ratio`, `Z`) | Max DFT $D_\ell$ (2pt / 3pt) | Max Pooled $\|Z_\ell\|$ |
|---|---:|---:|---:|---:|---:|
| `random_target_null` | `262,144` | `21.26%` (`1.0000`, `0.00`) | `28.74%` (`1.0000`, `0.00`) | — | — |
| `poly_deg1` ($x_0 + c_1 t$) | `32,729` | `21.36%` (`1.0047`, `+0.444`) | `28.50%` (`0.9918`, `-0.947`) | `2.455 / 2.627` | `1.595` |
| `poly_deg2` ($(s_0 + t)^2 + c_0$) | `32,629` | `21.58%` (`1.0149`, `+1.401`) | `28.73%` (`0.9996`, `-0.045`) | `3.075 / 2.724` | `1.808` |
| `poly_deg3` (cubic in $t$) | `32,655` | `21.27%` (`1.0004`, `+0.041`) | `28.93%` (`1.0067`, `+0.768`) | `2.627 / 2.467` | `1.950` |
| `curve_cut_deg2` ($y = a_0 x^2 + t x + c_0$) | `65,642` | `21.42%` (`1.0076`, `+1.015`) | `28.97%` (`1.0084`, `+1.364`) | `2.333 / 2.584` | `1.118` |

Note: On `curve_cut_deg2`, all `2,781 / 2,781` (`100.0%`) 4-root intersections verify Bézout's identity $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$, with `0 / 2,781` full 4-point splits inside $F_2$ `[pcc:unverified]`. The single-cell max $\chi^2$ $Z = 6.416$ across `1,280` curve-family-prime tests matches the theoretical $\chi^2_2$ extreme value $2\ln(1280)$ (`(14.31 - 2)/2 = 6.15`, Bonferroni $p = 0.77$), and pooling across curves gives `max |Z_ell| = 1.950` — confirming zero MPQS-style $\ell$-periodicity `[pcc:unverified]`.

### 5.2 Matched E2E Solves (`128` Instances/Method across `32` Curves, `12..18b`)

| Method | Checked Solves | Restarts | Mean $S$ (`all` / `18b`) | OLS $\beta$ (`95%` CI) | Extrapolated `ops30` (`S30`) | Wall Time (`128` solves) | Memory |
|---|---:|---:|---:|---:|---:|---:|---|
| `pollard_rho_w16` | `128 / 128` | `0` | `2.351 / 1.901` | `0.3974` (`[0.3272, 0.4675]`) | **`21,752`** (`0.664`) | `30.94 ms` | $O(1)$ |
| `sieve_2pt_mitm` ($B = \lceil N^{1/4} \rceil$) | `128 / 128` | `0` | `3.063 / 2.613` | `0.4494` (`[0.4280, 0.4708]`) | `56,845` (`1.735`) | `28.25 ms` | $O(N^{1/2})$ |
| `sieve_3pt_ic_style` ($B = \lceil 0.65 N^{1/3} \rceil$) | `128 / 128` | `0` | `5.929 / 7.349` | `0.5966` (`[0.5833, 0.6100]`) | `544,829` (`16.627`) | `54.36 ms` | $O(N^{2/3})$ |

Note on small-$N$ amortization (`[pcc:unverified]`): `pollard_rho_w16` and `sieve_2pt_mitm` both have asymptotic exponent `0.50`; the fitted `12..18b` slope of `pollard_rho_w16` (`0.3974`) is tilted slightly below `0.50` by the fixed `2W + 2 = 34` step-table setup ops at `12..14b` (mirroring the monotonic drop of $S_\rho$ from `3.026` at `12b` to `1.901` at `18b`), while `sieve_3pt_ic_style` climbs monotonically from $S = 4.971$ at `12b` to `7.349` at `18b` (`3.87x` slower than Pollard $\rho$ already at `18b`, diverging toward `25.0x` at `30b` `[pcc:unverified]`).

---

## 6. Panel 3: Zero-Dependency Lean 4 Formalization

[EllipticSurfaceMpqsAudit.lean](file:///home/adamburan/work/wt-prime-elliptic-surface-mpqs-20261225/research/prime_field_elliptic_surface_mpqs_20261225/lean/EllipticSurfaceMpqsAudit.lean) builds in **`1.95 s`** under `leanprover/lean4:v4.34.1` with **`59` theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms (`propext`, `Classical.choice`, `Quot.sound`) only `[pcc:unverified]`:
- **Section 0–1 (`18` theorems):** Constructive Euclidean Bézout identity (`bezout_exists`), exact integer quadratic $\ell$-periodicity (`mpqsPoly_periodic`, `mpqsPoly_root_progression`, `mpqsCentered_periodic`, `mpqsMult_periodic`), exact $\sqrt{N}$ norm-compression bounds (`mpqs_square_shift_bound`, `mpqsCentered_norm_bound`), and constructive congruence-of-squares factoring (`nontrivial_congruence_of_squares_factor`).
- **Section 2 (`8` theorems):** Mestre square-root identity (`mestre_root_square`), zero-denominator integral short-Weierstrass transform (`mestre_cubic_to_short_weierstrass`), simultaneous 4-section specialization modulo $p$ (`mestre_four_sections_on_curve_mod`), `mestreX` injectivity, and positive 3-point non-tautology.
- **Section 3 (`22` theorems):** Specialization homomorphism `sp4 : Z^4 -> Z / N Z`, kernel subgroup closure, exact index-$N$ coset decomposition (`sp4_coset_decomposition`), constructive finite pigeonhole + Minkowski shortest kernel vector theorem (`minkowski_box_kernel_vector`), and symbolic tautology separation.
- **Section 4 (`11` theorems):** Prime coprimality (`prime_coprime_small_ell`), modular inverse existence (`exists_mod_inv_of_coprime`), destruction of divisibility filtering (`unit_invertible_destroys_divisibility_filter`), full-period affine wrap (`affine_step_injective_mod_p`, `no_subperiod_mod_p`), birthday collision floor (`birthday_sqrt_lower_bound`), AM-GM 2-point MITM floor (`mitm_2pt_am_gm_floor`), and 3-point table divergence (`ic_3pt_table_exceeds_sqrt`).

---

## 7. Artifact & Verification Summary

![Wave 53A Summary Plot](REPORT.svg)

- **Benchrec:** `20261225T1942Z-prime-elliptic-surface-mpqs` (`commit_dirty: false`, `wall_s = 18.992 s`, SHA-256 `9c787823663bc114a5456e6ffb2f7649dd2b32174a988d768be043e3e9d019ce` `[pcc:unverified]`).
- **Otto Certificate:** `otto_lab/check_wave53a.py` + `otto audit --reverify` (exit `0`, V0-certificate `accept`) + `otto lint-prose` clean `[pcc:unverified]`.
- **Conclusion:** Both high-rank elliptic-surface specializations and MPQS-style parametric polynomial/cut sieves are **closed as negative leads** on prime-order $E(\mathbb{F}_p)$, pinned by calibrated positive controls (`32/32` 8D Mestre symbolic relations, `20/20` live MPQS factorizations at `73.9x` smoothness enrichment) and `59` formal Lean 4 theorems `[pcc:unverified]`.
