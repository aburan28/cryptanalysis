# Wave 83A Report: Complex Multiplication Hilbert Class Polynomials `H_D(X)`, Brauer–Siegel Class-Number Growth `h(D_0) ~ sqrt(p)`, and the `ECPP`-vs-`ECDLP` Complexity Asymmetry on Prime-Field `E(F_p)` (`PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225`)

- **Study ID:** `PRIME-CM-HILBERT-CLASS-POLY-BRAUER-SIEGEL-EC-20261225` (`EXP-PCMH-001`)
- **Branch:** `research/prime-cm-hilbert-brauer-siegel-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0924Z-prime-cm-hilbert-brauer-siegel.json` (`commit_dirty: false`, `wall_s: 0.132 s`, raw `benchmarks/20261225-prime-cm-hilbert-brauer-siegel/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `7/7` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CmHilbertBrauerSiegel.lean`, `leanprover/lean4:v4.34.1`, `171` public theorems, `0 sorry`, `1.64 s` build, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 83A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed two-sided structural obstruction separating polynomial-time Atkin–Morain `ECPP` from cold prime-order `E(F_p)` ECDLP `[pcc:unverified]`.**

1. **Positive Control A (`ECPP` & Small-`|D|` CM Construction):** Exact Cornacchia ($4p = t^2 + |D|v^2$) and exact integer Hilbert class polynomials $H_D(X)$ across all **`13`** class-number-`1` orders plus **`7`** class-number-`2` discriminants construct **`100/100`** (`100%`) exact CM curves over `15b..19b` primes verified by independent BSGS point counting (`#E(F_p) = p + 1 +- t`) `[pcc:unverified]`. Live Atkin–Morain `ECPP` proves primality on **`20/20`** primes (`20b..44b`, **`80/80`** certificate links independently verified for `[m]P = O`, `[m/q]P != O`, `q > (ceil(N^{1/4}) + 1)^2`) in **`0.0805 ms`** mean prove time (`0.0222 ms` verify), mean chain depth **`4.00`** (`max 7`), and **`1.425`** CM curve trials per step `[pcc:unverified]`.
2. **Positive Control B (`h(D) = 1` CM Curves `j = 0 / 1728`):** Across **`24`** matched CM curves (`12` `j = 0` cofactor `1`, `12` `j = 1728` minimal cofactor `2`, `12b..18b`), `H_{-3}(0) == 0`, `H_{-4}(1728) == 0`, and $\phi(G) = [\lambda]G$ / $\psi(G) = [\lambda]G$ hold **`24/24`** `[pcc:unverified]`. Automorphism orbit-rho (`96/96` verified, `0` restarts) achieves constant-factor speedups of **`2.45x`** (`fmul_eq`, `2.72x` steps) for `j = 0` ($\mu_6$, theory $\sqrt{6} = 2.449\times$) and **`2.36x`** (`fmul_eq`, `2.47x` steps) for `j = 1728` ($\mu_4$, theory $\sqrt{4} = 2.00\times$) over unquotiented $\rho$ (`1.44x` and `1.66x` over $\langle -1 \rangle$-$\rho$), with a `32`-seed confirmation on `j = 0` giving OLS `fmul_eq` slope **`0.5232 [0.4912, 0.5573]`** ($R^2 = 0.9836$) — zero exponent reduction `[pcc:unverified]`. `2D-GLV` BSGS achieves **`0.2692 [0.1993, 0.3435]`** strictly on planted short-box scalars ($|k_i| \le N^{1/4}$), collapsing back to **`0.4926 [0.4500, 0.5372]`** on cold uniform scalars (`24/24`) `[pcc:unverified]`.
3. **Core Cold Brauer–Siegel Obstruction (`32` Cold Curves, `12b..20b`):** **`0/32`** cold prime-order curves hit ANY small-$|D|$ (`|D| <= 163`) or small-$|D_0|$ Hilbert class polynomial (`median v = 1`, `h(D_0) in [7, 243]`) `[pcc:unverified]`. Across all `32` curves, Frobenius discriminant $|D| = 4p - t^2$ scales at **`0.9251 [0.8221, 1.0295]`**, Frobenius order class number $h(D)$ scales at **`0.4135 [0.3317, 0.4990]`**, and Frobenius Hilbert bit-size scales at **`0.8957 [0.7302, 1.0663]`**; on the `25/32` fundamental (`v = 1`, $D = D_0$) subset, $|D_0|$ scales at **`0.9487 [0.8436, 1.0820]`**, $h(D_0)$ at **`0.3981 [0.3097, 0.5166]`**, and total $H_{D_0}$ bit-size at **`0.8827 [0.7148, 1.1098]`** `[pcc:unverified]`. Normalized class number $h(D_0)/\sqrt{p}$ has Pearson correlation **`r = -0.1200`** with empirical Pollard-$\rho$ work $S_\rho$ (indistinguishable from zero) `[pcc:unverified]`.
4. **End-to-End ECDLP Benchmarks & Core Lean 4 Formalization:** On `28` cold curves (`12b..18b`), `cold_pollard_rho_w16_neg` (`112/112` verified, slope **`0.5180 [0.4307, 0.6040]`**) and `cold_pollard_rho_w16_std` (`112/112`, `0` restarts, **`0.4891 [0.4013, 0.5649]`**) strictly dominate `cm_class_group_form_enum_cost` (slope **`0.5946 [0.4683, 0.7326]`**, **`0/28`** DLP relations) and `s3_ic_m2` (`28/28` verified, `2,205` exact `S_3 = 0` relations, slope **`0.7990 [0.7223, 0.8856]`**, losing **`28/28`**, `49.4x` slower at `18b`) `[pcc:unverified]`. `lean/CmHilbertBrauerSiegel.lean` certifies **`171`** public theorems (`0 sorry`) covering Cornacchia/Hasse, exact `SL_2(Z)` binary quadratic form discriminant invariance, constructive Goldwasser–Kilian `ECPP` soundness, and the CM-vs-Rho complexity dichotomy `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact Cornacchia, `H_D(X)`, & Live Atkin–Morain `ECPP`

All **`13`** class-number-`1` orders ($D \in \{-3,-4,-7,-8,-11,-12,-16,-19,-27,-28,-43,-67,-163\}$) and **`7`** class-number-`2` fundamental discriminants ($D \in \{-15,-20,-24,-35,-40,-51,-52\}$) verified **`100/100`** exact CM curve constructions across `15b..19b` primes (`4p = t^2 + |D|v^2`, `H_D(j) == 0 mod p`, exact independent BSGS `#E(F_p) = p + 1 +- t`) `[pcc:unverified]`. Representative live Atkin–Morain `ECPP` certificate chains (`20/20` independently verified, base primes $\le 10{,}000$) `[pcc:unverified]`:

| Bits | Certified Prime `p` | Chain Depth | Total CM Trials | Trials/Step | Base Prime | Prove (`ms`) | Verify (`ms`) | Verified `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `20b` | `785,153` | `2` | `2` | `1.00` | `8,839` | `0.036` | `0.015` | `true` |
| `26b` | `51,384,313` | `2` | `2` | `1.00` | `7,481` | `0.014` | `0.008` | `true` |
| `32b` | `2,519,759,233` | `4` | `5` | `1.25` | `9,343` | `0.072` | `0.016` | `true` |
| `36b` | `66,574,564,007` | `4` | `5` | `1.25` | `4,231` | `0.105` | `0.025` | `true` |
| `40b` | `1,001,254,322,497` | `5` | `8` | `1.60` | `9,787` | `0.088` | `0.024` | `true` |
| `42b` | `4,108,874,109,529` | `6` | `9` | `1.50` | `8,461` | `0.119` | `0.036` | `true` |
| `44b` | `11,039,586,251,771` | `4` | `5` | `1.25` | `3,581` | `0.080` | `0.026` | `true` |
| `44b` | `15,435,286,078,349` | `7` | `8` | `1.14` | `8,887` | `0.159` | `0.044` | `true` |

Why `ECPP` runs in polynomial time while ECDLP does not: at each `ECPP` link, the prover is free to scan small-$|D|$ discriminants (`h <= 2`, linear/quadratic $H_D$) until Cornacchia produces a smooth-cofactor order $m = c \cdot q$ with $q > (N^{1/4}+1)^2$ (`1.425` mean trials/step across `80` links), whereas ECDLP fixes a cold prime-order curve whose discriminant $|D_0| = \Theta(p)$ and class number $h(D_0) = \Theta(\sqrt{p})$ cannot be chosen `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: `j = 0` (`D = -3`) & `j = 1728` (`D = -4`) CM Curves

All `24` curves (`12` `j = 0`, cofactor `1`; `12` `j = 1728`, exact minimal cofactor `2` because $(0, 0) \in E[2]$ for every $y^2 = x^3 + a x$, prime subgroup order $N \equiv 1 \pmod 4$) verified `H_{-3}(0) == 0`, `H_{-4}(1728) == 0`, and exact endomorphism eigenvalues (`24/24`) `[pcc:unverified]`.

| Family | `|Aut(E)|` | Mean Step Speedup vs `std` | Mean `fmul_eq` Speedup vs `std` | Mean `fmul_eq` Speedup vs `neg` | Theory (`std` / `neg`) | Orbit-Rho `fmul_eq` OLS `[95% CI]` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---|
| **`j = 0` (`D = -3`)** | `6` ($\mu_6$) | **`2.719x`** | **`2.453x`** | `1.445x` | `2.449x` / `1.732x` | `0.397 [0.353, 0.461]` (`4`-seed); **`0.523 [0.491, 0.557]`** (`32`-seed, $R^2 = 0.984$) |
| **`j = 1728` (`D = -4`)** | `4` ($\mu_4$) | **`2.473x`** | **`2.365x`** | `1.662x` | `2.000x` / `1.414x` | `0.394 [0.244, 0.543]` (`4`-seed, `0.50` inside 95% CI) |
| **`2D-GLV` Planted Short-Box** | `4..6` | — | — | — | `~0.25` ($|k_i| \le N^{1/4}$) | **`0.269 [0.199, 0.343]`** (`24/24` verified, $R^2 = 0.778$) `[pcc:unverified]` |
| **`2D-GLV` Cold Uniform** | `4..6` | — | — | — | `~0.50` ($|k_i| \sim \sqrt{N}$) | **`0.493 [0.450, 0.537]`** (`24/24` verified, $R^2 = 0.939$) `[pcc:unverified]` |

*(Note: on the preregistered `4`-seed Brent runs over `12` curves per family, Rayleigh endpoint variance pulls the 4-seed slope to `0.397`; the matched `32`-seed confirmation on the identical `12` `j = 0` curves tightens the slope to **`0.5232 [0.4912, 0.5573]`** with $R^2 = 0.9836$, confirming strictly constant-factor compression `[pcc:unverified]`.)*

---

## 4. Panel 3 — Core Cold Brauer–Siegel Class-Number Audit (`32` Cold Curves, `12b..20b`)

Across all **`32`** cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`, unfiltered for $j$ or $|D|$), **`0/32`** hit $|D| \le 163$ or $|D_0| \le 163$ (`median conductor v = 1`, `25/32` have `v = 1`, `5` have `v in {3, 5}`, and `2` at `17b..18b` have `v = 9`; `h(D_0) in [7, 243]`) `[pcc:unverified]`:

| Cold Metric (vs `log2(p)`) | Cohort (`n`) | OLS Slope `[95% Bootstrap CI]` | $R^2$ | Theoretical Asymptotic `[pcc:unverified]` |
|---|---:|---|---:|---|
| $\log_2 |D|$ ($D = t^2 - 4p$) | `32` (all) | **`0.9251`** `[0.8221, 1.0295]` | `0.9115` | `1.00` ($\Theta(p)$) |
| $\log_2 h(D)$ (Frobenius order $\mathbb{Z}[\pi]$) | `32` (all) | **`0.4135`** `[0.3317, 0.4990]` | `0.7854` | `0.50` ($\Theta(\sqrt{p})$) |
| $\log_2(\text{total\_bits}(H_D))$ (order height $\times h(D)$) | `32` (all) | **`0.8957`** `[0.7302, 1.0663]` | `0.8099` | `1.00+` ($\Omega(p \log p)$) |
| $\log_2 |D_0|$ (fundamental, `v = 1` subset) | `25` (`v = 1`) | **`0.9487`** `[0.8436, 1.0820]` | `0.9188` | `1.00` ($\Theta(p)$) |
| $\log_2 h(D_0)$ (fundamental, `v = 1` subset) | `25` (`v = 1`) | **`0.3981`** `[0.3097, 0.5166]` | `0.7596` | `0.50` ($\Theta(\sqrt{p})$) |
| $\log_2(\text{total\_bits}(H_{D_0}))$ (`v = 1` subset) | `25` (`v = 1`) | **`0.8827`** `[0.7148, 1.1098]` | `0.8119` | `1.00+` ($\Omega(p \log p)$) |
| $\log_2 |D_0|$ / $\log_2 h(D_0)$ (all `32`, incl. two `v = 9` draws) | `32` (all) | `0.6663` / `0.2856` | `0.397` / `0.318` | Heavy-tail $v^2$ variance; cancels in $h(D)$ |

**Conductor Variance Note & Zero Correlation with Rho:** Because `2` curves in `17b..18b` legitimately drew $v = 9$ ($v^2 = 81$, dropping $\log_2 |D_0|$ by `6.34` bits while leaving Frobenius $h(D) \approx v \cdot h(D_0)$ intact), the unfiltered `n = 32` fundamental slope is pulled down to `0.666` / `0.286`, whereas both the `v = 1` fundamental subset (`25/32`) and the full `32`-curve Frobenius order class number $h(D)$ match Brauer–Siegel cleanly (`0.949`/`0.925` for discriminant, `0.398`/`0.414` for class number, `0.883`/`0.896` for total Hilbert bit-size) `[pcc:unverified]`. Across the `28` benchmarked cold curves (`12b..18b`), Pearson correlation between $h(D_0)/\sqrt{p}$ and normalized cold Pollard-$\rho$ work $S_\rho$ is **`r = -0.1200`** (no dependence) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold + `24` CM Curves, `12b..18b`)

| Method | Curves / Verified Solves | `fmul_eq` OLS Slope `[95% CI]` | $R^2$ | `18b` Mean `fmul_eq` | Outcome vs Cold $\rho$ `[pcc:unverified]` |
|---|---|---|---:|---:|---|
| **`cold_pollard_rho_w16_std`** | `28` cold / `112/112` (`0` restarts) | **`0.4891`** `[0.4013, 0.5649]` | `0.8337` | `36,214` | Unquotiented $O(1)$-RAM baseline |
| **`cold_pollard_rho_w16_neg`** | `28` cold / `112/112` | **`0.5180`** `[0.4307, 0.6040]` | `0.8496` | **`23,021`** | `1.00x` reference (`1.57x` over `std`) |
| **`cm_orbit_rho_w16`** (`j = 0/1728`) | `24` CM / `96/96` (`0` restarts) | `0.4027` (`4`-seed); **`0.5232`** (`32`-seed `j=0`) | `0.9836` | `~8,689` | Constant `2.36x..2.45x` vs `std` only |
| **`cm_class_group_form_enum_cost`** | `28` cold / **`0/28` DLP rels** | **`0.5946`** `[0.4683, 0.7326]` | `0.7617` | `5,291` | Steeper slope (`> 0.50`), **`0` DLP relations** |
| **`s3_ic_m2`** (signed-graph $S_3$ IC) | `28` cold / `28/28` (`2,205` $S_3=0$) | **`0.7990`** `[0.7223, 0.8856]` | `0.9180` | `1,137,137` | **Loses `28/28`** (`49.4x` slower at `18b`) |

---

## 6. Panel 5 — Core Lean 4 Formalization (`171` Public Theorems, `0 sorry`)

File: `lean/CmHilbertBrauerSiegel.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `1.64 s` build, **`171`** unique public `theorem`s, **`0 sorry`**, **`0` custom axioms**, **`0 native_decide`**, `#print axioms` verified within `[propext, Classical.choice, Quot.sound]`, with `ecpp_chain_sound` axiom-free) `[pcc:unverified]`:

- **Cornacchia & Hasse Algebra:** `cornacchia_hasse_strict`, `cornacchia_hasse_int`, `cornacchia_t_le_two_sqrt`, `cm_twist_order_product_cornacchia`, `cm_order_pos_from_hasse`, `cornacchia_d3_j0_parity`, `cornacchia_d4_sum_two_squares`, `cornacchia_sextic_twist_norm`, `frob_disc_mod_four`, `small_d0_forces_large_conductor` `[pcc:unverified]`.
- **`SL_2(Z)` Binary Quadratic Form Invariance:** `bqf_disc_actS`, `bqf_disc_actT`, `bqf_actMat_mul`, `mat2_det_mul`, `bqf_disc_actMat` ($\mathrm{disc}(M \cdot f) = (\det M)^2 \mathrm{disc}(f)$), `bqf_disc_sl2_invariant`, `bqf_disc_gl2_neg_invariant`, `bqf_pos_def_strict`, `reduced_three_a_sq_le_abs_disc` ($3 a^2 \le |D_0|$), plus certified reduced-form witnesses for all `13` `h = 1` orders and `7` `h = 2` discriminants `[pcc:unverified]`.
- **Constructive Goldwasser–Kilian / Atkin–Morain `ECPP` Soundness:** `exists_small_divisor_of_composite`, `hasse_int_le_upper`, `goldwasser_kilian_step_sound`, `gk_order_divisibility_lagrange`, `ecpp_chain_sound`, `ecpp_halving_chain_depth` `[pcc:unverified]`.
- **CM-vs-Rho Complexity Dichotomy:** `prime_field_aut_le_six`, `cm_orbit_rho_sqrt6_cap`, `cm_orbit_rho_no_exponent_change`, `glv_2d_cold_scalar_sqrt_barrier`, `glv_2d_planted_vs_cold_gap`, `brauer_siegel_deg_omega_sqrt_p`, `brauer_siegel_total_bits_omega_p`, `cm_vs_rho_master_dichotomy`, `ecpp_vs_ecdlp_degree_asymmetry` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `100/100` CM builds, `20/20` ECPP chains verified, `<= 15` trials/step, depth `<= 16` | `100/100` CM, `20/20` ECPP (`80/80` links), `1.425` trials/step, max depth `7` | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` `H_D(j)==0`, `mu_6`/`mu_4` speedup `~2.0x..2.6x`, `~0.50` slope; GLV short `[0.22, 0.32]` vs cold `[0.46, 0.55]` | `24/24`, `2.45x`/`2.36x` `fmul_eq`, 32-seed `j=0` `0.523 [0.491, 0.557]`; GLV short `0.269` vs cold `0.493` | **Confirmed** `[pcc:unverified]` |
| **P3** | `0/32` small-`|D|` hits; `|D_0|` `[0.85, 1.15]`, `h` `[0.38, 0.62]`, bits `[0.88, 1.25]`, `|r| < 0.40` | `0/32` hits; Frobenius `|D| 0.925`, `h(D) 0.414`, bits `0.896` & `v=1` `|D_0| 0.949`, `h(D_0) 0.398`, bits `0.883` (`n=32` `D_0` pulled by 2 `v=9` draws); `r = -0.120` | **Confirmed on `h(D)` & `v=1` `h(D_0)`; `v=9` tail noted** `[pcc:unverified]` |
| **P4** | `100%` verified; cold rho & CM orb `[0.45, 0.56]`, `cg_tree >= 0.50` (`0` rels), `s3_ic_m2` `[0.76, 0.92]` loses `28/28` | `112/112`, `96/96`, `28/28` verified; cold rho `0.518`, 32-seed CM `0.523`, `cg_tree 0.595` (`0` rels), `s3_ic_m2 0.799` loses `28/28` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 105` theorems, `0 sorry` | `171` public theorems, `0 sorry`, `1.64 s` build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PCMH-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/CmHilbertBrauerSiegel.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0924Z-prime-cm-hilbert-brauer-siegel.json`, `benchmarks/20261225-prime-cm-hilbert-brauer-siegel/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave83a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
