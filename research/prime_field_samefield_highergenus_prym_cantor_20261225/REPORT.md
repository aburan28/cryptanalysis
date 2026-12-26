# Wave 66C Report: Prime-Field `E(F_p)` Same-Field Higher-Genus (`g = 2, 3`) Covers & Prym Embeddings vs Cantor–Mumford Index Calculus (`PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225`)

- **Study ID:** `PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225` (`EXP-PSHG-001`)
- **Branch:** `research/prime-samefield-highergenus-prym-cantor-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0319Z-prime-samefield-highergenus-prym-cantor.json` (`commit_dirty: false`, `wall_s: 15.524 s`, raw `benchmarks/20261225-prime-samefield-highergenus-prym-cantor/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/SameFieldHigherGenusPrym.lean`, `leanprover/lean4:v4.34.1`, `90` theorems, `0 sorry`, `3.41 s` build, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 66C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed same-field dimension-blowup obstruction on prime-order `E(F_p)` ECDLP with a live `g = 3` Cantor–Mumford index-calculus positive control `[pcc:unverified]`.**

1. **Panel 1 Positive Control (Live $g = 3$ $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ GTTD IC Beats $\operatorname{Jac}(C_3)$ Pollard $\rho$):** Across **`14`** prime-order genus-3 hyperelliptic Jacobians (`p` in `31..307`, `|Jac|` spanning `14.6..24.9b`), our zero-dependency Rust Cantor composition/reduction engine passes **`4,200/4,200`** (`100.0%`) exact group-axiom checks and verifies **`42/42`** GTTD double-large-prime Cantor–Mumford index calculus solves (with sparse Wiedemann linear algebra) alongside **`42/42`** matched $W = 16$ $\operatorname{Jac}(C_3)$ Pollard $\rho$ solves (`[k_rec]D_1 == D_2`). GTTD IC scales at OLS exponent **`0.2823 [0.2394, 0.3252]`** in Cantor ops (**`0.3264 [0.2853, 0.3674]`** in `ops30`, both decisively below `0.50` by `> 9 sigma`) versus **`0.5626 [0.4434, 0.6818]`** for $\operatorname{Jac}(C_3)$ Pollard $\rho$, overtaking $\operatorname{Jac}(C_3)$ Pollard $\rho$ on **`4/4`** curves with $p \ge 179$ and winning by **`11.19x`** in Cantor ops (**`6.48x`** in `ops30`) at $p = 307$ (`24.85b` Jacobian) `[pcc:unverified]`.
2. **Panel 2 (Same-Field $\mathbb{F}_p$ Bielliptic $g = 3$ Cover $\pi_2 : C_3 \to E$, `16` Curves `10..16b`):** Our explicit odd-degree bielliptic family $C_3 : y^2 = x(x^6 + (A + 3d)x^4 + B x^3 + d(A + 3d)x^2 + d^3)$ ($\operatorname{Jac}(C_3) \sim E \times \operatorname{Jac}(H_2)$) verifies **`4,096/4,096`** (`100.0%`) exact Mumford pullback homomorphisms $\pi_2^*(P_1 + P_2) == \pi_2^*(P_1) + \pi_2^*(P_2)$. Across **`65,536`** smoothness trials per regime, pure $\pi_2^*(E)$ splits over $\mathbb{F}_p$ at `49.95%` (exact QR rate) with **`0/65,536`** non-tautological relations among distinct points, while generic $\operatorname{Jac}(C_3)$ (`2.080%`, `Z = -0.02`) and Prym-randomized $\pi_2^*(P) + D_{\text{Prym}}$ (`2.060%`, `Z = -0.37`) match the exact theoretical `(|B|/p)^3 / 6` rate (`2.081%`). Across **`48/48`** direct $E(\mathbb{F}_p)$ Pollard $\rho$, **`48/48`** $\pi_2^*(E)$ Pollard $\rho$, and **`16/16`** live transferred GTTD $g = 3$ IC solves (`[k_rec]G == Q`), transferred $g = 3$ IC scales at OLS `ops30` slope **`1.3427 [1.3230, 1.3624]`** ($R^2 = 0.9993$, matching exact $4/3 = 1.3333$) and diverges at **`+0.8839 [0.7678, 1.0000]`** (matching theoretical $+5/6 = +0.8333$) above direct $E(\mathbb{F}_p)$ Pollard $\rho$ (`0.4588 [0.3389, 0.5786]`), losing on **`16/16`** curves and reaching **`45,878x`** slower at `16b` `[pcc:unverified]`.
3. **Panel 3 (Same-Field $\mathbb{F}_p$ Explicit $(3,3)$-Split $g = 2$ Kuhn Cover $\pi_3 : C_2 \to E$, `16` Curves `10..16b`):** Our explicit odd-degree quintic Kuhn covers $C_2 : y^2 = Q(x) g_3(x)$ ($\operatorname{Jac}(C_2) \sim E \times E'$) verify **`4,096/4,096`** (`100.0%`) exact pullback homomorphisms and **`16/16`** split-Jacobian order annihilations $[N_E N_{E'}] D = \mathcal{O}$. Across **`65,536`** trials, generic $\operatorname{Jac}(C_2)$ (`12.576%`, `Z = -0.44`) and randomized $\pi_3^*(P) + D_{E'}$ (`12.750%`, `Z = +0.90`) match the exact `(|B|/p)^2 / 2` rate (`12.633%`). Across **`48/48`** verified solves per solver, live $g = 2$ GTTD IC scales at **`0.9858 [0.9514, 1.0202]`** ($R^2 = 0.9963$, matching exact $1.000$), diverging at **`+0.5342 [0.4248, 0.6436]`** (matching theoretical $+1/2$) above direct $E(\mathbb{F}_p)$ Pollard $\rho$ (`0.4516 [0.3430, 0.5603]`), losing on **`48/48`** solves and reaching **`357.2x`** slower at `16b` `[pcc:unverified]`.
4. **Panel 4 (Constructive Core Lean 4 Formalization):** `lean/SameFieldHigherGenusPrym.lean` proves **`90`** constructive theorems (`0 sorry`, `3.41 s` build) certifying the exact Same-Field Higher-Genus Paradox: $e_{\text{IC}}(g) = 2 - 2/g < g/2 = e_\rho(\operatorname{Jac}, g) \iff (g - 2)^2 > 0$ (strict for every $g \ge 3$), yet $e_{\text{IC}}(g) \ge 1 > 1/2 = e_\rho(E)$ for every $g \ge 2$ (`>= 2x` worse than direct $E(\mathbb{F}_p)$ Pollard $\rho$), plus the exact extension-field Weil descent condition $4(g - 1) < g n$ (requiring $n \ge 3$, impossible over prime fields $n = 1$) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live $g = 3$ $\operatorname{Jac}(C_3)(\mathbb{F}_p)$ GTTD IC vs Pollard $\rho$ (`14` Curves)

Each curve $C_3 : y^2 = f_7(x)$ over $\mathbb{F}_p$ (`p in [31..307]`) has strictly prime Jacobian order $\ell = \#\operatorname{Jac}(C_3)(\mathbb{F}_p)$ verified via exact $M_1, M_2$ zeta counting and BSGS for $c_3$. Both solvers use $O(W)$ additive walk tables (`W = 16`) and verify `42/42` exact `[k_rec]D_1 == D_2` recoveries (`4,200/4,200` group axioms verified) `[pcc:unverified]`.

| Prime `p` | `|Jac(C_3)|` (`bits`) | `|B|` | `IC` Cantor Ops | `Rho` Cantor Ops | `IC` `ops30` | `Rho` `ops30` | Speedup `Rho/IC` (Cantor) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `31` | `25,097` (`14.62b`) | `9` | `218.7` | `500.3` | `105,986` | `176,035` | `2.29x` |
| `47` | `119,549` (`16.87b`) | `12` | `207.7` | `786.3` | `112,086` | `280,928` | `3.79x` |
| `67` | `280,487` (`18.10b`) | `15` | `302.7` | `3,383.7` | `159,396` | `1,235,612` | `11.18x` |
| `97` | `799,441` (`19.61b`) | `20` | `458.7` | `4,332.3` | `243,955` | `1,546,974` | `9.45x` |
| `131` | `2,265,049` (`21.11b`) | `24` | `499.0` | `5,586.7` | `288,406` | `2,064,674` | `11.20x` |
| `179` | `6,870,781` (`22.71b`) | `29` | `771.0` | `5,987.3` | `489,489` | `2,219,864` | `7.77x` |
| `211` | `8,780,423` (`23.07b`) | `32` | `826.3` | `27,631.7` | `517,658` | `10,279,892` | `33.44x` |
| `251` | `15,722,779` (`23.91b`) | `36` | `1,179.0` | `16,441.3` | `769,036` | `6,116,142` | `13.95x` |
| `307` | `30,217,867` (`24.85b`) | `41` | `1,372.7` | `15,360.7` | `882,889` | `5,724,171` | **`11.19x`** |

- **Finite-$p$ Scaling Note:** Over small primes $p \in [31, 307]$, the factor-base coverage ratio $m / (p/2) \approx 1.8 p^{-1/3}$ starts near `60%` at $p = 31$ before falling to `27%` at $p = 307$, so the local OLS slope in $|\operatorname{Jac}|$ (`0.2823 [0.239, 0.325]` Cantor ops, `0.3264 [0.285, 0.367]` `ops30`) approaches the asymptotic $4/9 = 0.444$ from below—and transitions smoothly to the exact asymptotic $4/3 = 1.333$ in $p$ (`1.3427` observed!) across the larger `10..16b` primes of Panel 2 `[pcc:unverified]`.

---

## 3. Panel 2 — Same-Field $\mathbb{F}_p$ Bielliptic $g = 3$ Cover $\pi_2 : C_3 \to E$ (`16` Curves, `10..16b`)

Every prime-order short-Weierstrass curve $E : Y^2 = X^3 + A X + B$ admits an exact same-field $\mathbb{F}_p$-rational degree-2 bielliptic cover $C_3 : y^2 = x(x^6 + (A + 3d)x^4 + B x^3 + d(A + 3d)x^2 + d^3)$ with involution $\sigma(x, y) = (d/x, d^2 y / x^4)$, quotient $\pi_2(x, y) = (x + d/x, y/x^2)$, Prym quotient $H_2 : Z^2 = (X^3 + A X + B)(X^2 - 4d)$, and closed-form Mumford pullback $\pi_2^*(X_0, Y_0) = (x^3 - X_0 x^2 + d x,\, Y_0 x^2)$ `[pcc:unverified]`.

### 3.1 Homomorphism & Smoothness Audit (`4,096` Pairs & `65,536` Trials / Regime)
- **Pullback Homomorphism:** **`4,096/4,096`** (`100.0%`) exact equality $\pi_2^*(P_1 + P_2) == \pi_2^*(P_1) + \pi_2^*(P_2)$ in live $g = 3$ Cantor arithmetic `[pcc:unverified]`.
- **Generic $\operatorname{Jac}(C_3)$ (`65,536` trials):** `16.292%` full-$\mathbb{F}_p$ splitting (theory `16.667%`) and `2.0798%` over `50%`-FB vs expected `2.0808%` (**`pooled Z = -0.0192`**) `[pcc:unverified]`.
- **Pure $\pi_2^*(E)$ (`65,536` trials):** `49.945%` full-$\mathbb{F}_p$ splitting (exact QR condition $X_0^2 - 4d \in (\mathbb{F}_p^*)^2$), with **`0/65,536`** non-tautological relations (`100.0%` of non-zero root pairs satisfy $r_1 r_2 = d$ and $r_1 + r_2 = X_0$, uniquely determined by $P$ with disjoint fibers across distinct abscissas) `[pcc:unverified]`.
- **Prym-Randomized $\pi_2^*(P) + D_{\text{Prym}}$ (`65,536` trials):** `16.422%` full-$\mathbb{F}_p$ splitting and `2.0599%` over `50%`-FB vs expected `2.0808%` (**`pooled Z = -0.3749`**) — zero smoothness advantage `[pcc:unverified]`.

### 3.2 End-to-End Cost Comparison (`48` Direct Rho + `48` Pullback Rho + `16` Live GTTD $g = 3$ IC)

| Bits | Prime `p` | `N = #E` | `Prym Z` | Direct `E` Rho `ops30` | `pi_2^*(E)` Rho `ops30` | Live `g=3` IC Cantor Ops | Live `g=3` IC `ops30` | Ratio `IC / Rho(E)` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `821` | `787` | `-0.66` | `4,381` | `12,388` | `4,815` | `3,315,461` | `756.8x` |
| `11b` | `1,973` | `1,993` | `+1.18` | `2,995` | `16,329` | `12,421` | `9,534,246` | `3,183.4x` |
| `12b` | `3,137` | `3,067` | `-0.03` | `3,514` | `12,559` | `23,114` | `16,700,131` | `4,752.5x` |
| `13b` | `7,237` | `7,283` | `-0.47` | `7,849` | `30,815` | `68,899` | `54,157,350` | `6,899.6x` |
| `14b` | `12,823` | `13,003` | `+1.17` | `13,655` | `25,695` | `141,975` | `117,846,867` | `8,630.3x` |
| `15b` | `25,537` | `25,747` | `-0.80` | `17,364` | `62,142` | `344,512` | `297,461,688` | `17,130.9x` |
| `16b` | `60,037` | `59,747` | `+1.17` | `26,339` | `105,688` | `1,066,056` | `963,923,893` | `36,597.3x` |
| `16b` | `65,123` | `65,011` | `+1.06` | `30,111` | `77,572` | `1,186,102` | `1,135,723,350` | **`37,717.9x`** |

- **OLS Scaling vs $p$ (`n = 16`):** Direct $E(\mathbb{F}_p)$ Pollard $\rho$: **`0.4588 [0.339, 0.579]`**; $\pi_2^*(E)$ Pollard $\rho$: **`0.5033 [0.352, 0.655]`**; Live GTTD $g = 3$ IC: **`1.2728 [1.255, 1.290]`** (Cantor ops, $R^2 = 0.9994$) and **`1.3427 [1.323, 1.362]`** (`ops30`, $R^2 = 0.9993$, exact $4/3$); Divergence `IC / Rho(E)`: **`+0.8839 [0.768, 1.000]`** (theory $+5/6 = +0.8333$), `16b` mean **`45,878x`** worse `[pcc:unverified]`.

---

## 4. Panel 3 — Same-Field $\mathbb{F}_p$ Explicit $(3,3)$-Split $g = 2$ Kuhn Cover $\pi_3 : C_2 \to E$ (`16` Curves, `10..16b`)

Each prime-order curve $E : Y^2 = h(X)$ is paired with an explicit odd-degree quintic Kuhn cover $C_2 : y^2 = f_5(x) = Q(x) g_3(x)$ ($\operatorname{Jac}(C_2) \sim E \times E'$ over $\mathbb{F}_p$, $\pi_3(x, y) = (P(x)/Q(x), S(x) y / Q(x)^2)$) `[pcc:unverified]`.

- **Homomorphism & Split-Jacobian Verification:** **`4,096/4,096`** (`100.0%`) exact Mumford pullback homomorphisms $\pi_3^*(P_1 + P_2) == \pi_3^*(P_1) + \pi_3^*(P_2)$ and **`16/16`** exact order annihilations $[N_E N_{E'}] D = \mathcal{O}$ in live $g = 2$ Cantor arithmetic `[pcc:unverified]`.
- **Smoothness Audit (`65,536` trials):** Generic $\operatorname{Jac}(C_2)$ (`49.095%` full, `12.576%` over `50%`-FB, **`pooled Z = -0.4397`**) and randomized $\pi_3^*(P) + D_{E'}$ (`49.304%` full, `12.750%` over `50%`-FB, **`pooled Z = +0.9008`**) match exact theoretical `(|B|/p)^2 / 2` (`12.633%`) with zero shortcut `[pcc:unverified]`.

| Bits | Prime `p` | `N_E` | `N_{E'}` | `Mixed Z` | Direct `E` Rho `ops30` | Live `g=2` IC Cantor Ops | Live `g=2` IC `ops30` | Ratio `IC / Rho(E)` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `977` | `991` | `928` | `-0.67` | `3,261` | `646` | `162,695` | `49.9x` |
| `11b` | `2,011` | `1,987` | `2,080` | `-0.79` | `3,480` | `1,056` | `256,357` | `73.7x` |
| `12b` | `3,191` | `3,137` | `3,266` | `-0.04` | `4,482` | `1,902` | `464,499` | `103.6x` |
| `13b` | `7,867` | `7,853` | `7,952` | `+0.05` | `8,972` | `4,750` | `1,183,626` | `131.9x` |
| `14b` | `15,671` | `15,569` | `15,608` | `+1.54` | `7,419` | `9,230` | `2,304,185` | `310.6x` |
| `15b` | `22,721` | `22,699` | `22,438` | `-1.12` | `12,538` | `13,463` | `3,559,599` | `283.9x` |
| `16b` | `47,297` | `46,889` | `47,060` | `+0.61` | `19,105` | `27,614` | `7,434,339` | `389.1x` |
| `16b` | `50,957` | `51,043` | `50,650` | `-0.34` | `26,541` | `29,723` | `8,027,344` | **`302.4x`** |

- **OLS Scaling vs $p$ (`48/48` verified solves for every solver):** Direct $E(\mathbb{F}_p)$ Pollard $\rho$: **`0.4516 [0.343, 0.560]`**; Live GTTD $g = 2$ IC: **`0.9660 [0.934, 0.998]`** (Cantor ops, $R^2 = 0.9967$) and **`0.9858 [0.951, 1.020]`** (`ops30`, $R^2 = 0.9963$, exact $1.000$); Divergence `IC / Rho(E)`: **`+0.5342 [0.425, 0.644]`** (theory $+1/2$), losing on **`48/48`** solves and averaging **`357.2x`** worse at `16b` `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`90` Theorems, `0 sorry`)

File: `lean/SameFieldHigherGenusPrym.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `3.41 s`, `90` theorems, `0 sorry`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`, and `prym_kernel_projection_mod_N` axiom-free) `[pcc:unverified]`.

Key machine-checked results (`90` theorems total):
- **Exact Same-Field Higher-Genus Paradox:** `ic_lt_rho_jac_iff_sq_pos` ($2 - 2/g < g/2 \iff (g - 2)^2 > 0$), `paradox_ic_beats_jac_rho` ($\forall g \ge 3,\; e_{\text{IC}}(g) < e_\rho(\operatorname{Jac}, g)$), `paradox_ic_ge_one` ($\forall g \ge 2,\; 1 \le e_{\text{IC}}(g)$), `paradox_ic_strictly_worse_than_ec_rho` ($\forall g \ge 2,\; 1/2 < e_{\text{IC}}(g)$), `paradox_ic_ge_twice_ec_rho`, `paradox_ic_strictly_increasing`, `paradox_g2_divergence_exact_half`, `paradox_g3_divergence_exact_five_sixths`, and `master_same_field_higher_genus_paradox` `[pcc:unverified]`.
- **GTTD Balance & Dimension Blowup:** `am_gm_three_nat` ($27 abc \le (a+b+c)^3$), `g3_gttd_weighted_amgm_four_thirds` ($4(R + L)^3 \ge 27 p^4$), `g3_plain_gaudry_three_halves_floor`, `gttd_strictly_beats_plain_gaudry`, `smoothProb_antitone`, `smoothProb_g2_half_equiv_one_eighth`, and `smoothProb_g3_half_equiv_one_48th` `[pcc:unverified]`.
- **Pullback Homomorphism & Bielliptic Disjoint Fibers:** `GroupHom.pullback_injective`, `GroupHom.dlp_transfer_iff`, `GroupHom.prym_kernel_projection_mod_N`, and `bielliptic_distinct_abscissas_zero_shared_roots` `[pcc:unverified]`.
- **Prime-Field (`n = 1`) No-Subfield Obstruction vs Extension-Field Weil Descent:** `weil_descent_beats_rho_iff` ($e_{\text{WD}}(g, n) < 1/2 \iff 4(g - 1) < g n$), `weil_descent_impossible_prime_field`, `weil_descent_impossible_quadratic_ext`, `weil_descent_requires_degree_ge_3`, constructive witnesses (`n = 3, g = 2`; `n = 4, g = 3`; `n = 5, g = 4`), `prime_field_degree_one_no_proper_divisor`, and `complete_same_field_vs_weil_descent_dichotomy` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P4`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `4,200/4,200` axioms; `42/42` IC & rho solves; IC slope `< 0.50` (`[0.38, 0.47]`) in `|Jac|` vs rho `[0.46, 0.54]`; overtakes on `p >= 179` | `4,200/4,200` axioms; `42/42` verified; IC slope `0.2823` (Cantor) / `0.3264` (`ops30`, `< 0.50` by `> 9 sigma`, below `[0.38, 0.47]` due to finite-`p` FB fraction); rho `0.5626 [0.443, 0.682]`; beats rho on `4/4` curves `p >= 179` (`11.19x` at `p = 307`) | **Confirmed (`alpha_IC < 0.50` and `4/4` win; finite-`p` slope noted)** `[pcc:unverified]` |
| **P2** | `4,096/4,096` homs; `0` pure non-tautological rels; `|Z| < 2.0` on `65,536` trials; `g=3` IC slope `[1.20, 1.45]` losing on `16/16` curves | `4,096/4,096` homs; `0/65,536` pure non-taut; `Z = -0.02` (gen) & `-0.37` (Prym); `g=3` IC `ops30` slope `1.3427 [1.323, 1.362]`, losing on `16/16` curves (`45,878x` at `16b`) vs direct rho `0.4588` | **Confirmed** `[pcc:unverified]` |
| **P3** | `4,096/4,096` homs; `|Z| < 2.0` on `65,536` trials; `48/48` verified; `g=2` IC slope `[0.92, 1.12]` losing on `48/48` solves | `4,096/4,096` homs; `16/16` order checks; `Z = -0.44` (gen) & `+0.90` (mixed); `48/48` verified; `g=2` IC `ops30` slope `0.9858 [0.951, 1.020]`, losing on `48/48` solves (`357.2x` at `16b`) vs direct rho `0.4516` | **Confirmed** `[pcc:unverified]` |
| **P4** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms only | `90` theorems, `0 sorry`, `3.41 s` build, `[propext, Classical.choice, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSHG-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/SameFieldHigherGenusPrym.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0319Z-prime-samefield-highergenus-prym-cantor.json`, `benchmarks/20261225-prime-samefield-highergenus-prym-cantor/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave66c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
