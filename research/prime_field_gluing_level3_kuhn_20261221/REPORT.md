# Level-3 `(3,3)`-Gluing & Degree-3 Chebyshev–Kuhn Extension Covers: 3-Stratum Pure-IC, Clifford–Riemann–Roch Conservation & Lean 4 Report

- **Study ID:** `GLUING-LEVEL3-AND-KUHN-EXTENSION-20261221` `[pcc:unverified]`
- **Lead Tested:** `LEAD-TRF-trace-level-gluing-and-kuhn-covers` (branch `research/prime-gluing-level3-kuhn-20261221`) `[pcc:unverified]`
- **Pre-Registered Falsifier Verdict:** **FALSE (`falsifier_fired = false` — closed for tested mechanism; Clifford–Riemann–Roch residual conservation holds across all three strata)** `[pcc:unverified]`
- **Benchrec Record:** `benchmarks/records/20261221T2129Z-prime-gluing-level3-kuhn.json` (`commit_dirty: false`, `136 / 136` blind `[x_secret]G = Q` recoveries checked) `[pcc:unverified]`

## 1. Executive Summary

We executed the frozen three-stratum experiment `GLUING-LEVEL3-AND-KUHN-EXTENSION-20261221` testing whether Galois-stable level-3 `(3,3)`-gluing or universal degree-3 Chebyshev–Kuhn coset-chain Cantor Pure Index Calculus (`C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b) -> E_{a,b}`) overcomes Clifford–Riemann–Roch residual conservation over prime fields `F_p` (`3 | t_E`) or on the non-square 2-torsion `C_1` complement of `(2,2)` / Ciani `(2,2,2)` Weil descent over quadratic (`F_{q^2}`) and cubic (`F_{q^3}`) extension fields `[pcc:unverified]`.

1. **Exact `GL_2(F_3)` Trace & Quadratic-Conjugate Laws + Prym Odd-Order Exclusion (`P1` holds):** Exhaustive census over `GL_2(F_3)` (`48` invertible matrices, formalized foundation-empty `[]` in `Level3KuhnGluing.lean`) shows `18 / 18` trace-zero matrices and `0 / 30` non-zero-trace matrices admit `det = -1` Frobenius reversals `X M = -M X` (`3 | t_E`) `[pcc:unverified]`. For quadratic-extension `(3,3)`-conjugate gluing (`M = V^2`, `det V = -q mod 3`, `t_E = tr(V)^2 - q mod 3`), `q == 2 mod 3` (`q = 101`) admits **`0` roots** under `3 | t_E` (complete Galois obstruction), while `q == 1 mod 3` (`q in {31, 61, 151}`) admits `12` roots whose `M = V^2` has irreducible order-4 characteristic polynomial `mu^2 + 1`, forcing `E[3]` kernel points into `F_{q^8}` `[pcc:unverified]`. Across `231` scanned prime-field `3 | t_E` curves on `7` primes, rational-2-torsion Prym covers match **`0 / 231` odd-order curves**, and `p == 2 mod 3` (`p in {251, 509, 2039}`) forces `3 | #E(F_p)` (`0` strictly prime-order `3 | t_E` curves) whereas `p == 1 mod 3` (`p in {271, 523, 1021, 2029}`) admits strictly prime-order `E(F_p)` `[pcc:unverified]`.
2. **Stratum 1 — Prime-Field `F_p` (`3 | t_E`, `p in {271, 523, 1021, 2029}`, `P2` holds):** Across `8 / 8` `(p, rep)` cells (`40 / 40` solves), universal degree-3 Kuhn coset-chain Cantor Pure-IC (`0` extra unknowns via dynamic factor-base coset translation, `1`-inversion Harley-Cantor probe, `0`-sqrt pair-polynomial matching) exhibits exact residual degree `deg_residual = 2` and costs **`582.38x–5,312.24x` more cold `FPM` than Pollard `rho`** (geomean **`1,406.09x`**), **`68.02x–634.37x` more cold `FPM` than matched-`|B|` native genus-1 Semaev `S_3`** (geomean **`164.02x`**), and **`3.16x–14.94x` more cold `FPM` than universal `(2,2)`-self-gluing** (geomean **`7.62x`**) `[pcc:unverified]`.
3. **Stratum 2 — Quadratic Extension `F_{q^2}` (`q in {31, 61, 101, 151}`, `3 | t_E`, Non-Square `C_1` Complement, `P3` holds):** On `#E(F_{q^2}) = 2 n` curves with non-square `C_1` and non-square `Delta_1` (`0` Vélu `ell in {2, 3, 5}` escapes to `4 | #E`), `C_{a,b}^{(3)}/F_{q^2}` solves `8 / 8` cells with `0` extra unknowns, but stays in genus `2` over `F_{q^2}` and costs **`206.71x–2,789.32x` more cold base-field `FPM` than native `F_{q^2}` `S_3`** (geomean **`736.61x`**) and **`1,127.02x–86,008.58x` more than Pollard `rho`** (geomean **`13,529.29x`**), whereas admissible `F_{q^2} -> F_q` reciprocal `(2,2)` Weil descent achieves **`4.09x–16.98x` lower cold `FPM` than `S_3`** at `q >= 61` (geomean **`9.68x`**) `[pcc:unverified]`.
4. **Stratum 3 — Cubic Extension `F_{q^3}` (`q in {11, 17, 23, 31}`): Panel 3A (`4 not | #E`) vs Panel 3B (Cold Vélu-Routed Ciani `(2,2,2)`):**
   - **Panel 3A (`P4a` holds):** Exhaustive `F_{q^3}` Vélu `ell in {2, 3, 5}` walks find **`0 / 8` Ciani `(2,2,2)` escapes**, and `kuhn_deg3_fq3` costs **`3,062.09x–18,282.99x` more cold `FPM` than native `F_{q^3}` `S_3`** (geomean **`7,027.55x`**) and **`16,793.17x–274,382.87x` more than Pollard `rho`** (geomean **`67,724.37x`**) `[pcc:unverified]`.
   - **Panel 3B (`P4b` primary confirmed, secondary cold-scan attribution recorded):** Starting from cyclic-`Z/4Z` non-direct-Ciani origin curves `E_0/F_{q^3}` (`#E_0 = 4 n`, only `1` rational 2-torsion root) routed cold via rational Vélu 2-isogeny `psi_2 : E_0 -> E_Ciani`, Vélu-routed Ciani `(2,2,2)` genus-3 descent over `F_q` achieves **`12.72x–485.02x` lower cold `FPM` than `kuhn_deg3_fq3`** across `8 / 8` cells (geomean **`141.76x`**) and **`8.86x–12.84x` fewer trials than native `F_{q^3}` `S_3`** at `q in {23, 31}` (`307` and `533` trials vs `2,721` and `6,741` at `rep 0`) `[pcc:unverified]`. However, `P4b`'s secondary cold-`FPM` crossover below `native_s3_fq3` did not occur (`S_3 / Velu-Ciani FPM = 0.0415x` geomean at `q >= 23`) because `enumerate_velu_neighbors` performed an exhaustive `O(q^3)` element scan (`29,791` field elements across `ell in {2, 3, 5}`, `~13.7M` cold search `FPM` at `q = 31` vs `~0.4M` Ciani `F_q` solve `FPM`) rather than `O(log(q^3))` polynomial `gcd(x^{q^3} - x, psi_ell(x))` root extraction `[pcc:unverified]`.

## 2. Empirical Results Across All Three Strata (`136 / 136` Blind Solves)

### 2.1 Stratum 1: Prime-Field `F_p` (`3 | t_E`, `p in {271, 523, 1021, 2029}`)

Representative `rep = 0` rows (`rep = 1` replicates agree in direction on all `4` primes; all `40 / 40` Stratum 1 solves recover exact `[x_secret]G = Q` `[pcc:unverified]`):

| `p` | `n = #E(F_p)` | `t_E` | `|B|` | Kuhn Deg-3 `FPM` (`trials`) | Twist `(2,2)` `FPM` (`trials`) | Self `(2,2)` `FPM` (`trials`) | Native `S_3` `FPM` (`trials`) | Pollard `rho` `FPM` (`steps`) | Kuhn / `rho` `FPM` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `271` | `281` | `-9` | `6` | `614,853` (`13,131`) | `81,698` (`3,225`) | `66,987` (`2,748`) | `1,715` (`156`) | `777` (`37`) | `791.32x` `[pcc:unverified]` |
| `523` | `521` | `3` | `9` | `630,882` (`13,875`) | `351,086` (`13,313`) | `87,747` (`3,341`) | `7,822` (`725`) | `677` (`25`) | `931.88x` `[pcc:unverified]` |
| `1021` | `971` | `51` | `12` | `1,882,034` (`42,291`) | `1,147,184` (`24,335`) | `339,587` (`7,310`) | `27,669` (`1,615`) | `767` (`32`) | `2,453.76x` `[pcc:unverified]` |
| `2029` | `2039` | `-9` | `18` | `5,759,652` (`131,777`) | `4,261,605` (`88,075`) | `480,019` (`9,771`) | `30,930` (`2,022`) | `2,281` (`130`) | `2,525.06x` `[pcc:unverified]` |

### 2.2 Stratum 2: Quadratic Extension `F_{q^2}` (`3 | t_E`, Non-Square `C_1` Complement)

Representative `rep = 0` rows on `#E(F_{q^2}) = 2 n` (`C_1` and `Delta_1` non-squares in `F_{q^2}`, `0` Vélu escapes to `4 | #E` across all `8 / 8` cells `[pcc:unverified]`):

| `q` (`q mod 3`) | `q^2` | `n` (`#E = 2n`) | `(3,3)` Conj Galois? | Kuhn `F_{q^2}` `FPM` (`trials`) | Native `S_3` `F_{q^2}` `FPM` (`trials`) | Pollard `rho` `FPM` | Kuhn / `S_3` `FPM` | Admissible `(2,2)` `F_q` vs `S_3` `FPM` |
| ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `31` (`1`) | `961` | `487` | Yes (`F_{q^8}`) | `2,699,214` (`17,298`) | `13,058` (`606`) | `2,395` | `206.71x` | `1.92x` (`3.61x` in `r1`) `[pcc:unverified]` |
| `61` (`1`) | `3,721` | `1,867` | Yes (`F_{q^8}`) | `34,972,209` (`192,295`) | `38,305` (`1,826`) | `1,321` | `912.99x` | `4.09x` (`11.04x` in `r1`) `[pcc:unverified]` |
| `101` (`2`) | `10,201` | `5,167` | **No (`0` roots)** | `175,507,174` (`968,097`) | `137,910` (`4,897`) | `4,921` | `1,272.62x` | `13.99x` (`16.30x` in `r1`) `[pcc:unverified]` |
| `151` (`1`) | `22,801` | `11,503` | Yes (`F_{q^8}`) | `444,750,392` (`3,026,279`) | `323,545` (`11,529`) | `5,171` | `1,374.62x` | `4.72x` (`16.98x` in `r1`) `[pcc:unverified]` |

### 2.3 Stratum 3: Cubic Extension `F_{q^3}` (`q in {11, 17, 23, 31}`) — Panel 3A & Panel 3B

Representative `rep = 0` rows (`56 / 56` Stratum 3 blind solves exact `[pcc:unverified]`):

| Sub-Panel & `q` | `q^3` | `n` | Vélu Status | Kuhn Deg-3 `F_{q^3}` `FPM` (`trials`) | Vélu-Ciani `(2,2,2)` `FPM` (`trials`) | Native `S_3` `F_{q^3}` `FPM` (`trials`) | Pollard `rho` `FPM` | Kuhn / Comparator `FPM` |
| :--- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| **3A** `q = 11` | `1,331` | `227` | `0 / 3` escapes | `83,378,077` (`160,781`) | Obstructed (`4 not | #E`) | `17,446` (`158`) | `4,965` | `4,779.21x` vs `S_3` `[pcc:unverified]` |
| **3A** `q = 17` | `4,913` | `809` | `0 / 3` escapes | `563,797,242` (`1,102,532`) | Obstructed (`4 not | #E`) | `82,058` (`891`) | `15,605` | `6,870.72x` vs `S_3` `[pcc:unverified]` |
| **3A** `q = 23` | `12,167` | `1,999` | `0 / 3` escapes | `1,988,385,405` (`3,899,625`) | Obstructed (`4 not | #E`) | `176,306` (`2,171`) | `34,113` | `11,278.04x` vs `S_3` `[pcc:unverified]` |
| **3A** `q = 31` | `29,791` | `14,821` | `0 / 1` escapes | `4,716,915,850` (`9,263,998`) | Obstructed (`4 not | #E`) | `1,044,027` (`11,370`) | `17,191` | `4,518.00x` vs `S_3` `[pcc:unverified]` |
| **3B** `q = 11` | `1,331` | `337` | `deg 2` (`1 -> 3` roots) | `63,544,063` (`122,484`) | `4,994,027` (`12,397`) | `20,948` (`211`) | `14,095` | `12.72x` vs Vélu-Ciani `[pcc:unverified]` |
| **3B** `q = 17` | `4,913` | `1,229` | `deg 2` (`1 -> 3` roots) | `325,130,863` (`635,430`) | `2,870,655` (`1,400`) | `135,434` (`1,513`) | `13,065` | `113.26x` vs Vélu-Ciani `[pcc:unverified]` |
| **3B** `q = 23` | `12,167` | `3,011` | `deg 2` (`1 -> 3` roots) | `1,851,686,299` (`3,632,914`) | `5,782,741` (`307`) | `226,680` (`2,721`) | `21,411` | `320.21x` vs Vélu-Ciani `[pcc:unverified]` |
| **3B** `q = 31` | `29,791` | `7,489` | `deg 2` (`1 -> 3` roots) | `6,848,883,553` (`13,447,664`) | `14,120,760` (`533`) | `552,778` (`6,741`) | `14,495` | `485.02x` vs Vélu-Ciani `[pcc:unverified]` |

## 3. Core Lean 4 Formalization (`lean/Level3KuhnGluing.lean`) & Otto Lab Audit (`otto_lab/`)

- **Core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, `17` audited declarations, `9` primary theorems, `0 sorry`, `0 native_decide`):** `lake build` and `tools/lean/AuditAxioms.lean` pass with `0` failures (`[]` foundation-empty axioms on `gl2_f3_anti_isometry_implies_trace_zero` and `gl2_f3_quadratic_conjugate_q_mod3_dichotomy`; standard core `{propext, Classical.choice, Quot.sound}` on `constructive_anti_commutant_trace_divisible_by_3`, `quadratic_conjugate_square_trace_identity`, `prym_rational_2torsion_odd_order_exclusion`, `classic_chebyshev_kuhn_degree3_cover_identity`, `universal_general_ab_kuhn_degree3_dual_covers`, `cover_pullback_prym_residual_tax`, and `clifford_riemann_roch_prime_field_conservation`) `[pcc:unverified]`.
- **Otto Lab (`otto_lab/ledger.jsonl`, `37` entries, head `sha256:6ee556f40ea41af12ffb1ff30fdf9f5fa0a9633822b376435f45c3a2a67e0a83`):** Preregistered 24-run counted-`FPM` experiment (`8` seeds across `baseline`, `treatment`, `control`) settles cleanly as **`refuted`** (`0` replay mismatches by `validator-1`), distilled into `dead_end` fact `c78dc3725c07`, paired with accepted `V0-certificate` (`lake build` check `0fc0db60a118`) and `V1-lean` (`cover_prym_residual_tax` kernel proof `9c72eb42101e`), passing `/home/adamburan/work/otto/bin/otto --lab otto_lab audit --reverify` with exit code `0` `[pcc:unverified]`.

## 4. Prediction Scorecard & Lead Disposition

| ID | Pre-Registered Prediction | Outcome | Measured Evidence `[pcc:unverified]` |
| :--- | :--- | :---: | :--- |
| **P1** | `GL_2(F_3)` trace law, `q == 2 mod 3` `0`-root conjugate obstruction, `0` Prym odd matches | **Confirmed** | `18 / 18` trace-0, `0 / 30` trace-nonzero; `12` vs `0` conjugate roots; `0 / 231` Prym matches `[pcc:unverified]` |
| **P2** | Stratum 1 `deg_residual = 2`, `8 / 8` recovery, `Kuhn / rho > 5x` & `Kuhn / S_3 > 3x` | **Confirmed** | `8 / 8` exact; `Kuhn / rho = 1,406.09x` geomean; `Kuhn / S_3 = 164.02x` geomean `[pcc:unverified]` |
| **P3** | Stratum 2 `0` extra unknowns, `Kuhn / S_3 > 2x`, `Kuhn / rho > 5x`, admissible `(2,2)` `< S_3` (`q >= 61`) | **Confirmed** | `8 / 8` exact; `Kuhn / S_3 = 736.61x`; `Kuhn / rho = 13,529.29x`; `(2,2)` `9.68x < S_3` `[pcc:unverified]` |
| **P4** | Stratum 3A `0` Ciani escapes & `Kuhn > S_3, rho`; 3B `Kuhn / Velu-Ciani > 3x` & `< S_3` at `q >= 23` | **Partial (3/4)** | `0 / 8` 3A escapes; 3B `Kuhn / Velu-Ciani = 141.76x` (`12.6x` trial win over `S_3`), but `O(q^3)` scan kept total `FPM > S_3` `[pcc:unverified]` |
| **P5** | `100%` blind & planted scalar recovery, `0` guard false accepts, `0` Lean `sorry` | **Confirmed** | `136 / 136` blind solves + `5 / 5` planted + `4 / 4` release tests + `17 / 17` Lean decls `[pcc:unverified]` |

**Disposition:** Because the pre-registered falsifier did not fire (`falsifier_fired = false`), `LEAD-TRF-trace-level-gluing-and-kuhn-covers` is **closed for this protocol**: universal degree-3 Chebyshev–Kuhn coset-chain covers eliminate auxiliary-factor unknown explosion (`0` extra unknowns) on every curve over `F_p`, `F_{q^2}`, and `F_{q^3}`, but without a Weil subfield descent they remain bound by Clifford–Riemann–Roch genus-2 residual conservation (`deg_residual = 2`) `[pcc:unverified]`. Follow-up engineering note for Ciani `(2,2,2)` routing: replacing `O(q^3)` brute-force `psi_ell` root scanning with `O(log(q^3))` polynomial `gcd(x^{q^3} - x, psi_ell(x))` eliminates the cold Vélu search overhead identified in Panel 3B `[pcc:unverified]`.
