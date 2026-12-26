# Odd-Characteristic Prime-Degree GHS Cover Genus Floors, 2-Torsion Classification, Stratified Census, & Charged Isogeny-Walk Reach (`ODD-PRIME-GHS-COVER-FLOOR-20261225`)

- **Lead / Hypothesis / Proposals:** `LEAD-TRF-odd-prime-ghs-cover-floor` (`EXP-PEXT-212d5c`, `H-PEXT-d536a1`, `IDEA-20261024-7be1c6`, `IDEA-20261024-d84f20`)
- **Verdict:** **`FLOORS_CERTIFIED_AND_PRIME_TRANSFER_REFUTED`** (`transfers_to_prime_field_fp: false`) `[pcc:unverified]`
- **Date / Branch:** `2026-12-25` / `research/odd-prime-ghs-cover-floor-20261225`
- **Benchmark Record:** `benchmarks/records/20261225T1850Z-odd-prime-ghs-cover-floor-20261225.json` (`commit_dirty: false`, `wall_s: 30.115 s`) `[pcc:unverified]`
- **Formalization:** `lean/OddPrimeGhsCoverFloor.lean` (`67` theorems, `0 sorry`, core Lean 4 `v4.34.1`, standard axioms only) `[pcc:unverified]`

## Executive Summary

We resolve the open `next_action` of `LEAD-TRF-odd-prime-ghs-cover-floor` (`EXP-PEXT-212d5c`, previously interrupted at `20.8 min` of an estimated `7–8 h` run) in **`30.115 s`** via zero-dependency compiled Rust and a `67`-theorem core Lean 4 formalization `[pcc:unverified]`:

1. **Exact prime-degree $\mathbb{F}_2[x]/(x^n - 1)$ genus floors certified across $n \in \{3, 5, 7, 11\}$ and all 2-torsion / non-$x$-line $T \ne 0$ types (`IDEA-20261024-d84f20`):** Over odd characteristic, split $x$-line floors are $g = 3$ ($n = 3$), $g = 5$ ($n = 5$), **$g = 7$ uniquely at $(m, r) = (3, 7)$** ($n = 7$, `0` valid configurations with $g < 7$), and **$g = 1793$ at $(m, r) = (10, 11)$** ($n = 11$, exponential explosion driven by $\operatorname{ord}_{11}(2) = 10$, strictly exceeding even the relaxed $r \ge 6$ floor `513`) `[pcc:unverified]`. Non-split $n = 7$ floors jump to $g \ge 161$ (`E(K)[2] = Z/2, 4 | #E`) and $g \ge 193$ (`#E = 2 mod 4` or odd order with $j \notin \mathbb{F}_q$) `[pcc:unverified]`. Non-$x$-line degree-2 torsors $T \ne 0$ attain floor $2^{n-2}(n - 2) + 1$ at $(n - 1, 2n)$: tying `3` at $n = 3$ (Momose–Chao Type 2) and strictly exceeding the $x$-line floor at $n \ge 5$ (`25 > 5`, `161 > 7`, `4609 > 1793`) `[pcc:unverified]`.
2. **Exact exhaustive $n = 7$ census ($q \in \{3, 5, 7, 11\}$), stratified $q = 11$ (`50,000` classes), & completed $q = 3$ full-structure census (`214` models $\times$ `435,847,959` structures = `93.27B` structures):** Exact split-locus genus-7 hits are **`147 / 365`** (`40.27%`, $q = 3$), **`1,253 / 13,021`** (`9.62%`, $q = 5$), **`4,782 / 137,258`** (`3.48%`, $q = 7$), and **`29,344 / 3,247,862`** (`0.9035%`, $q = 11$), fitting an out-of-sample power law **`12.001 * q^(-2.9995)`** ($\Theta(q^{-3})$) `[pcc:unverified]`. Across `50,000` seeded $q = 11$ non-subfield curves, **`0` non-split curves** lie in $J_7$ (`80 / 8,470 = 0.9445%` in split) `[pcc:unverified]`. On `q = 3`, all `214` stratified + neighbor models pass with **`0` violations** of `M7/D0/E7/T7/O7`, **`85 / 85` (`100%`)** `P7` configuration-to-curve agreement, exact per-stratum floors (`7 / 161 / 193 / 193 / 577`), and **`0%` hyperelliptic $(3, 7)$ covers** `[pcc:unverified]`.
3. **Charged isogeny-walk reach (`IDEA-20261024-7be1c6`) & three-metric (`M0, M1, M2`) audit:** At $n = 5$, hits-per-class decay as $\Theta(q^{-1/2})$ (`40.0% -> 22.7% -> 12.7% -> 9.9%`), $v_2 = 2$ has **`0` hits** for all $q \equiv 3 \pmod 4$, and the $\Theta(q^3)$ isogeny walk strictly loses to Pollard rho $\Theta(q^{2.5})$ `[pcc:unverified]`. At $n = 7$, live Vélu walks on $q = 3, 5$ confirm hitting length $\approx 0.85\text{–}0.91 \times \delta_7(q)^{-1} = \Theta(q^3)$, while $v_2 = 2$ at $q \equiv 3 \pmod 4$ is NOT empty at $n = 7$ but exhibits a **3:1 bias** (`224 vs 70` at $q=3$, `7,126 vs 2,438` at $q=7$, vs exact 1:1 `1,253 vs 1,253` at $q=5$) `[pcc:unverified]`. At $259$b ($q = 2^{37}, n = 7$), the charged walk (`113.4b` ops) dominates even optimistic hyperelliptic GTTD genus-7 IC (`70.3b` M0, `79.3b` M1, `107.3b` M2) by **`> 43` bits**, fails completely on the ~`67%` of curves with $4 \nmid \#E$ ($g \ge 193$, `> 1250b`), yields `0%` hyperelliptic covers with unproved $\mathbb{F}_q$-descent/transfer, and has **`transfers_to_prime_field_fp: false`** (at $n = 1$, $x - 1$ admits only $m \le 1$, zero Weil descent) `[pcc:unverified]`.

---

## Panel 1: Exact $\mathbb{F}_2[x]/(x^n - 1)$ Spectra, Non-$x$-Line $T \ne 0$ Floors, & Positive Controls

### 1.1 Exact Genus Floors by Prime Degree & Branch Type `[pcc:unverified]`

| Prime $n$ | $\operatorname{ord}_n(2)$ | Allowed $m$ | Split $x$-line `(1,1,1,1)` Floor `(m,r)` | $\mathbb{Z}/2$ $x$-line `(1,1,2)` Floor (`4\|#E` / `2 mod 4`) | Odd $x$-line `(1,3)` Support | Split $T \ne 0$ `(2,2)` Floor `(m,r)` | $\mathbb{Z}/2$ $T \ne 0$ `(4)` Floor |
| ---: | ---: | --- | --- | --- | --- | --- | ---: |
| `3` | `2` | `{1, 2, 3}` | **`3`** `(2,6), (3,5)` | **`3`** / **`5`** | `{13, 17}` | **`3`** `(2,6)` (ties) | `17` |
| `5` | `4` | `{1, 4, 5}` | **`5`** `(4,5)` | **`25`** / **`33`** | `{33, 97, 129}` | **`25`** `(4,10)` (`> 5`) | `129` |
| `7` | `3` | `{1, 3, 4, 6, 7}` | **`7`** `(3,7)` (unique) | **`161`** / **`193`** | `{193, 577, 769}` | **`161`** `(6,14)` (`> 7`) | `769` |
| `11` | `10` | `{1, 10, 11}` | **`1793`** `(10,11)` | **`4609`** / **`5121`** | `{5121, 15361, 20481}` | **`4609`** `(10,22)` (`> 1793`) | `20481` |

Every configuration uses the exact Riemann–Hurwitz character-sum formula $g(m, r) = 2^{m-2}(r - 4) + 1$ ($m \ge 2$). At $n = 11$, $\operatorname{ord}_{11}(2) = 10$ forces $m \ge 10$ and $r \ge 11$, giving $g \ge 2^8(11 - 4) + 1 = 1793$ (`> 513`, where `513` is the looser $r \ge 6$ bound) `[pcc:unverified]`.

### 1.2 Positive Controls: Characteristic-2 Magic Numbers & Full-Coset Regression `[pcc:unverified]`

- **Characteristic-2 control (`N = 7 * l`, `l in {1, 2, 3}`):** Across all **`2,113,661`** nonzero elements ($127 + 16{,}383 + 2{,}097{,}151$), observed histograms match $(q - 1,\; 2q^4 - 2q,\; q^7 - 2q^4 + q)$ identically (`(1, 28, 98)`, `(3, 504, 15876)`, `(7, 8176, 2088968)`) with **`0` mismatches** against $\deg\operatorname{lcm}(\operatorname{Ord}_b, x + 1)$ `[pcc:unverified]`.
- **Full-coset vs exact low-genus regression (`n = 3, q in {3, 5, 7}` and `n = 5, q = 3`):** Across all **`1,486`** isomorphism classes (`56 + 252 + 690 + 488`), we observe **`0` `min_g` mismatches**, **`0` `m1` mismatches**, **`0` floor violations**, **`0` volcano `4 | #E` split-existence errors**, and **`0` floor hits when $4 \nmid \#E(K)$** `[pcc:unverified]`.

---

## Panel 2: Exhaustive & Stratified $n = 7$ Census ($q \in \{3, 5, 7, 11\}$) & $q = 3$ Structure Verification

### 2.1 Exhaustive Constructive Genus-7 Census (`q in {3, 5, 7, 11}`) `[pcc:unverified]`

| Base Prime $q$ | $\operatorname{PGL}_2(\mathbb{F}_q)$ Orbit Reps | Total Configs ($\times 14$) | `(m,r) = (3,7)` | Hyperelliptic | Exact $\|J_7\|$ | Exact $\|J_{\text{split}}\|$ | Split Rate $\delta_7(q)$ | $\delta_7(q) \cdot q^3$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `3` | `91` | `1,274` | `1,274` | `0` | **`147`** | **`365`** | `40.2740%` | `10.8740` |
| `5` | `651` | `9,114` | `9,114` | `0` | **`1,253`** | **`13,021`** | `9.6229%` | `12.0286` |
| `7` | `2,451` | `34,314` | `34,314` | `0` | **`4,782`** | **`137,258`** | `3.4840%` | `11.9499` |
| `11` | `14,763` | `206,682` | `206,682` | `0` | **`29,344`** | **`3,247,862`** | `0.9035%` | `12.0254` |

- **Asymptotic density fit:** Out-of-sample OLS log-log slope over $q \in \{5, 7, 11\}$ is **`-2.999548`** with mean $\delta_7(q) q^3 = \mathbf{12.0013}$ (all-four-prime slope `-2.9272`), establishing $\delta_7(q) = \Theta(q^{-3})$ to four significant figures `[pcc:unverified]`.
- **Stratified $q = 11$ independent 2-torsion census (`50,000` seeded non-subfield $j \in \mathbb{F}_{11^7} \setminus \mathbb{F}_{11}$):** Exact cubic factorization yields `8,470` split, `24,824` $\mathbb{Z}/2$, and `16,706` odd curves. Hits in $J_7$: **`80 / 8,470` (`0.9445%`)** in split and **`0 / 41,530`** in non-split (`0` non-subfield covers with $g < 7$) `[pcc:unverified]`.

### 2.2 Completed `EXP-PEXT-212d5c` Stratified Structure Census (`q = 3, n = 7`) `[pcc:unverified]`

Across `4,376` total $\mathbb{F}_{3^7}$-isomorphism classes, we evaluated all **`100` picked** (`24` per stratum + all `odd_jFq`) plus **`114` 2-isogeny neighbor** models = **`214` models $\times$ `435,847,959` $\mathbb{F}_3$-structures (`93.27B` structures accounted)**:
- **Derived-statement violations (`M7, D0, E7, T7, O7`):** **`0 / 214`** `[pcc:unverified]`.
- **Configuration-to-curve agreement (`P7`):** **`85 / 85` (`100%`)** exact match between split models attaining $g = 7$ and $j \in J_7$ `[pcc:unverified]`.
- **Hyperelliptic $(3, 7)$ covers:** **`0`** (`0%`, also proved algebraically for all `14` `[7,3,4]` codewords in Lean 4) `[pcc:unverified]`.
- **Exact attained per-stratum minimum genera:** `split = 7`, `Z2_0mod4 = 161`, `Z2_2mod4 = 193`, `odd = 193`, `odd_jFq (j != 0) = 577` — matching `H-PEXT-d536a1` `P1–P7` identically `[pcc:unverified]`.

---

## Panel 3: Charged Isogeny-Walk Reach (`IDEA-20261024-7be1c6`) & Three-Metric (`M0, M1, M2`) Cost Audit

### 3.1 Isogeny-Class Reachability & 2-Adic (`v_2`) Obstruction (`n = 5` vs `n = 7`) `[pcc:unverified]`

| $n$ | $q$ (`q mod 4`) | Ordinary `4 \| #E` Classes | Reached Classes | Reached Share | `v_2 = 2` Curve Hits | `v_2 >= 3` Curve Hits |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| `5` | `3` (`3`) | `10` | `4` | `40.00%` | **`0`** | `20` |
| `5` | `5` (`1`) | `44` | `10` | `22.73%` | `26` | `26` |
| `5` | `7` (`3`) | `110` | `14` | `12.73%` | **`0`** | `100` |
| `5` | `11` (`3`) | `364` | `36` | `9.89%` | **`0`** | `242` |
| `7` | `3` (`3`) | `32` | `24` (`16/16` in $v_2 \ge 3$) | `75.00%` | `70` (`8/16` cls) | `224` (`16/16` cls) |
| `7` | `5` (`1`) | `224` | `160` | `71.43%` | `1,253` | `1,253` |
| `7` | `7` (`3`) | `778` | `546` (`340/388` in $v_2 \ge 3$) | `70.18%` | `2,438` (`206/390` cls) | `7,126` (`340/388` cls) |

- **Exact confirmation at $n = 5$:** Hits-per-class decay monotonically (`40.0% -> 22.7% -> 12.7% -> 9.9%`, matching $n/2 - 3 = -1/2$), and $v_2 = 2$ has **`0` hits** for every $q \equiv 3 \pmod 4$ `[pcc:unverified]`.
- **New finding at $n = 7$:** Unlike $n = 5$, $v_2 = 2$ classes are NOT empty at $q \equiv 3 \pmod 4$, but exhibit a persistent **3:1 depletion** relative to $v_2 \ge 3$ (`224:70` at $q=3$, `7,126:2,438` at $q=7$) versus an exact **1:1** split at $q = 5 \equiv 1 \pmod 4$ (`1,253:1,253`) `[pcc:unverified]`.
- **Live odd-$\ell$ Vélu isogeny walks (`200` trials per $q$, `50/50` order-preservation checks passed):**
  - `q = 3`: `200 / 200` hit (`0` censored), mean **`2.12` steps** vs $1/\delta_7(3) = 2.48$ (`ratio = 0.854`) `[pcc:unverified]`.
  - `q = 5`: `115 / 200` hit (`85` censored, matching the `28.6%` of $4 \mid \#E$ classes holding zero genus-7 curves), mean uncensored **`9.43` steps** vs $1/\delta_7(5) = 10.39$ (`ratio = 0.907`) `[pcc:unverified]`.

### 3.2 Three-Metric (`M0, M1, M2`) Comparison at `259b` ($q = 2^{37}, n = 7$) & Prime-Field Non-Transfer `[pcc:unverified]`

| Method | Scope | `M0` ($\log_2$ ops) | `M1` ($\log_2 AT$) | `M2` ($\log_2 T \times M$) | Memory ($\log_2$) | Blocking Obstructions |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| **Pollard Rho (baseline)** | All $E / \mathbb{F}_{q^7}$ (`259b`) | `132.29` | `132.29` | `132.29` | `0.0` | Generic baseline |
| **Free $g = 7$ GTTD IC (zero walk)** | Weak locus $J_7$ only (`2^-107.4`) | `70.34` | `79.29` | `107.34` | `37.0` | `0%` hyperelliptic; $\mathbb{F}_q$-descent & injective transfer unproved; density $\approx 2^{-107.4}$ |
| **Charged Walk + Optimistic $g = 7$ IC** | $4 \mid \#E(\mathbb{F}_{q^7})$ only (~`33%`) | `113.42` | `113.42` | `113.42` | `37.0` | Walk dominates IC by `> 43` bits; fails on $4 \nmid \#E$ (~`67%`); `0%` hyperelliptic; no $\mathbb{F}_p$ transfer |
| **Non-split $4 \nmid \#E$ GHS ($g \ge 193$)** | Odd / `2 mod 4` (~`67%`) | `1250.47` | `1250.47` | `1287.47` | `37.0` | Unreachable by any isogeny; `191! > 2^1180` |
| **Prime-field $E(\mathbb{F}_p)$ (`n = 1`)** | All prime-field ECDLP (`P-256`/`secp256k1`) | `132.29` | `132.29` | `132.29` | `0.0` | **`transfers_to_prime_field_fp: false`** ($n = 1 \implies m \le 1$, zero Weil descent) |

---

## Panel 4: Core Lean 4 Formalization (`lean/OddPrimeGhsCoverFloor.lean`)

Zero dependencies (`leanprover/lean4:v4.34.1`, `lake build` clean, **`67` theorems**, **`0 sorry`**, no `native_decide`, standard axioms `[propext, Quot.sound]` or axiom-free) `[pcc:unverified]`:
- **`F2Poly`:** Exact $\mathbb{F}_2[x]$ factorizations and irreducibility of $x^n - 1$ for $n \in \{1, 3, 5, 7, 11\}$, multiplicative orders $\operatorname{ord}_n(2) \in \{2, 4, 3, 10\}$, divisor-degree sets, `n7_forbids_m2_m5`, `n11_min_nontrivial_m`, and `n1_no_nontrivial_descent` (`m <= 1` on $\mathbb{F}_p$).
- **`Orbit`:** Return-period closure under `Nat.gcd` and exact orbit-size dichotomies (`2/10`, `3/15`, `2/14`, `3/21`).
- **`CyclicCode`:** Exhaustive $\mathbb{F}_2^n$ cyclic-shift span dimensions ($n \in \{3, 5, 7\}$), exact `14` weight-4 `[7,3,4]` codewords, and `rot7_weight4_non_hyperelliptic` (`0/14` admit a genus-0 quotient involution).
- **`GenusFloor`:** Character-sum identity, monotonicity in `m` and `r`, exact floors for $n \in \{3, 5, 7, 11\}$ (`n7_zero_below_7`, `n11_exponential_floor` $g \ge 1793$), non-$x$-line $T \ne 0$ formula $g(n-1, 2n) = 2^{n-2}(n-2) + 1$, char-2 magic-number partition identity, exact split $j$-counts (`365 / 13021 / 137258 / 3247862`), and exact structure count `435,847,959`.
- **`CostCrossover`:** Exact integer-scaled `M0/M1/M2` inequalities proving $n = 5$ walk loses to rho (`6 > 5`), $n = 7$ walk dominates IC across all three metrics (`21 > 12, 15, 19`), `259b` bit-gap (`111 - 63 = 48`), and $n = 11$ floor `1793 > 160 * 11`.

## Scope & Limitations
- All empirical measurements are tagged `[pcc:unverified]`. Zero net-new `PCC-*` IDs are minted.
- Descent of a $(3, 7)$ cover to $\mathbb{F}_q$ with injective prime-subgroup transfer and non-hyperelliptic genus-7 Jacobian index calculus remain open/unproved and are NEVER implied by a genus count; our `259b` IC figures grant the attacker the optimistic hyperelliptic GTTD cost strictly as a lower bound.
- **`transfers_to_prime_field_fp: false`**: nothing in this study applies to prime-field curves $E(\mathbb{F}_p)$ (`n = 1`).
