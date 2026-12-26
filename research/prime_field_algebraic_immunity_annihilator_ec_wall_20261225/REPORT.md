# Wave 105A Report: Courtois–Meier Algebraic Immunity & Low-Degree `GF(2)` Annihilator Wall on Prime-Order `E(F_p)` (`EXP-PAIM-001`)

- **Campaign Slug:** `PRIME-ALGEBRAIC-IMMUNITY-ANNIHILATOR-COURTOIS-MEIER-EC-WALL-20261225`
- **Experiment ID:** `EXP-PAIM-001`
- **Verdict:** **CLOSED OBSTRUCTION** (`falsifier_triggered = false`) `[pcc:unverified]`
- **Clean-Tree Benchmark Record:** `20261226T1638Z-prime-algebraic-immunity-annihilator-ec` (`commit = 5b7ad2c647`, `commit_dirty = false`, `wall_s = 0.35 s`) `[pcc:unverified]`
- **Raw Evidence Artifact:** [results.json](file:///home/adamburan/work/wt-prime-algebraic-immunity-annihilator-ec-20261225/benchmarks/20261225-prime-algebraic-immunity-annihilator-ec/results.json) (`sha256: 67c07551e27157a7acde0ff4681e6fe2cb3d31da918a2b5199e70e612c81042c`) `[pcc:unverified]`
- **Formal Certification:** [AlgebraicImmunityAnnihilatorEcWall.lean](file:///home/adamburan/work/wt-prime-algebraic-immunity-annihilator-ec-20261225/research/prime_field_algebraic_immunity_annihilator_ec_wall_20261225/lean/AlgebraicImmunityAnnihilatorEcWall.lean) (`189` public constructive theorems, Core Lean 4 `v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only, `13.158 s` clean build) `[pcc:unverified]`
- **Visual Summary:** [REPORT.svg](file:///home/adamburan/work/wt-prime-algebraic-immunity-annihilator-ec-20261225/research/prime_field_algebraic_immunity_annihilator_ec_wall_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-algebraic-immunity-annihilator-ec-20261225/research/prime_field_algebraic_immunity_annihilator_ec_wall_20261225/REPORT.pdf)

---

## Executive Summary

A Boolean predicate $f : \mathbb{F}_2^n \to \mathbb{F}_2$ can have maximal algebraic normal form (ANF) degree $n - 1$ (completely immune to Dinur–Shamir cube attacks) and still fall to **Courtois–Meier algebraic attacks** (EUROCRYPT 2003) in $O(\binom{n}{d}^\omega)$ time whenever $f$ or $1 \oplus f$ admits a nonzero low-degree annihilator $g$ of degree $d \ll n / 2$ ($f \cdot g = 0$ or $(1 \oplus f) \cdot g = 0$). Across five preregistered empirical and formal panels, we demonstrate a complete **algebraic-immunity wall** for cold prime-order elliptic curves $E(\mathbb{F}_p)$ `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — High-Degree Low-`AI` Functions Broken):** Our zero-dependency `#![forbid(unsafe_code)]` Rust bit-packed `GF(2)` annihilator solver recovers **`24/24` (`100.0%`)** exact minimal-degree annihilators across $n \in \{8, 10, 12\}$: **`12/12`** affine-shifted monomial products of exact ANF degree `n - 1` collapse to `AI = 1` (`OLS slope = 0.0000 [0.0000, 0.0000]`), and **`12/12`** planted high-degree (`deg >= n - 2`) functions collapse to `AI = 2` (`OLS slope = 0.0000 [0.0000, 0.0000]`), with `100%` input verification across all $2^n$ points `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — $\mathbb{F}_2$-Linear & Quadratic $\mathbb{F}_p$ Maps Broken):** Across `24` primes (`8..12b`), exact `GF(2)` annihilator elimination recovers **`24/24`** linear parity predicates (`AI = 1`) and **`24/24`** planted full-rank quadratic predicates (`dim ker_{d=1} = 0`, `AI = 2`), `100%` verified on every $x \in \mathbb{F}_p$ `[pcc:unverified]`.
3. **Panel 3A (Exact Exhaustive Saturation on Cold Prime-Order `E(F_p)`):** Across **`16/16` (`100.0%`)** cold prime-order curves ($p \in [109, 509]$, `5` at `7b`, `5` at `8b`, `6` at `9b`), BOTH the cold inverse predicate $f_{\mathrm{inv}}(x(Q), y(Q)\mathbin{\&}1) = \mathrm{LSB}(k)$ and the cold forward predicate $f_{\mathrm{fwd}}(k) = \mathrm{LSB}(x([k]G))$ have **raw `dim ker == 0`** (`max_ker_dim_below_floor_half = 0`) for BOTH $f$ and $1 \oplus f$ at EVERY degree $d < \lfloor n/2 \rfloor$ (`d = 1, 2` on `7b`; `d = 1, 2, 3` on `8..9b`), saturating exact optimal cryptographic algebraic immunity **`AI == floor(n/2)`** (`AI = 3` on `7b`, `AI = 4` on `8..9b`; `0/16` low-`AI` curves) `[pcc:unverified]`.
4. **Panel 3B (Cold `12..18b` Subsampled Annihilator & Algebraic-Linearization Wall):** Across **`28/28`** cold prime-order `E(F_p)` curves (`28,000` cold targets $Q = [k]G$), exact `GF(2)` annihilator search on $(x(Q), y(Q)\mathbin{\&}1)$ finds **`dim ker == 0`** at $d \in \{1, 2\}$ for BOTH $f$ and $1 \oplus f$ on BOTH `LSB(k)` and `MSB(k)` (`28/28` curves), and held-out degree-`<= 2` Walsh–monomial ridge linearization (`700` train / `300` test) shows **`0/28` leaking curves**, **`0/28` cold solves**, `mean AUC = 0.5072` (`LSB: 0.5095`, `MSB: 0.5048`), `mean MI_bc = 0.00091` bits, and `max |Z| = 2.795 < 3.5` `[pcc:unverified]`.
5. **Panel 4 (Head-to-Head E2E Scaling Benchmark):** Live `W = 16` cycle-free negation Pollard $\rho$ solves **`112/112` (`100.0%`)** cold `12..18b` targets (`[k_rec]G == Q` verified, $O(1)$ RAM, `mean S_rho = 1.803`, `OLS = 0.5667 [0.4873, 0.6461]`), defeating Courtois–Meier algebraic linearization at optimal $\mathrm{AI} = \lfloor n/2 \rfloor$ on **`28/28` (`100.0%`)** curves, where monomial count scales at `OLS = 0.9586 [0.9412, 0.9761]`, sparse linear algebra at **`OLS = 1.9987 [1.9377, 2.0597]`**, and dense elimination at **`OLS = 2.9981 [2.9065, 3.0896]`** — already **`22,113,137x`** slower (sparse) and **`3.44e12x`** slower (dense) than Pollard $\rho$ at `18b` `[pcc:unverified]`.
6. **Panel 5 (Pure Core Lean 4 Formalization):** `189` constructive theorems in Core Lean 4 `v4.34.1` (`0 sorry`, `[propext, Quot.sound]` only) formally prove `GF(2)` annihilator ideal/symmetry laws, exact `AI = 1` high-degree monomial witnesses, `E(F_p)` negation-parity annihilator lifting, constructive pigeonhole Courtois–Meier existence, linear (`4^k <= (2k+1) C(2k,k)`) and Wallis quadratic (`4^(2k) <= (4k+1) C(2k,k)^2`) central-binomial lower bounds, and concrete **`secp256k1`** certification: **`C(256, 128) > 2^251`**, sparse algebraic attack **`C(256, 128)^2 > 2^502`** (**`+374` bits worse** than `2^128` Pollard $\rho$), and dense elimination **`C(256, 128)^3 > 2^753`** (**`+625` bits worse**) `[pcc:unverified]`.

---

## Panel 1 & Panel 2: Positive Controls (High-Degree Low-`AI` Functions & $\mathbb{F}_p$ Maps)

These positive controls verify that our exact bit-packed `GF(2)` RREF annihilator engine reliably breaks every genuinely vulnerable target—even when its ANF degree is maximal (`n - 1`) and completely immune to cube attacks `[pcc:unverified]`.

| Control Family | Instances | Input Domain | ANF Degree | Planted `AI` | Recovered `AI` | Input Check | `AI` OLS vs `n` |
|---|---:|---|---:|---:|---:|---:|---:|
| Panel 1A: Shifted Monomial Products | `12` (`n in {8,10,12}`) | `F_2^n` (`2^n` pts) | `n - 1` | `1` | `1` (`12/12`) | `12/12` (`100%`) | `0.0000 [0.0000, 0.0000]` |
| Panel 1B: Planted High-Deg `AI=2` | `12` (`n in {8,10,12}`) | `F_2^n` (`2^n` pts) | `>= n - 2` | `2` | `2` (`12/12`) | `12/12` (`100%`) | `0.0000 [0.0000, 0.0000]` |
| Panel 2A: $\mathbb{F}_2$-Linear Parity on $\mathbb{F}_p$ | `24` (`8..12b` primes) | `0..p-1` | `1` | `1` | `1` (`24/24`) | `24/24` (`100%`) | `0.0000` |
| Panel 2B: Planted Full-Rank Quadratic on $\mathbb{F}_p$ | `24` (`8..12b` primes) | `0..p-1` | `2` | `2` | `2` (`24/24`) | `24/24` (`100%`) | `0.0000` |

Every single positive-control instance (`72/72` total across Panels 1 and 2) was solved exactly and verified to satisfy $f(x) \cdot g(x) = 0$ (or $(1 \oplus f(x)) \cdot g(x) = 0$) on `100%` of inputs `[pcc:unverified]`.

---

## Panel 3A: Exact Exhaustive Algebraic Immunity Saturation on Cold Prime-Order `E(F_p)` (`16` Curves)

On `16` cold prime-order curves ($p \in [109, 509]$, selected strictly by a label-blind domain-size overdetermination filter $(N-1)/2 \ge C_{\le \lfloor n/2 \rfloor - 1}(n+1) + 8$ so every sub-optimal `GF(2)` system has strictly more rows than columns), we evaluated exact `GF(2)` annihilator kernels across $d = 1, \dots, \lfloor n/2 \rfloor$ for BOTH $f_{\mathrm{inv}}(x(Q), y(Q)\mathbin{\&}1) = \mathrm{LSB}(k)$ and $f_{\mathrm{fwd}}(k) = \mathrm{LSB}(x([k]G))$ `[pcc:unverified]`:

| Bit Length `n` | Curves | Prime `p` Range | Prime Order `N` Range | Sub-Optimal Degrees Tested | Max Raw `dim ker` Below `floor(n/2)` | Exact `AI(f_inv)` | Exact `AI(f_fwd)` | Optimal Saturated |
|---:|---:|---|---|---|---:|---:|---:|---:|
| `7b` | `5` | `[109, 113]` | `[127, 127]` | `d in {1, 2}` | `0` | `3` (`5/5`) | `3` (`5/5`) | **`5/5`** |
| `8b` | `5` | `[251, 251]` | `[277, 281]` | `d in {1, 2, 3}` | `0` | `4` (`5/5`) | `4` (`5/5`) | **`5/5`** |
| `9b` | `6` | `[467, 509]` | `[467, 499]` | `d in {1, 2, 3}` | `0` | `4` (`6/6`) | `4` (`6/6`) | **`6/6`** |
| **Total** | **`16`** | **`[109, 509]`** | **`[127, 499]`** | **All `d < floor(n/2)`** | **`0`** | **`floor(n/2)`** | **`floor(n/2)`** | **`16/16` (`100%`)** |

**Key Structural Note (Domain-Vanishing Ideal & Negation-Parity Lifting):** Because $Q = (x, y)$ and $-Q = (x, p - y)$ have opposite $y$-parity and opposite $\mathrm{LSB}(k)$ (since $p$ and $N$ are odd), $f_{\mathrm{inv}}(x, b) = b \oplus h(x)$. In Lean 4 (`isAnnihilator_parityLift_iff`), we prove that any annihilator $g(x, b) = g_0(x) \oplus b \cdot g_1(x)$ of $f_{\mathrm{inv}}$ splits into an annihilator $g_0$ of $h$ and an annihilator $g_0 \oplus g_1$ of $1 \oplus h$; thus parity tagging preserves full algebraic immunity while doubling the support size to $(N-1)/2$. Furthermore, choosing standard cryptographic primes near $2^n$ ensures the domain-vanishing ideal $I_d(\mathcal{D})$ is identically zero below $\lfloor n/2 \rfloor$, yielding **raw `dim ker == 0`** across all `16/16` curves (`0/16` low-`AI` curves) `[pcc:unverified]`.

---

## Panel 3B & Panel 4: Cold `12..18b` Generalization Wall (`28,000` Targets) & E2E Head-to-Head Benchmark (`112` Solves)

Across `28` cold prime-order `E(F_p)` curves (`4` per bit length `12..18b`, `1,000` cold targets per curve = `28,000` targets in Panel 3B; `4` cold targets per curve = `112` verified solves in Panel 4) `[pcc:unverified]`:

| Bits `n` | Curves | `d=1,2` `dim ker` | Mean `AUC(LSB)` | Mean `AUC(MSB)` | Max `|Z|` | Mean `MI_bc` (bits) | Live `W=16` Rho Ops (`S_rho`) | `D(n) = C_{<=n/2}` | CM Sparse `D^2 / Rho` | CM Dense `D^3 / Rho` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `0` (`4/4`) | `0.5158` | `0.5135` | `2.795` | `0.00179` | `118.0` (`1.975`) | `2,510` | `6.00e4x` | `1.51e8x` |
| `13b` | `4` | `0` (`4/4`) | `0.4988` | `0.5130` | `1.907` | `0.00106` | `125.6` (`1.519`) | `4,096` | `1.44e5x` | `5.91e8x` |
| `14b` | `4` | `0` (`4/4`) | `0.5242` | `0.5048` | `1.738` | `0.00065` | `201.2` (`1.665`) | `9,908` | `5.32e5x` | `5.27e9x` |
| `15b` | `4` | `0` (`4/4`) | `0.5047` | `0.4811` | `2.028` | `0.00101` | `249.0` (`1.478`) | `16,384` | `1.12e6x` | `1.84e10x` |
| `16b` | `4` | `0` (`4/4`) | `0.5061` | `0.5020` | `1.317` | `0.00018` | `394.4` (`1.697`) | `39,203` | `4.09e6x` | `1.60e11x` |
| `17b` | `4` | `0` (`4/4`) | `0.5178` | `0.5076` | `2.349` | `0.00044` | `629.9` (`1.857`) | `65,536` | `6.88e6x` | `4.51e11x` |
| `18b` | `4` | `0` (`4/4`) | `0.4991` | `0.5115` | `2.194` | `0.00123` | `1,152.1` (`2.427`) | `155,382` | **`2.21e7x`** | **`3.44e12x`** |
| **All** | **`28`** | **`0` (`28/28`)** | **`0.5095`** | **`0.5048`** | **`2.795`** | **`0.00091`** | **`112/112` (`S=1.803`)** | **OLS `0.9586`** | **OLS `1.9987`** | **OLS `2.9981`** |

### Log-Log Scaling Exponents (OLS vs $\log_2 N$, `28` curves `12..18b`) `[pcc:unverified]`
- **Live `W = 16` Negation Pollard $\rho$ (`112/112` exact verified cold solves):** `OLS = 0.5667`, 95% CI `[0.4873, 0.6461]` ($R^2 = 0.8827$, CI cleanly covers theoretical `0.50`), `O(1)` RAM `[pcc:unverified]`.
- **Courtois–Meier Monomial Count $\binom{n}{\lfloor n/2 \rfloor}$:** `OLS = 0.9586`, 95% CI `[0.9412, 0.9761]` ($R^2 = 0.9978$) `[pcc:unverified]`.
- **Courtois–Meier Sparse Linear Algebra $D(n)^2$:** `OLS = 1.9987`, 95% CI `[1.9377, 2.0597]` ($R^2 = 0.9937$), losing to Pollard $\rho$ on **`28/28` (`100.0%`)** curves `[pcc:unverified]`.
- **Courtois–Meier Dense Gaussian Elimination $D(n)^3$:** `OLS = 2.9981`, 95% CI `[2.9065, 3.0896]` ($R^2 = 0.9937$), losing to Pollard $\rho$ on **`28/28` (`100.0%`)** curves `[pcc:unverified]`.

---

## Panel 5: Pure Core Lean 4 Formalization (`189` Constructive Theorems)

[AlgebraicImmunityAnnihilatorEcWall.lean](file:///home/adamburan/work/wt-prime-algebraic-immunity-annihilator-ec-20261225/research/prime_field_algebraic_immunity_annihilator_ec_wall_20261225/lean/AlgebraicImmunityAnnihilatorEcWall.lean) compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies (no Mathlib), **`189` public constructive `theorem`s**, **`0 sorry`**, **`0` custom axioms**, **`0 native_decide`**, and standard axioms **`[propext, Quot.sound]` ONLY** (verified by `#print axioms`; clean `lake build` wall time `13.158 s`) `[pcc:unverified]`:

1. **Section 1 (`25` theorems):** Exact `GF(2)` (`Bool`) ring laws (`xor`, `and`, `not = true ^^ x`, characteristic `2`, distributivity).
2. **Section 2 (`30` theorems):** Exact Boolean annihilator semantics (`IsAnnihilator f g`), double-negation symmetry, ideal closure (`xor`, multiplication), complement exclusion (`f*g=0 ∧ (1+f)*g=0 → g=0`), and bijection/pullback invariance.
3. **Section 3 (`22` theorems):** High-degree low-`AI` witnesses (`isAnnihilator_monoProd_var`, `hasAnnihilator_shiftedMonoProd_deg1`, `hasAnnihilator_plantedAI2`) and exact `E(F_p)` negation-parity lifting (`isAnnihilator_parityLift_iff`).
4. **Section 4 (`24` theorems):** Constructive `GF(2)` linear evaluation, constructive `Fin` pigeonhole principle (`pigeonhole_fin`), `Fin k → Bool ≃ Fin (2^k)` bijection, rank-nullity kernel existence (`gf2_linear_map_has_nonzero_kernel`), and Courtois–Meier support-size annihilator existence (`courtois_meier_either_side_exists`).
5. **Section 5 (`26` theorems):** Pascal identity, absorption, central-binomial recursion `(k+1) C(2k+2, k+1) = 2(2k+1) C(2k, k)`, middle-term domination `C(2m, k) ≤ C(2m, m)`, full binomial sum `2^n`, and Courtois–Meier general half-degree bound `2^n < 2 * binomSum n ((n+1)/2)`.
6. **Section 6 (`22` theorems):** Linear central-binomial lower bound `4^k ≤ (2k+1) C(2k, k)` and exact **Wallis quadratic lower bound** `4^(2k) ≤ (4k+1) C(2k, k)^2` proved via the `+1` identity `(4k+5)(2k+1)^2 = 4(4k+1)(k+1)^2 + 1` `[pcc:unverified]`.
7. **Section 7 (`19` theorems):** Asymptotic exponential separation vs Pollard $\rho$: `2^(3k) * pollardRhoWork (2k) ≤ (4k+1) * cmSparseWork (2k)`.
8. **Section 8 (`21` theorems):** Concrete cryptographic certifications across `128b`, `192b`, `224b`, **`secp256k1` (`256b`)**, `384b`, and `512b`, proving `2^256 ≤ 257 * C(256, 128)`, **`C(256, 128) > 2^251`**, sparse algebraic attack **`C(256, 128)^2 > 2^502`** (**`+374` bits worse** than `2^128` Pollard $\rho$), and dense elimination **`C(256, 128)^3 > 2^753`** (**`+625` bits worse**) `[pcc:unverified]`.

---

## Pre-Registered Prediction Scorecard & Falsification Audit

| Prediction | Pre-Registered Criterion | Observed Outcome | Status |
|---|---|---|---|
| **P1.1 / P1.2** | `24/24` high-deg low-`AI` recovery (`12 AI=1`, `12 AI=2`), flat OLS `0.0000` | `24/24` (`12/12` + `12/12`), `100%` verified, OLS `0.0000` `[pcc:unverified]` | **CONFIRMED** |
| **P2.1 / P2.2** | `24/24` linear `AI=1` and `24/24` quadratic `AI=2` on `8..12b` primes | `24/24` linear + `24/24` quadratic, `100%` verified `[pcc:unverified]` | **CONFIRMED** |
| **P3A.1** | `16/16` cold curves saturate `AI >= floor(n/2)` (`dim ker == 0` below) | `16/16` exact `AI == floor(n/2)`, raw `max_ker_below = 0` (`0/16` low-`AI`) `[pcc:unverified]` | **CONFIRMED** |
| **P3B.1 / P3B.2** | `28/28` zero `d=1,2` ker; `0/28` leak, `AUC ~ 0.50`, `MI_bc < 0.005b`, `max |Z| < 3.5` | `28/28` zero ker, `0/28` leak, `AUC = 0.5072`, `MI_bc = 0.00091b`, `max |Z| = 2.795`, `0/28` solves `[pcc:unverified]` | **CONFIRMED** |
| **P4.1** | `112/112` Pollard $\rho$ (`OLS ~ 0.50`) beats CM (`sparse >= 1.80`, `dense >= 2.70`) on `28/28` | `112/112` verified (`OLS = 0.5667 [0.4873, 0.6461]`, `S = 1.803`) beats CM (`1.9987` / `2.9981`) on `28/28` `[pcc:unverified]` | **CONFIRMED** |
| **P5.1** | `>= 150` Core Lean 4 theorems, `0 sorry`, `< 15 s`, `secp256k1` `> 2^502` | `189` theorems, `0 sorry`, `[propext, Quot.sound]` only, `13.158 s`, `> 2^502` (`+374b`) `[pcc:unverified]` | **CONFIRMED** |

No falsification trigger fired (`falsifier_triggered = false`). Courtois–Meier low-degree `GF(2)` annihilator algebraic attacks on prime-order `E(F_p)` bit predicates are closed as an exponential obstruction (`Omega(4^n / n^2)` vs `O(2^{n/2})` Pollard $\rho$) `[pcc:unverified]`.
