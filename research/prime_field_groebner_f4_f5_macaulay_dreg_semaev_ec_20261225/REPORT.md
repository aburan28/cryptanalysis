# Wave 102D Report: Prime-Field $E(\mathbb{F}_p)$ Gröbner `F4`/`F5` & XL Macaulay Degree-of-Regularity Wall for Semaev $S_3$/$S_4$ + $\Phi_B$

**Campaign Slug:** `PRIME-GROEBNER-F4-F5-MACAULAY-DEGREE-OF-REGULARITY-SEMAEV-EC-20261225`  
**Experiment ID:** `EXP-PGRB-001`  
**Branch:** `research/prime-groebner-f4-f5-macaulay-dreg-semaev-ec-20261225`  
**Benchrec Record:** `benchmarks/records/20261226T1603Z-prime-groebner-f4-f5-macaulay-dreg-semaev-ec.json` (`commit_dirty: false`, `wall_s = 1.984 s` `[pcc:unverified]`)  
**Visual Summary:** [`REPORT.svg`](./REPORT.svg) | [`REPORT.pdf`](./REPORT.pdf)  
**Verdict:** **OBSTRUCTION CONFIRMED & FORMALLY CERTIFIED.** Prime-field $E(\mathbb{F}_p)$ Semaev $S_3$/$S_4$/$S_5$ + $\Phi_B(x_i) = 0$ systems exhibit **zero low-degree regularity collapse**: $\Phi_B$ cannot enter the Macaulay matrix $M_D$ for $D < B$, live $S_3 + \Phi_B$ systems solve only at $D_{\text{sol}} = 2B + 1 > 2B$ (`16/16` curves `[pcc:unverified]`), `28,000/28,000` cold prime-order $S_3$ targets are absolutely irreducible (`0` degenerate factorizations `[pcc:unverified]`), and `0/28` cold `12..18b` curves beat `W = 16` cycle-free negation Pollard rho (`112/112` verified, `1,664 B` RAM, `9,704.5x` faster than `m = 3` sparse `F4` at `18b` `[pcc:unverified]`). `225` zero-`sorry` Core Lean 4 theorems (`[propext, Quot.sound]` only) certify the universal $m \ge 3$ wall and concrete `secp256k1` bounds (`m = 3` columns $> 2^{173}$, sparse `F4` $> 2^{346}$, `+218` bits worse than `2^{128}` rho `[pcc:unverified]`).

---

## 1. Executive Summary & Preregistered Prediction Audit

| Prediction | Metric / Scope | Preregistered Band | Measured Result | Outcome |
| :--- | :--- | :--- | :--- | :--- |
| **P1** | Panel 1: Low-degree $\mathbb{F}_p$ (`48` systems, `16` primes `12..20b`) | `48/48` exact; OLS `sparse_fmuls` in `[-0.05, 0.05]` `[pcc:unverified]` | `48/48` (`100.0%`), `D <= 4`, OLS `0.0000` (`R^2 = 1.0000`) `[pcc:unverified]` | **PASS** |
| **P2** | Panel 2: $\mathbb{F}_2$ + $x_i^2 - x_i = 0$ (`32` systems, $n \in \{3..6\}$) | `32/32` exact at `D <= 3`; `cols_ml <= 2^n` `[pcc:unverified]` | `32/32` explicit & multilinear (`100%` parity), `max D = 3`, `cols_ml = 8, 15, 26, 42 <= 2^n` `[pcc:unverified]` | **PASS** |
| **P3A** | Panel 3A: Live $S_3 + \Phi_B$ (`16` curves, $B \in \{3..7\}$) | `16/16` `0` drops `D < B`, `D_sol = 2B + 1`, `sf` slope `[3.70, 4.40]` `[pcc:unverified]` | `16/16` `0` drops `D < B`, `16/16` `D_sol = 2B + 1`, `16/16` exact pair, `sf` slope `4.2865 [4.1996, 4.3735]` `[pcc:unverified]` | **PASS** *(note on `first_drop` below)* |
| **P3B** | Panel 3B: Cold $E(\mathbb{F}_p)$ (`28` curves `12..18b`, `28,000` targets) | `28,000/28,000` irred `S_3`; `28/28` `deg(Phi_B)=B`; `0/28` beat rho `[pcc:unverified]` | `28,000/28,000` irred `S_3`, `28/28` minimal `Phi_B`, `m=3/4/5` sparse slopes `1.275/1.309/1.241`, `0/28` beat rho `[pcc:unverified]` | **PASS** |
| **P4** | Panel 4: `W = 16` negation Pollard rho (`112` solves, `12..18b`) | `112/112` verified; OLS `ops30` `[0.44, 0.56]`; RAM `< 2 KiB`; `> 1000x` at `18b` `[pcc:unverified]` | `112/112` verified, OLS `0.5333 [0.4379, 0.6287]`, RAM `1,664 B`, `9,704.5x` (`m=3`) & `488,122.0x` (`m=4`) at `18b` `[pcc:unverified]` | **PASS** |
| **P5** | Panel 5: Core Lean 4 (`v4.34.1`, zero Mathlib) | `>= 150` theorems, `0 sorry`, `< 15 s`, standard axioms `[pcc:unverified]` | `225` theorems, `0 sorry`, `4.427 s` clean build, axioms `[propext, Quot.sound]` only `[pcc:unverified]` | **PASS** |

---

## 2. Panel 1 & Panel 2: Positive Controls (Instrument Validation)

### Panel 1 — Low-Degree Multivariate Systems over $\mathbb{F}_p$ (`48/48` Verified `[pcc:unverified]`)
Our zero-dependency `#![forbid(unsafe_code)]` Rust `grevlex` Macaulay engine (`native/src/lib.rs`) constructs $M_D$ by multiplying each input polynomial $f_i$ by every monomial of degree $\le D - \deg(f_i)$ and executes exact $\mathbb{F}_p$ Gaussian RREF. Across `16` primes spanning `12..20b` (`48` planted systems total `[pcc:unverified]`):

| Family | Count | $d_{\text{reg}}$ | Columns `C(n+D,n)` | Rows | Exact Rank | Mean `sparse_fmuls` | Mean `ops30` | Checked |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2var_quadratic` (`3` eqs) | `16` `[pcc:unverified]` | `3` | `10` | `9` | `9` (`null=1`) | `312.0` `[pcc:unverified]` | `582.0` `[pcc:unverified]` | `16/16` `[pcc:unverified]` |
| `2var_cubic` (`2` quad + `1` cub) | `8` `[pcc:unverified]` | `4` | `15` | `15` | `14` (`null=1`) | `842.0` `[pcc:unverified]` | `1,262.0` `[pcc:unverified]` | `8/8` `[pcc:unverified]` |
| `3var_bilinear` (`4` bil + `1` quad) | `8` `[pcc:unverified]` | `3` | `20` | `20` | `19` (`null=1`) | `1,472.0` `[pcc:unverified]` | `2,042.0` `[pcc:unverified]` | `8/8` `[pcc:unverified]` |
| `3var_quadratic` (`4` eqs) | `16` `[pcc:unverified]` | `4` | `35` | `40` | `34` (`null=1`) | `10,747.0` `[pcc:unverified]` | `11,767.0` `[pcc:unverified]` | `16/16` `[pcc:unverified]` |

Because $n$ and $d_{\text{reg}}$ are constant independent of $p$, the OLS log-log slope of `sparse_fmuls` and `ops30` against $\log_2(p)$ is identically **`0.0000`** (`95% CI [0.0000, 0.0000]`, $R^2 = 1.0000$ `[pcc:unverified]`), validating the `F4`/Macaulay engine.

### Panel 2 — $\mathbb{F}_2$ Field Equations $x_i^2 - x_i = 0$ & Multilinear Collapse (`32/32` Verified `[pcc:unverified]`)
Over $\mathbb{F}_2$, the degree-`2` field equations $x_i^2 - x_i = 0$ enter $M_D$ immediately at $D = 2$ and cap every monomial exponent at `1`, bounding the multilinear quotient dimension by $\sum_{d=0}^D \binom{n}{d} \le 2^n$. Across `32` planted unique-root quadratic systems ($n \in \{3, 4, 5, 6\}$, `8` per $n$, `2n` quadratics + `n` field equations `[pcc:unverified]`):

| Variables $n$ | Systems | Max $D_{\text{sol}}$ | Explicit $M_3$ Cols | Multilinear $M_3^{\text{ml}}$ Cols | Boolean Cap $2^n$ | Mean `sf` Explicit | Mean `sf` Multilinear | Parity |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `3` | `8` `[pcc:unverified]` | `3` `[pcc:unverified]` | `20` | `8` | `8` | `373.8` `[pcc:unverified]` | `103.4` `[pcc:unverified]` | `8/8` `[pcc:unverified]` |
| `4` | `8` `[pcc:unverified]` | `3` `[pcc:unverified]` | `35` | `15` | `16` | `2,355.6` `[pcc:unverified]` | `748.4` `[pcc:unverified]` | `8/8` `[pcc:unverified]` |
| `5` | `8` `[pcc:unverified]` | `3` `[pcc:unverified]` | `56` | `26` | `32` | `9,865.8` `[pcc:unverified]` | `3,425.8` `[pcc:unverified]` | `8/8` `[pcc:unverified]` |
| `6` | `8` `[pcc:unverified]` | `3` `[pcc:unverified]` | `84` | `42` | `64` | `34,431.4` `[pcc:unverified]` | `11,358.1` `[pcc:unverified]` | `8/8` `[pcc:unverified]` |

All `32/32` systems solve at $D \le 3$ with `100.0%` exact parity between explicit unquotiented $M_D$ and multilinear $M_D^{\text{ml}}$ (`[pcc:unverified]`), confirming why low-degree field equations enable `FPPR` Weil-descent Gröbner bases over $\mathbb{F}_{2^n}$.

---

## 3. Panel 3A: Live Prime-Field Semaev $S_3 + \Phi_B(x_i) = 0$ Macaulay Wall

On `16` small prime-order curves ($p \in [41, 251]$, $B \in \{3, 4, 5, 6, 7\}$ `[pcc:unverified]`), we formed the exact prime-field system $\{S_3(x_1, x_2, x_Q) = 0,\; \Phi_B(x_1) = 0,\; \Phi_B(x_2) = 0\}$ with total degree $\deg(S_3) = 4$ (leading term $x_1^2 x_2^2$) and $\deg(\Phi_B) = B$, sweeping the live Macaulay matrix $M_D$ across every degree $D = 2, 3, \dots, 2B + 1$:

| $B$ | Curves | $D_{\text{sol}}$ | Nullity at $2B$ (Hit / Empty) | Cols $(2B+3)(B+1)$ | Rows | Rank (`null=2`) | Mean Live `sparse_fmuls` | Mean Live `dense_fmuls` | Mean Full Dense Ops | Recovered |
| ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `3` | `3` `[pcc:unverified]` | `7` | `3 / 3` | `36` | `40` | `34` | `3,940.7` `[pcc:unverified]` | `6,207.3` `[pcc:unverified]` | `18,853.0` `[pcc:unverified]` | `3/3` `[pcc:unverified]` |
| `4` | `3` `[pcc:unverified]` | `9` | `3 / 3` | `55` | `63` | `53` | `14,281.3` `[pcc:unverified]` | `23,499.3` `[pcc:unverified]` | `69,271.0` `[pcc:unverified]` | `3/3` `[pcc:unverified]` |
| `5` | `3` `[pcc:unverified]` | `11` | `3 / 3` | `78` | `92` | `76` | `37,580.7` `[pcc:unverified]` | `69,209.7` `[pcc:unverified]` | `204,326.0` `[pcc:unverified]` | `3/3` `[pcc:unverified]` |
| `6` | `3` `[pcc:unverified]` | `13` | `3 / 3` | `105` | `127` | `103` | `79,275.7` `[pcc:unverified]` | `175,399.7` `[pcc:unverified]` | `513,764.0` `[pcc:unverified]` | `3/3` `[pcc:unverified]` |
| `7` | `4` `[pcc:unverified]` | `15` | `3 / 3` | `136` | `168` | `134` | `149,882.2` `[pcc:unverified]` | `374,950.5` `[pcc:unverified]` | `1,145,767.0` `[pcc:unverified]` | `4/4` `[pcc:unverified]` |

**Key empirical findings on Panel 3A (`[pcc:unverified]`):**
1. **Strict Exclusion Below $B$ (`16/16`):** For every $D < B$, $\Phi_B(x_1)$ and $\Phi_B(x_2)$ contribute literally `0` rows to $M_D$, producing `0` degree drops and `0` factor-base interaction (`16/16` curves `[pcc:unverified]`).
2. **Exact Solving Degree $D_{\text{sol}} = 2B + 1 > 2B$ (`16/16`):** At $D = 2B$, **both** planted factor-base sums and empty targets still have exact nullity `3` (`16/16`), so $M_{2B}$ cannot even distinguish a hit from a miss. Only at $D_{\text{sol}} = 2B + 1$ does nullity drop to `2`, exposing both the exact univariate quadratic $(x_2 - b_0)(x_2 - b_1) = 0$ and the linear sum $x_1 + x_2 = b_0 + b_1$ (`16/16` exact pair recoveries `[pcc:unverified]`).
3. **First Degree-Drop Nuance (Full Transparency):** `12/16` curves exhibited their first degree drop below $\min(4, B)$ at exact $D = 2B - 1$ (`10/10` for $B \in \{5, 6, 7\}$ and `2/3` for $B = 4$); all `3/3` $B = 3$ curves stayed undropped even further to $D = 2B = 6$, while one $B = 4$ curve ($p = 83$) had a single accidental cancellation at $D = B + 2 = 6$ that still left `nullity = 3` at $D = 8$ and required $D_{\text{sol}} = 9 = 2B + 1$ (`[pcc:unverified]`).
4. **Live Polynomial-Operation Explosion:** Regressing $\log_2(\text{cost})$ against $\log_2(B)$ across all `16` curves yields exact finite-$B$ OLS slopes of **`1.5720`** for columns (`R^2 = 0.9993`), **`4.2865`** (`[4.1996, 4.3735]`, `R^2 = 0.9988`) for live nonzero-skipping `sparse_fmuls` ($\Omega(B^4)$), **`4.8576`** (`[4.8024, 4.9128]`, `R^2 = 0.9996`) for live `dense_fmuls`, and **`4.8598`** (`[4.7802, 4.9394]`, `R^2 = 0.9992`) for full dense Gaussian elimination — climbing to **`5.3980`** (`[5.3480, 5.4481]`, `R^2 = 0.9997`) against $\log_2(D_{\text{sol}})$ as it converges asymptotically to `6.00` ($\Theta(B^6)$ `[pcc:unverified]`).

---

## 4. Panel 3B & Panel 4: Cold Prime-Order $E(\mathbb{F}_p)$ Wall vs `W = 16` Pollard Rho

Across `28` cold prime-order $E(\mathbb{F}_p)$ curves spanning `12..18b` (`4` curves per bit-length, `1,000` cold targets $Q = [k]G$ per curve = `28,000` cold targets `[pcc:unverified]`):
- **Absolute Irreducibility of $S_3$ (`28,000/28,000`, `100.0%`):** Every single cold target verified leading term $1 \cdot x_1^2 x_2^2$, primitive coprimality $c_1(x_Q) = -4 y_Q^2 \ne 0 \pmod p$, and the exact `5`-coefficient polynomial identity $\Delta_{x_1}(x_2) \equiv 16 y_Q^2 (x_2^3 + A x_2 + b_E) \pmod p$ (odd squarefree degree `3`, hence never a square over $\overline{\mathbb{F}_p}$; `0` degenerate factorizations `[pcc:unverified]`).
- **Minimal Factor-Base Defining Degree (`28/28`, `100.0%`):** At $B = \lceil N^{1/3} \rceil$, exact $\Phi_B(x) = \prod_{b \in \mathcal{F}_B}(x - b)$ had exact monic degree `B` with `0` degree drops on all `28/28` curves (`[pcc:unverified]`).
- **Head-to-Head Benchmark (`112/112` Rho Verified, `0/28` Curves Beat Rho `[pcc:unverified]`):**

| Bits | Mean $N$ | $m=3$ $B$ | $m=3$ Cols | $m=3$ Sparse `F4` (`Cols^2`) | $m=4$ Cols | `W=16` Rho Steps | `W=16` Rho `ops30` | `m=3` Sparse / Rho | `m=4` Sparse / Rho |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `12b` | `3,261` | `15.2` | `513.2` | `266,168` | `3,276.0` | `72.6` `[pcc:unverified]` | `597.4` `[pcc:unverified]` | `511.1x` `[pcc:unverified]` | `20,079.1x` `[pcc:unverified]` |
| `13b` | `6,642` | `19.2` | `801.2` | `646,310` | `5,611.8` | `110.1` `[pcc:unverified]` | `925.7` `[pcc:unverified]` | `758.1x` `[pcc:unverified]` | `36,494.1x` `[pcc:unverified]` |
| `14b` | `12,686` | `23.8` | `1,203.8` | `1,465,016` | `8,825.0` | `148.6` `[pcc:unverified]` | `1,232.2` `[pcc:unverified]` | `1,262.0x` `[pcc:unverified]` | `67,188.6x` `[pcc:unverified]` |
| `15b` | `20,886` | `27.8` | `1,626.8` | `2,661,342` | `11,725.8` | `173.0` `[pcc:unverified]` | `1,456.5` `[pcc:unverified]` | `2,073.7x` `[pcc:unverified]` | `105,135.7x` `[pcc:unverified]` |
| `16b` | `45,290` | `36.0` | `2,713.0` | `7,497,241` | `19,343.0` | `282.9` `[pcc:unverified]` | `2,350.7` `[pcc:unverified]` | `3,316.0x` `[pcc:unverified]` | `165,296.6x` `[pcc:unverified]` |
| `17b` | `86,144` | `44.5` | `4,103.5` | `16,971,481` | `29,700.8` | `425.3` `[pcc:unverified]` | `3,606.6` `[pcc:unverified]` | `5,127.3x` `[pcc:unverified]` | `264,688.7x` `[pcc:unverified]` |
| `18b` | `176,611` | `56.5` | `6,569.5` | `43,538,158` | `46,493.2` | `594.4` `[pcc:unverified]` | `5,034.4` `[pcc:unverified]` | `9,704.5x` `[pcc:unverified]` | `488,122.0x` `[pcc:unverified]` |

**Log-Log OLS Scaling Exponents in $\log_2(N)$ across all `28` cold curves (`12..18b`, `[pcc:unverified]`):**
- **`W = 16` Negation Pollard Rho (`112/112` verified, `1,664 B` constant RAM):** `ops30` slope **`0.5333`** (`[0.4379, 0.6287]`, `R^2 = 0.8356`), steps slope **`0.5267`** (`[0.4337, 0.6197]` `[pcc:unverified]`).
- **`m = 3` Macaulay ($d_{\text{reg}} = 2B$):** `Cols` slope **`0.6377`** (`[0.6302, 0.6451]`, asymptotic `2/3`), `Sparse F4` **`1.2754`** (`[1.2605, 1.2903]`, asymptotic `4/3`), `Dense F4` **`1.9130`** (`[1.8907, 1.9354]`, asymptotic `2.00` `[pcc:unverified]`).
- **`m = 4` Macaulay ($d_{\text{reg}} = 3B + 1$):** `Cols` slope **`0.6545`** (`[0.6362, 0.6728]`, asymptotic `3/4`), `Sparse F4` **`1.3090`** (`[1.2724, 1.3456]`, asymptotic `3/2` `[pcc:unverified]`).
- **`m = 5` Macaulay ($d_{\text{reg}} = 4B + 4$):** `Cols` slope **`0.6205`** (`[0.5822, 0.6589]`, asymptotic `4/5`), `Sparse F4` **`1.2411`** (`[1.1643, 1.3178]`, asymptotic `8/5` `[pcc:unverified]`).

Even at `18b`, the `m = 3` Macaulay **column count alone** (`6,569.5`) already exceeds Pollard rho's entire `ops30` budget (`5,034.4`), and sparse `F4` linear algebra loses by **`9,704.5x`** (`m = 3`) and **`488,122.0x`** (`m = 4` `[pcc:unverified]`).

---

## 5. Panel 5: Zero-Dependency Core Lean 4 Formalization (`225` Theorems)

File: [`lean/GroebnerF4F5MacaulayDregSemaevEcWall.lean`](./lean/GroebnerF4F5MacaulayDregSemaevEcWall.lean)  
Toolchain: `leanprover/lean4:v4.34.1` (zero Mathlib, `0 sorry`, `0` custom axioms, `0` `native_decide`, clean `lake build` in **`4.427 s`** `[pcc:unverified]`, `#print axioms` reports **`[propext, Quot.sound]`** only).

The `225` public constructive theorems certify:
1. **Binomial & Boolean Multilinear Cap (Sections 1–2, 8):** Exact closed forms for $C(n+D, n)$ ($n = 1..4$), strict monotonicity, $\sum_{d=0}^D \binom{n}{d} \le 2^n$ (`binomSum_le_pow_two`), and exact Panel 1/2/3A column counts (`[pcc:unverified]`).
2. **Prime-Field Factor-Base Exclusion (Section 3):** Via exact synthetic linear division modulo prime `p` (`synthDivLinear_eval_spec`, `root_transfers_to_quotient`, `nonzero_poly_deg_ge_num_roots`), any nonzero polynomial vanishing on `B` distinct elements of $\mathbb{F}_p$ has degree $\ge B$, proving `phi_B_excluded_from_macaulay_below_B` (`0` rows in $M_D$ for all $D < B$), contrasted against `f2_field_eq_enters_at_deg2` (`[pcc:unverified]`).
3. **Universal $m \ge 3$ Macaulay Wall (Sections 4–6):** For $d_{\text{reg}}(m, B) = (m - 1)(B - 1) + 2^{m-2}$:
   - $m = 3$ ($B^3 \ge N$): $\text{Cols}^3 \ge 8 N^2$ (`m3_cols_cubed_ge_8_N_sq`), $\text{sparseLA}^3 \ge 64 N^4$ (`m3_sparse_la_cubed_ge_64_N_pow4`), $\text{denseLA} \ge 8 N^2$, and $\rho < \text{Cols}$ for every $\rho^2 \le 2N$ (`m3_cols_strictly_gt_rho`);
   - $m = 4$ ($B^4 \ge N$): $\text{Cols}^4 \ge 2^8 N^3$, $\text{sparseLA}^4 \ge 2^{16} N^6$, $\text{denseLA}^4 \ge 2^{24} N^9$;
   - $m = 5$ ($B^5 \ge N$): $\text{Cols}^5 \ge 10^5 N^4$, $\text{sparseLA}^5 \ge 10^{10} N^8$;
   - Strictly worsening wall exponent $(m - 1)/m < m/(m + 1)$ (`universal_m_exponent_strictly_worsens`).
4. **Semaev $S_3$ Odd-Degree Discriminant Obstruction (Section 7):** `s3_discriminant_deg3_not_square` proves no square of a polynomial over an integral domain has degree `3` (`prodDeg d d != 3`), certifying why $\Delta_{x_1}(x_2) = 16 y_Q^2(x_2^3 + Ax_2 + b_E)$ prevents any degree-dropping factorization (`[pcc:unverified]`).
5. **Concrete `secp256k1` (`2^{256}`, Pollard Rho `2^{128}`) Certification (Section 9):**
   - `m = 3` ($B = 2^{86}$, $d_{\text{reg}} = 2^{87}$): $\text{Cols} > 2^{173}$ (`+45` bits above rho), $\text{sparseLA} > 2^{346}$ (`+218` bits), $\text{denseLA} > 2^{519}$ (`+391` bits `[pcc:unverified]`);
   - `m = 4` ($B = 2^{64}$): $\text{Cols} \ge 2^{194}$ (`+66` bits), $\text{sparseLA} \ge 2^{388}$ (`+260` bits `[pcc:unverified]`);
   - `m = 5` ($B = 2^{52}$): $\text{Cols} \ge 2^{211}$ (`+83` bits), $\text{sparseLA} \ge 2^{422}$ (`+294` bits `[pcc:unverified]`).

---

## 6. Reproducibility & Verification Trail

- **Clean-tree `benchrec`:** `20261226T1603Z-prime-groebner-f4-f5-macaulay-dreg-semaev-ec` (`commit_dirty: false`, `wall_s = 1.984 s`, `results.json` SHA-256 `4518fc058a0f80ae5cf6ac73cccb32097652a466a949906ddd34fec5dee2fa68` `[pcc:unverified]`).
- **Rust verification:** `cargo clippy --all-targets -- -D warnings` (`0` warnings), `timeout 15 cargo test --release` (`5/5` passed in `0.01 s` `[pcc:unverified]`).
- **Lean verification:** `timeout 120 lake build` (`4.427 s`, `225` theorems, `0 sorry`, `[propext, Quot.sound]` only `[pcc:unverified]`).
- **Otto certificate & prose audit:** `otto_lab/check_wave102d.py`, `otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md`.
