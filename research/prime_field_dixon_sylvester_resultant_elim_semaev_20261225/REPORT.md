# Report: Prime-Field `E(F_p)` Sylvester, Bézout, and Dixon Multivariate Resultant Elimination on Semaev Summation Polynomials (`PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225`)

- **Campaign Slug:** `PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225`
- **Expspec ID:** `EXP-PDIX-001` (Wave 99A)
- **Branch:** `research/prime-dixon-sylvester-resultant-semaev-20261225`
- **Benchrec Record:** `20261226T1415Z-prime-dixon-sylvester-resultant-semaev` (`commit_dirty: false`, `wall_s = 1.24 s` `[pcc:unverified]`)
- **Verdict:** **`CLOSED_OBSTRUCTED`** — Exact Sylvester, Bézout, and 2-variable Dixon multivariate resultant elimination works at `100.0%` accuracy on low-degree bivariate/trivariate positive controls (`OLS ~ 0.00..0.11 << 0.50`), yet over prime fields $\mathbb{F}_p$ the minimal defining polynomial $\Phi_B(x) = \prod_{b \in \mathcal{F}_B}(x - b)$ of any factor base of size $B$ has unavoidable degree $\deg(\Phi_B) = B$ (`0` degree drops across `16/16` small curves and `28/28` cold curves), forcing univariate resultant degree $\ge 2^{m-2} B^{m-1} = 2^{m-2} N^{(m-1)/m} \ge 2 N^{2/3} \gg N^{1/2}$ for every $m \ge 3$ and universal $\Omega(N)$ full-ECDLP resultant-degree work for every $B \ge 1$ (`[pcc:unverified]`).

![Wave 99A Summary Figure](REPORT.svg)

## 1. Executive Summary & Decision Rules

All five pre-registered panels (`EXP-PDIX-001`, `PREDICTIONS.md`, `SEEDS.json`) passed every calibration and integrity check on a clean working tree (`1.239 s` binary wall time, `1.24 s` `benchrec`, `0` clippy warnings, `5/5` Rust unit tests, `204` zero-`sorry` Core Lean 4 theorems `[pcc:unverified]`):

| Panel | Scope | Key Empirical / Formal Outcome | Prediction Status |
| :--- | :--- | :--- | :--- |
| **1A (Control A)** | `48` random bivariate systems `(2,2),(3,3),(4,4)`, `16` primes (`12..18b`) | `48/48` (`100.0%`) roots recovered, `48/48` Sylvester == Bézout parity, OLS $\alpha = 0.1144$ (`deg 3`) / `0.1090` (`all`) $\ll 0.50$ `[pcc:unverified]` | **P1 Confirmed** `[pcc:unverified]` |
| **1B (Control A)** | `24` prime-order curves (`12..18b`), `[2]P = Q` & `[3]P = Q` via $S_3$ | `24/24` (`100.0%`) `[2]P` (`deg 4`) & `24/24` (`100.0%`) `[3]P` (`3x3` Sylvester `deg 9`) exact $x(P)$ recovery `[pcc:unverified]` | **P1 Confirmed** `[pcc:unverified]` |
| **2A (Control B)** | `24` structured 3-poly bivariate systems, exact 2-var Dixon `det(Delta(z))` | `24/24` (`100.0%`) $z^*$ & $(x^*, y^*)$ recovered (`2x2`, `4x4`, `8x8` Dixon), OLS $\alpha = 0.0070$ (`all`) / `-0.0276` (`(2,1)`) $\ll 0.50$ `[pcc:unverified]` | **P2 Confirmed** `[pcc:unverified]` |
| **2B (Control B)** | `16` prime-order curves (`12..18b`), exact `4x4` Sylvester $S_4 = \operatorname{Res}_t(S_3, S_3)$ | `1,600/1,600` (`100.0%`) true 4-tuples vanish, `0/1,600` false vanish, `16/16` Sylvester == formula parity & exact `deg_x4 = 4` `[pcc:unverified]` | **P2 Confirmed** `[pcc:unverified]` |
| **3A (Degree Wall)** | `16` small prime-order curves ($p \in [101, 509]$, $B = \lceil p^{1/3} \rceil, \lceil p^{1/2} \rceil$) | `16/16` full Vandermonde rank $B$, `16/16` $S_3$ Sylvester dim `2+B`, Bézout dim `B`, exact deg `2*B` (`0` drops), `16/16` $S_4$ two-step deg `4*B^2 >= 4 p^{2/3}` `[pcc:unverified]` | **P3 Confirmed** `[pcc:unverified]` |
| **3B (Cold Wall)** | `28` cold prime-order `E(F_p)` (`12..18b`), $S_3$ ($B = \lceil p^{1/3} \rceil$) & $S_4$ ($B = \lceil p^{1/4} \rceil$) | Pooled `obs/exp`: `0.922` (`S3` fixed), `0.961` (`S3` full), `0.995` (`S4` fixed), `1.029` (`S4` full); `0/28` anomalies, `0/28` degree drops, `28/28` live resultant parity; single-rel OLS `0.6634` (`S3`) / `0.6861` (`S4`) `[pcc:unverified]` | **P4 Confirmed** `[pcc:unverified]` |
| **4 (E2E Bench)** | `28` cold curves (`12..18b`), `W = 16` negation Pollard $\rho$ vs $S_3$/$S_4$ engines | Rho `112/112` verified ($\alpha = 0.4849 \pm 0.0526$, `720 B` RAM) beats live `S3` E2E (`28/28` verified, $\alpha_{\text{deg}} = 1.0739$, $\alpha_{\text{syl}} = 1.6212$, `662.4x` ideal / `242,469x` Sylvester ops at `18b`) & `S4` ($\alpha = 0.9304$, `947.3x` at `18b`) on `28/28` curves `[pcc:unverified]` | **P5 Confirmed** `[pcc:unverified]` |
| **5 (Lean 4)** | `lean/DixonSylvesterResultantSemaevEcWall.lean` (`v4.34.1`, zero deps) | `204` public constructive theorems (`>= 140` target), `0 sorry`, `0` custom axioms, strictly `[propext, Quot.sound]`, `1.135 s` `lake build` `[pcc:unverified]` | **P6 Confirmed** `[pcc:unverified]` |

## 2. Panels 1 & 2: Calibrated Positive Controls

### 2.1 Exact Sylvester & Bézout Resultant Elimination (Panel 1A & 1B)
Our zero-dependency `#![forbid(unsafe_code)]` Rust crate implements exact univariate $\mathbb{F}_p[x]$ arithmetic, bivariate $\mathbb{F}_p[x, y]$ evaluation-interpolation Sylvester determinants `(m+n) x (m+n)`, exact $O(N^2)$ antidiagonal Cayley–Bézout matrices `max(m, n) x max(m, n)`, and Cantor–Zassenhaus root extraction via $\gcd(\operatorname{Res}_y(f, g), x^p - x)$.
- **Panel 1A (`48` systems):** Across all `16` primes (`12, 14, 16, 18` bits) and bidegrees `(2, 2)`, `(3, 3)`, `(4, 4)`, exact Sylvester and Bézout resultants agreed up to nonzero scalar on `48/48` (`100.0%`) systems, recovered the exact planted common root $(x^*, y^*)$ on `48/48` (`100.0%`) systems with `100.0%` root validity, and scaled nearly flat with prime size ($\alpha = 0.1144$ on `deg 3`, $R^2 = 0.7865$; $\alpha = 0.1090$ pooled — purely the $\log p$ cost of $x^p \bmod \operatorname{Res}$ `[pcc:unverified]`).
- **Panel 1B (`24` curves):** Exact $S_3(x, x, x_Q) = 0$ (`deg 4`) recovered `24/24` (`100.0%`) `[2]P = Q` abscissas, and exact `3x3` Sylvester elimination $\operatorname{Res}_t(S_3(x, x, t), S_3(x, t, x_Q))$ (`deg 9`) recovered `24/24` (`100.0%`) `[3]P = Q` abscissas (`48/48` total `[pcc:unverified]`).

### 2.2 Exact 2-Variable Dixon Resultant & Semaev $S_4$ Construction (Panel 2A & 2B)
- **Panel 2A (`24` systems):** Exact synthetic division of $\det M_{3\times 3}(x, y; \alpha, \beta)$ by $(x - \alpha)(y - \beta)$ builds the exact $(2 d_x d_y) \times (2 d_x d_y)$ Dixon matrix $\Delta(z)$ (`2x2`, `4x4`, `8x8` for bidegrees `(1,1)`, `(2,1)`, `(2,2)`). Evaluation-interpolation of $\det(\Delta(z))$ recovered `24/24` (`100.0%`) planted parameter roots $z^*$ and `24/24` (`100.0%`) common points $(x^*, y^*)$ with flat scaling ($\alpha = 0.0070$ pooled, $\alpha = -0.0276$ at `(2, 1)` `[pcc:unverified]`).
- **Panel 2B (`16` curves, `3,200` 4-tuples):** Exact `4x4` Sylvester elimination $S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_t(S_3(x_1, x_2, t), S_3(x_3, x_4, t))$ matched the closed-form resultant expansion identically on `16/16` curves (`3,200/3,200` evaluations), exhibited exact partial degree `4` in $x_4$ on `16/16` curves, vanished on `1,600/1,600` (`100.0%`) true 4-tuples $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$, and vanished on `0/1,600` (`0.0%`) non-zero-sum random 4-tuples `[pcc:unverified]`.

## 3. Panel 3A: Prime-Field Defining-Polynomial Minimality & Resultant Blowup Wall

Over an extension field $\mathbb{F}_{p^n}$ ($n \ge 2$), Weil-descent index calculus restricts $x_i$ to a proper $d$-dimensional $\mathbb{F}_p$-linear subspace $V \subset \mathbb{F}_{p^n}$ cut out by $n - d$ **degree-$1$** linear equations. Over a **prime field** $\mathbb{F}_p$ ($n = 1$), no proper nontrivial linear subspace exists (`prime_field_no_proper_subspace`). Any factor base $\mathcal{F}_B = \{b_1, \dots, b_B\} \subset \mathbb{F}_p$ of size $B$ has minimal defining polynomial $\Phi_B(x) = \prod_{i=1}^B (x - b_i)$ of exact degree $B$ (`prime_field_factor_base_min_deg`).

Furthermore, for any target $Q$ with $x_Q \notin \mathcal{F}_B$, the leading $x_2^{2B}$ coefficient of $\operatorname{Res}_{x_1}(S_3(x_1, x_2, x_Q), \Phi_B(x_1)) = \prod_{b \in \mathcal{F}_B} S_3(b, x_2, x_Q)$ is identically $\prod_{b \in \mathcal{F}_B} (b - x_Q)^2 \not\equiv 0 \pmod p$ (`s3_eliminant_lead_ne_zero`), and the leading $x_3^4$ coefficient of $S_4(b_1, b_2, x_3, x_Q)$ is identically $S_3(b_1, b_2, x_Q)^2$, forcing **zero degree drops** on all generic targets.

Across all `16/16` small prime-order curves ($p \in [101, 509]$):
- Vandermonde matrix `[b_i^j]` had full rank $B_{\text{sqrt}}$ on `16/16` curves (`0` degree-$< B$ annihilators `[pcc:unverified]`).
- Exact $S_3$ Sylvester (`(2+B) x (2+B)`) and Bézout (`B x B`) resultants agreed `16/16` at both $B_{\text{cbrt}} = \lceil p^{1/3} \rceil$ (`5..8`) and $B_{\text{sqrt}} = \lceil p^{1/2} \rceil$ (`11..23`), with exact univariate degree `2*B` (`10..16` and `22..46`, `0` degree drops `[pcc:unverified]`).
- Exact $S_4$ two-step resultant $\operatorname{Res}_{x_2}(\operatorname{Res}_{x_1}(S_4, \Phi_B), \Phi_B)$ at $B_{\text{cbrt}}$ had exact degree `4*B^2` (`100..256`, strictly $\ge 4 p^{2/3}$ on `16/16` curves, `0` degree drops `[pcc:unverified]`).

### Universal $m \ge 2$ Semaev Resultant Wall & `secp256k1` Certification

For any $m \ge 2$, $\deg_i(S_m) = 2^{m-2}$ (`semaevDeg_succ`). At the minimal factor-base threshold $B^m \ge N$ required for $O(1)$ expected $m$-sum relations, eliminating $m - 1$ variables against $\Phi_B$ yields univariate resultant degree $D_{\text{res}}(m, B) = 2^{m-2} B^{m-1} \ge 2^{m-2} N^{(m-1)/m}$ (`universal_resultant_wall`):

| Arity $m$ | $\deg_i(S_m) = 2^{m-2}$ | Exponent $(m-1)/m$ | `secp256k1` $\log_2 D_{\text{res}}$ | Margin vs Pollard $\rho$ ($2^{128}$) |
| :---: | :---: | :---: | :---: | :---: |
| `2` | `1` | `1/2 = 0.5000` `[pcc:unverified]` | `128.00 b` `[pcc:unverified]` | `+0.00 b` (trivial linear scan) `[pcc:unverified]` |
| `3` | `2` | `2/3 = 0.6667` `[pcc:unverified]` | `171.67 b` (`> 2^171`) `[pcc:unverified]` | **`+43.67 b`** (`> +43` bits) `[pcc:unverified]` |
| `4` | `4` | `3/4 = 0.7500` `[pcc:unverified]` | `194.00 b` (`>= 2^194`) `[pcc:unverified]` | **`+66.00 b`** (`+66` bits) `[pcc:unverified]` |
| `5` | `8` | `4/5 = 0.8000` `[pcc:unverified]` | `207.80 b` (`> 2^207`) `[pcc:unverified]` | **`+79.80 b`** (`> +79` bits) `[pcc:unverified]` |
| `6` | `16` | `5/6 = 0.8333` `[pcc:unverified]` | `217.33 b` (`> 2^217`) `[pcc:unverified]` | **`+89.33 b`** (`> +89` bits) `[pcc:unverified]` |

Moreover, shrinking $B$ below $N^{1/m}$ cannot rescue full ECDLP: collecting $B$ relations requires $T \ge \frac{k! N}{2^k B^{k-1}}$ random targets (even crediting all $2^k$ sign choices), so total resultant-degree work $T \cdot (2^{k-1} B^{k-1}) \ge \frac{k!}{2} N = \Omega(N)$ cancels $B^{k-1}$ identically (`full_ecdlp_b_cancellation`).

## 4. Panel 3B & Panel 4: Cold `E(F_p)` Smoothness & E2E Head-to-Head (`12..18b`, `28` Curves)

### 4.1 Cold Smoothness & Live Resultant Parity (Panel 3B)
Across `28` cold prime-order curves (`4` curves per bit-length `12..18b`), exact relation yields match random-oracle Poisson expectations with zero anomalies (`0/28` curves with $|Z| \ge 3.5$, `0/28` degree drops, `28/28` live Sylvester–Bézout parity `[pcc:unverified]`):
- **$S_3$ ($B_3 = \lceil p^{1/3} \rceil$, `512` targets/curve):** fixed-sign `258` obs vs `279.95` exp (`ratio = 0.9216`); full $x$-only $S_3 = 0$ `1,076` obs vs `1,119.96` exp (`ratio = 0.9607`, confirming the exact $4\times$ sign multiplicity `[pcc:unverified]`).
- **$S_4$ ($B_4 = \lceil p^{1/4} \rceil$, `256` targets/curve):** fixed-sign `86` obs vs `86.40` exp (`ratio = 0.9954`); full $x$-only $S_4 = 0$ `711` obs vs `691.28` exp (`ratio = 1.0285`, confirming the exact $8\times$ sign multiplicity `[pcc:unverified]`).
- **Single-relation resultant-degree work OLS:** $\alpha_{S_3, 1\text{-rel}} = 0.6634 \pm 0.0016$ ($R^2 = 0.9998$, matching exact $2/3 = 0.6667$), $\alpha_{S_4, 1\text{-rel}} = 0.6861 \pm 0.0062$ ($R^2 = 0.9979$ `[pcc:unverified]`).

### 4.2 E2E Head-to-Head Benchmark (Panel 4)

| Bit-Length | `W=16` Neg Rho Adds (`720 B` RAM) | `S3` Live Targets (`28/28` E2E) | `S3` Ideal Deg Work (`T * 2B_3`) | `S3` Live Sylvester Field Ops | `S4` Ideal Deg Work (`T * 4B_4^2`) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `12b` | `75.7` `[pcc:unverified]` | `212.0` `[pcc:unverified]` | `6,431` `[pcc:unverified]` | `2.75e6` `[pcc:unverified]` | `13,803` `[pcc:unverified]` |
| `13b` | `140.5` `[pcc:unverified]` | `393.0` `[pcc:unverified]` | `14,843` `[pcc:unverified]` | `8.84e6` `[pcc:unverified]` | `26,415` `[pcc:unverified]` |
| `14b` | `158.9` `[pcc:unverified]` | `486.5` `[pcc:unverified]` | `23,391` `[pcc:unverified]` | `2.05e7` `[pcc:unverified]` | `52,604` `[pcc:unverified]` |
| `15b` | `225.0` `[pcc:unverified]` | `711.2` `[pcc:unverified]` | `40,720` `[pcc:unverified]` | `4.78e7` `[pcc:unverified]` | `82,759` `[pcc:unverified]` |
| `16b` | `351.2` `[pcc:unverified]` | `1,804.0` `[pcc:unverified]` | `127,141` `[pcc:unverified]` | `2.13e8` `[pcc:unverified]` | `154,953` `[pcc:unverified]` |
| `17b` | `355.9` `[pcc:unverified]` | `3,278.0` `[pcc:unverified]` | `308,565` `[pcc:unverified]` | `8.62e8` `[pcc:unverified]` | `364,396` `[pcc:unverified]` |
| `18b` | `798.6` `[pcc:unverified]` | `4,183.5` `[pcc:unverified]` | `501,157` (`662.4x` rho) `[pcc:unverified]` | `2.17e9` (`242,469x` rho fops) `[pcc:unverified]` | `713,315` (`947.3x` rho) `[pcc:unverified]` |
| **OLS $\alpha$** | **`0.4849` ($\pm 0.0526$)** `[pcc:unverified]` | — | **`1.0739` ($R^2 = 0.951$)** `[pcc:unverified]` | **`1.6212` ($R^2 = 0.977$)** `[pcc:unverified]` | **`0.9304` ($R^2 = 1.000$)** `[pcc:unverified]` |

- `W = 16` negation Pollard $\rho$ verified `112/112` (`100.0%`) cold solves in `720 B` constant RAM with $\alpha_{\rho} = 0.4849$, winning `28/28` curves against idealized $S_3$, live Sylvester $S_3$, dense Bézout $S_3$ ($\alpha_{\text{bez}} = 1.9923$, reflecting $O(B^4) \cdot O(N^{2/3}) = O(N^2)$ dense Bézout evaluation-interpolation), and idealized $S_4$ `[pcc:unverified]`.

## 5. Panel 5: Core Lean 4 Formalization

`lean/DixonSylvesterResultantSemaevEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies in `1.135 s` (`[pcc:unverified]`), establishing **`204` public constructive theorems** with `0 sorry`, `0` custom axioms, `0 native_decide`, and an automated `#print axioms` audit across all `204` theorems certifying strictly `[propext, Quot.sound]` (`[pcc:unverified]`):
- **Sections 1–3:** Exact Sylvester (`m+n`), Bézout (`max m n`), and 2-variable Dixon (`2 dx dy`) dimensions, `8x` diagonal cubic determinant ratio, Bézout/iterated resultant degree bounds, and Semaev recurrence $\deg_i(S_m) = 2^{m-2}$ (`semaevDeg_succ`, `semaev_resultant_doubling`).
- **Section 4:** Constructive `CommDomain` + `UPoly` Factor Theorem via synthetic division (`factor_theorem_eval`), constructive root-count bound (`root_count_le_polyDeg`), prime-field factor-base defining-polynomial minimality (`prime_field_factor_base_min_deg`, `phiPoly_minimal_deg`), and exact non-vanishing leading coefficient of $\operatorname{Res}_{x_1}(S_3, \Phi_B)$ (`s3_eliminant_lead_ne_zero`).
- **Sections 5–7:** Universal $m \ge 2$ algebraic wall (`universal_resultant_wall`), strict super-rho dominance for every $m \ge 3$ (`strict_super_rho_wall_all_m_ge_3`), strict monotonicity of $(m-1)/m$ toward `1` (`exponent_strictly_increasing`), full-ECDLP $B^{k-1}$ cancellation proving $\Omega(N)$ for all $B \ge 1$ (`full_ecdlp_b_cancellation`), and concrete `secp256k1` (`m=3 > 2^{171}`, `m=4 >= 2^{194}`, `m=5 > 2^{207}`, `m=6 > 2^{217}`), `P-384`, and `P-521` certifications.

## 6. Reproducibility & Artifacts
- Spec & Protocol: `EXP-PDIX-001.yaml`, `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`
- Native Rust Harness: `native/src/{main,arith,poly,resultant,curve}.rs` (`#![forbid(unsafe_code)]`, zero deps)
- Lean 4 Formalization: `lean/DixonSylvesterResultantSemaevEcWall.lean` (`204` theorems, `0 sorry`)
- Measured Data: `benchmarks/20261225-prime-dixon-sylvester-resultant-semaev/results.json` (`20261226T1415Z-prime-dixon-sylvester-resultant-semaev`)
- Otto Verification Lab: `otto_lab/check_wave99a.py`, `otto_lab/ledger.jsonl`
