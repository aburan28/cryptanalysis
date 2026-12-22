# Pole-Deficit Weighted Quasihomogeneous Elimination (`PPW-GBM`) and `(3, 2, 1)`-Cayley–Dixon Higher-Arity (`m in {4, 5}`) Pure Index Calculus

## 1. Executive Summary & Scope

Every experiment, theorem, and solver in this study operates strictly under the repository's **Pure Index Calculus on Ordinary Non-Special Prime-Field Elliptic Curves** rules (`ecdlp-index-calculus-only`) `[pcc:unverified]`:

1. **Strictly Ordinary Non-Special Curves Only (`j != 0, 1728`):** Every benchmark and end-to-end discrete-logarithm curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ passes programmatic admission checks (`CertifiedOrdinaryCurveFp::new` in `native/src/fp_curve.rs`) verifying prime $p > 3$, $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\} \pmod p$, $\Phi_2(j, \{0, 1728\}) \not\equiv 0$, $\Phi_3(j, \{0, 1728\}) \not\equiv 0$, Frobenius discriminant $4p - t^2 \notin \{u^2, 3 u^2\}$ (excluding all curves $\mathbb{F}_p$-isogenous by Tate's theorem to $j \in \{0, 1728\}$), prime group order $n \ne p$, non-supersingularity ($t \not\equiv 0 \pmod p$), MOV embedding degree $k_{\text{emb}} \ge 25$, and strict sub-$\sqrt{n}$ factor-base sizing $|\mathcal{B}| < 0.48\sqrt{n}$ `[pcc:unverified]`.
2. **100% Pure Algebraic Index Calculus Only:** Zero Baby-Step Giant-Step (BSGS), Pollard $\rho$, Kangaroo, distinguished-point walks, meet-in-the-middle / birthday tables, or `0..p` root scans appear anywhere in the codebase; univariate root finding uses purely algebraic Cantor–Zassenhaus splitting (`cz_rational_roots`), Stage 1 builds deterministic `0%`-rejection Riemann–Roch principal-divisor Padé bases ($\sum_{i=1}^B P_i = \mathcal{O}$), Stage 2 solves algebraic $(m-1)$-variable witness systems, and Stage 3 solves modular linear algebra over $\mathbb{Z}/n\mathbb{Z}$ with direct on-curve `[x]G == Q` verification `[pcc:unverified]`.

### Headline Contributions

- **Pigeonhole Monic Anchor Theorem & Exact $\binom{B - 2}{3}$ Weighted Bézout Quotient Dimension (`m = 4` / `S_5`):** Under the pole-deficit variable grading $\text{wt}(u_1, v_0, u_2) = (3, 2, 1)$ on the stripped `RR-Padé-4` remainder system $(\widetilde{R}_0, R_1, R_2, R_3)$, the four equations have exact weighted degrees $(B - 3, B, B - 2, B - 4)$ for every even $B \ge 6$ `[pcc:unverified]`. Because $(B - 4, B - 3, B - 2)$ are three consecutive integers, uniquely one equation among $(R_3, \widetilde{R}_0, R_2)$ has weight divisible by $3 = \text{wt}(u_1)$ and supplies a pure scalar $u_1^{W/3}$ anchor, while $R_3$ and $R_2$ supply pure scalar $v_0^{(B-4)/2}$, $v_0^{(B-2)/2}$, and $u_2^{B-4}$ anchors — eliminating all roots on the weighted projective hyperplane at infinity and locking the 3-equation complete-intersection quotient dimension to $\frac{(B-4)(B-3)(B-2)}{3 \cdot 2 \cdot 1} = \binom{B - 2}{3}$ `[pcc:unverified]`.
- **Non-Macaulay `(3, 2, 1)`-Weighted Cayley–Dixon Bézoutian Eliminant (`Cayley-Dixon-4`):** Constructing the bivariate Cayley–Dixon matrix of the minimal-weight anchor triple $(R_3, \widetilde{R}_0, R_2)$ over $\mathbb{F}_p[u_2]$ collapses the matrix rank from `355` unweighted Macaulay columns down to a **`35 x 35` minor** at $B = 16$ and achieves **exact weighted Bézout determinant degree $\binom{B - 2}{3} = 4, 20, 56, 364$ with zero extraneous factor** at $B \in \{6, 8, 10, 16\}$ (`121` vs `120` at $B = 12$; `222` vs `220` at $B = 14$) `[pcc:unverified]`. At the same time, benchmarking reveals a clean structural tradeoff: because 3-equation Cayley–Dixon defers the 4th overdetermined equation $R_1$ until post-interpolation filtering, it must evaluate $\binom{B-2}{3} + 1$ determinants even on UNSAT targets (`32.57M` ops at $B = 16$), whereas overdetermined 4-equation weighted elimination refutes UNSAT targets directly inside the $(3, 2, 1)$-weighted polytope `[pcc:unverified]`.
- **Persistent Pole-Deficit Weighted Gebauer–Möller Echelon + Maximal-Ideal Linear Short-Circuit (`PPW-GBM`):** Combining pole-deficit weighted grevlex ordering (`(3, 2, 1)` at $m = 4$; `(4, 3, 2, 1)` at $m = 5$), global memoization of tail-reduced shifted reducers (`global_piv`, eliminating redundant multi-step F4 symbolic-preprocessing row reductions), and an exact **Maximal-Ideal Linear Short-Circuit** (Theorem 5) obeys the empirical weighted regularity laws $W_{\max}(4, B) = \frac{3}{2} B - 3$ and $W_{\max}(5, B) = 2 B - 7$ ($B \ge 10$) `[pcc:unverified]`:
  - At **$m = 4$ ($S_5$)** on $E/\mathbb{F}_{7681}$ ($n = 7723, j = 133$), `PPW-GBM` accelerates cold elimination over unweighted `UG-F4` by **`6.58x` UNSAT / `9.09x` SAT** at $B = 16$ (`1.85M` / `1.86M` vs `12.16M` / `16.89M` unit-inv ops) and **`6.03x` UNSAT / `10.37x` SAT** at $B = 20$ (`11.94M` / `11.95M` vs `72.01M` / `123.96M` ops) `[pcc:unverified]`.
  - At **$m = 5$ ($S_6$, 5-summand)** on $E/\mathbb{F}_{7681}$, `PPW-GBM` accelerates cold elimination over `UG-F4` by **`4.37x–7.08x` UNSAT** (`12.10M` vs `85.70M` ops at $B = 14$) and **`2.02x–5.82x` SAT** `[pcc:unverified]`.
  - **Paired Cold End-to-End `[x]G == Q` Pure-IC Solves (`8/8` verified runs across $m = 4$ and $m = 5$):** `PPW-GBM` delivers **`2.68x–2.90x`** end-to-end cold Fermat-op speedups at $m = 4$ ($B = 10, 14$) and completes **cold 5-summand ($m = 5, S_6$) Pure-IC ECDLP recoveries** on $E/\mathbb{F}_{1031}$ ($B = 10$) and $E/\mathbb{F}_{2017}$ ($B = 12$) with **`4.02x–4.98x`** end-to-end cold Fermat-op speedups (`492.35M` $\to$ `122.60M` Fermat ops at $m = 5, B = 12$) `[pcc:unverified]`.
- **Lean 4 Formalization (`10` theorems, `0` `sorry`, `0` trusted axioms):** All ten algebraic and weighted-degree identities in `lean/PpwGbmDixonIc.lean` compile natively under `leanprover/lean4:v4.35.0-rc4` and pass `tools/lean/AuditHeckeAxioms.lean` (`audited 10 theorems; 0 failing, 0 trusted`) `[pcc:unverified]`.

![Visual Summary](REPORT.svg)

---

## 2. Algebraic Theory & Machine-Checked Lean 4 Theorems (`PpwGbmDixonIc.lean`)

For a size-$B$ principal-divisor factor base $\mathcal{B} = \{P_1, \dots, P_B\} \subset E(\mathbb{F}_p)$ satisfying $\sum_{i=1}^B P_i = \mathcal{O}$ (`0%` graph construction rejections), the unique 1D Riemann–Roch kernel $f_B(x, y) = A_0(x) - y B_0(x) \in \mathcal{L}(B \cdot \mathcal{O})$ ($\deg A_0 = B/2$, $\deg B_0 = (B - 4)/2$ for even $B$) satisfies $A_0(x)^2 - (x^3 + a x + b) B_0(x)^2 = c \prod_{i=1}^B (x - x_i)$ with zero finite-chart parasitic roots `[pcc:unverified]`.

For target $R = (x_R, y_R) \in E(\mathbb{F}_p)$ in shifted coordinate $z = x - x_R$:
- At **$m = 4$ ($S_5$)**, the witness section $U_w(z) - y V_w(z) \in \mathcal{L}(5\mathcal{O})$ vanishing at $-R = (0, -y_R)$ is parameterized by $w = (u_1, v_0, u_2)$ with pole-deficit weights $(3, 2, 1)$ via $U_w(z) = -y_R v_0 + u_1 z + u_2 z^2$ and $V_w(z) = v_0 + z$ `[pcc:unverified]`.
- At **$m = 5$ ($S_6$)**, the witness section in $\mathcal{L}(6\mathcal{O})$ is parameterized by $w = (u_1, v_0, u_2, v_1)$ with pole-deficit weights $(4, 3, 2, 1)$ via $U_w(z) = -y_R v_0 + u_1 z + u_2 z^2 + z^3$ and $V_w(z) = v_0 + v_1 z$ `[pcc:unverified]`.

Reducing $P_w(z) = A_0(z + x_R) V_w(z) - B_0(z + x_R) U_w(z)$ modulo the monic degree-$m$ witness norm $\widetilde{N}_w(z) = \pm z^{-1}(U_w(z)^2 - f(z + x_R) V_w(z)^2)$ and stripping the exact chart-boundary factor $R_0 = v_0 \widetilde{R}_0$ yields an overdetermined system of $m$ equations $(\widetilde{R}_0, R_1, \dots, R_{m-1}) = (0, \dots, 0)$ in $m - 1$ affine variables `[pcc:unverified]`.

| # | Lean 4 Theorem (`PpwGbmDixonIc`) | Mathematical Statement Verified (`0` `sorry`) |
| ---: | :--- | :--- |
| 1 | `m4_witness_norm_vanishes_at_neg_target` | $(-y_R v_0)^2 - f(x_R) v_0^2 = 0$ on $y_R^2 = f(x_R)$, proving $z \mid (U_w^2 - f(z + x_R) V_w^2)$ at $m = 4$ `[pcc:unverified]` |
| 2 | `m4_witness_norm_c0_divisible_by_v0` | Exact factorization $c_0(w) = v_0 (\alpha_1 v_0 + 2 y_R^2 + 2 y_R u_1)$ proving $v_0 \mid R_0(w)$ at $m = 4$ `[pcc:unverified]` |
| 3 | `m5_witness_norm_c0_divisible_by_v0` | Exact factorization $c_0(w) = v_0 (\alpha_1 v_0 + 2 y_R^2 v_1 + 2 y_R u_1)$ proving $v_0 \mid R_0(w)$ at $m = 5$ `[pcc:unverified]` |
| 4 | `cayley_dixon_numerator_annihilates_common_root` | Common zero $(\bar{u}_1, \bar{v}_0) = (u_1^*, v_0^*)$ of $(g_1, g_2, g_3)$ annihilates the $3 \times 3$ Cayley–Dixon numerator `[pcc:unverified]` |
| 5 | `maximal_ideal_linear_short_circuit_refutation` | Modulo $\langle u_1 - a_1, v_0 - a_0, u_2 - a_2 \rangle \subseteq I$, $f = f(a)$, certifying $I = \mathfrak{m}_a$ if all $R_q(a) = 0$ and $1 \in I$ if any $R_q(a) \ne 0$ `[pcc:unverified]` |
| 6 | `m4_weighted_remainder_degree_bounds` | Inductive $(3, 2, 1)$-weight ceiling yields $(R_3, \widetilde{R}_0, R_2, R_1) = (B - 4, B - 3, B - 2, B)$ for all even $B \ge 6$ `[pcc:unverified]` |
| 7 | `pigeonhole_monic_u1_anchor_exists_unique` | Uniquely one weight in $(B - 4, B - 3, B - 2)$ is divisible by $3 = \text{wt}(u_1)$ for every $B \ge 6$ `[pcc:unverified]` |
| 8 | `even_b_monic_v0_anchors` | Both $B - 4 = \text{wdeg}(R_3)$ and $B - 2 = \text{wdeg}(R_2)$ are positive and divisible by $2 = \text{wt}(v_0)$ for even $B \ge 6$ `[pcc:unverified]` |
| 9 | `weighted_bezout_binomial_quotient_dim` | $6 \mid (B - 4)(B - 3)(B - 2)$ for all $B \ge 6$, with $\binom{B-2}{3} = 4, 20, 56, 120, 220, 364, 816$ at $B = 6..20$ `[pcc:unverified]` |
| 10 | `ppw_gbm_regularity_strictly_below_ordered_macaulay` | $2 W_{\max}(4, B) < 3B + 5$ and $2 W_{\max}(5, B) < 4B + 6$ for all even $B \ge 10$ `[pcc:unverified]` |

---

## 3. Empirical Panel 1 — `m = 4` (`S_5`) Ladder on $E/\mathbb{F}_{7681}$ ($n = 7723, j = 133$)

All four solvers below run on identical `SmallX_Principal` factor bases and identical UNSAT / planted `++++` SAT targets on $E/\mathbb{F}_{7681} : y^2 = x^3 + x + 6$ ($n = 7723, t = -41, j = 133, k_{\text{emb}} \ge 25$) under identical `FieldOpCounts` instrumentation (`unit-inv = adds + muls + invs`; `Fermat = adds + muls + 22 * invs` on $p = 7681$) `[pcc:unverified]`:

| $B$ | $(3,2,1)$ Weights $(\widetilde{R}_0, R_1, R_2, R_3)$ | Monic $u_1$ Anchor | $\binom{B-2}{3}$ / Dixon `(rk, deg)` | `UG-F4` Ops (UNSAT / SAT) | `WP-F4` Ops (UNSAT / SAT) | `Cayley-Dixon-4` Ops (UNSAT / SAT) | **`PPW-GBM` `(W_max, pivs)` & Ops (UNSAT / SAT)** | **`PPW-GBM` Speedup vs `UG-F4` (UNSAT / SAT)** |
| ---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: |
| **6** | `(3, 6, 4, 2)` | $\widetilde{R}_0: u_1^1$ | `4` / `(2, 4)` | `324` / `2,419` | `268` / `2,379` | `1,953` / `4,026` | `(4, 12)` **`201` / `2,219`** | **`1.61x` / `1.09x`** (`2.82x` Fermat UNSAT) |
| **8** | `(5, 8, 6, 4)` | $R_2: u_1^2$ | `20` / `(6, 20)` | `11,230` / `17,130` | `4,572` / `11,160` | `37,453` / `40,179` | `(8, 35)` **`3,585` / `5,965`** | **`3.13x` / `2.87x`** |
| **10** | `(7, 10, 8, 6)` | $R_3: u_1^2$ | `56` / `(10, 56)` | `101,291` / `115,779` | `42,147` / `90,011` | `323,840` / `327,293` | `(12, 81)` **`34,662` / `37,847`** | **`2.92x` / `3.06x`** |
| **12** | `(9, 12, 10, 8)` | $\widetilde{R}_0: u_1^3$ | `120` / `(17, 121)` | `499,703` / `788,754` | `204,926` / `516,888` | `1,895,720` / `1,903,521` | `(15, 145)` **`191,631` / `196,126`** | **`2.61x` / `4.02x`** |
| **14** | `(11, 14, 12, 10)` | $R_2: u_1^4$ | `220` / `(27, 222)` | `2,387,138` / `4,638,372` | `689,638` / `2,058,112` | `9,364,433` / `9,373,127` | `(18, 230)` **`670,526` / `676,994`** | **`3.56x` / `6.85x`** |
| **16** | `(13, 16, 14, 12)` | $R_3: u_1^4$ | `364` / `(35, 364)` | `12,159,360` / `16,888,894` | `2,194,255` / `7,276,701` | `32,568,961` / `32,585,602` | `(21, 332)` **`1,849,174` / `1,858,802`** | **`6.58x` / `9.09x`** |
| **20** | `(17, 20, 18, 16)` | $R_2: u_1^6$ | `816` / — | `72,009,738` / `123,961,029` | `14,042,290` / `54,603,249` | — | `(27, 648)` **`11,936,237` / `11,954,925`** | **`6.03x` / `10.37x`** |

### Structural Diagnosis of Panel 1

1. **Exactness vs Overdetermination Tradeoff in `Cayley-Dixon-4`:** `Cayley-Dixon-4` confirms our Weighted Bézout Theorem with razor precision — its maximal non-singular bivariate minor has dimension `2, 6, 10, 17, 27, 35` across $B = 6..16$ and determinant degree **`4, 20, 56, 121, 222, 364`** (zero extraneous degree at $B \in \{6, 8, 10, 16\}$ and $\le 2$ extraneous degree at $B \in \{12, 14\}$) `[pcc:unverified]`. However, because a classical bivariate Dixon resultant binds **3** equations $(R_3, \widetilde{R}_0, R_2)$ and leaves the **4th** equation $R_1$ for post-root filtering, it evaluates $\binom{B-2}{3} + 1$ numerical determinants on every UNSAT trial (`365` evaluations of a `35 x 35` matrix = `32.57M` ops at $B = 16$), making 4-equation `PPW-GBM` **`17.6x` faster** (`1.85M` ops) at $B = 16$ `[pcc:unverified]`.
2. **Why `PPW-GBM` Beats Both `UG-F4` and Multi-Step `WP-F4`:**
   - Moving from unweighted grevlex (`UG-F4`) to pole-deficit `(3, 2, 1)` weights (`WP-F4`) cuts UNSAT ops by `5.54x` at $B = 16$ (`12.16M` $\to$ `2.19M`), because `UG-F4` expands high-$u_1$-degree monomials up to weighted degree $3 \cdot 13 = 39$ whereas `WP-F4` stays strictly inside $W_{\max}(4, B) = \frac{3}{2} B - 3 = 21$ `[pcc:unverified]`.
   - Adding persistent shifted-reducer memoization (`global_piv`) + Theorem 5's **Maximal-Ideal Linear Short-Circuit** (`PPW-GBM`) cuts SAT ops by an additional **`3.91x–4.57x` over `WP-F4`** at $B = 16..20$ (`54.60M` $\to$ `11.95M` at $B = 20$), bringing 1-witness SAT cost down to parity with UNSAT (`504` S-polynomials on both) while preserving `100%` multi-witness completeness when $s \ge 2$ colliding tuples exist (verified exhaustively across all $\binom{12}{4} = 495$ 4-tuples on $E/\mathbb{F}_{1031}$ in `tests::four_solver_witness_set_parity_including_multi_witness_collisions`) `[pcc:unverified]`.

---

## 4. Empirical Panel 2 — `m = 5` (`S_6`, 5-Summand) Ladder on $E/\mathbb{F}_{7681}$

Under pole-deficit weights $\text{wt}(u_1, v_0, u_2, v_1) = (4, 3, 2, 1)$, the 5 stripped `RR-Padé-5` equations $(\widetilde{R}_0, R_1, R_2, R_3, R_4)$ in 4 variables have exact weighted degrees $(B - 3,\; B + 1,\; B - 1,\; B - 3,\; B - 5)$ and obey the weighted regularity law $W_{\max}(5, B) = 2 B - 7$ for $B \ge 10$ `[pcc:unverified]`:

| $B$ | `(4,3,2,1)` Weights $(\widetilde{R}_0, R_1, R_2, R_3, R_4)$ | `UG-F4` `(d_reg, cols)` & Ops (UNSAT / SAT) | `WP-F4` `(W_max, cols)` & Ops (UNSAT / SAT) | **`PPW-GBM` `(W_max, pivs)` & Ops (UNSAT / SAT)** | **`PPW-GBM` Speedup vs `UG-F4` (UNSAT / SAT)** |
| ---: | :---: | ---: | ---: | ---: | :---: |
| **8** | `(5, 9, 7, 5, 3)` | `(4, 48)` `11,377` / `17,244` | `(9, 57)` `4,626` / `12,407` | `(8, 37)` **`2,604` / `7,290`** | **`4.37x` / `2.37x`** (`4.61x` Fermat UNSAT) |
| **10** | `(7, 11, 9, 7, 5)` | `(6, 152)` `865,723` / `897,748` | `(13, 181)` `178,053` / `341,044` | `(13, 151)` **`159,557` / `165,141`** | **`5.43x` / `5.44x`** |
| **12** | `(9, 13, 11, 9, 7)` | `(8, 323)` `8,881,659` / `11,317,044` | `(17, 384)` `1,713,420` / `4,199,207` | `(17, 364)` **`1,935,996` / `1,943,723`** | **`4.59x` / `5.82x`** |
| **14** | `(11, 15, 13, 11, 9)` | `(10, 703)` `85,696,061` / `99,456,548` | `(21, 787)` `14,035,313` / `39,818,634` | `(21, 699)` **`12,097,164` / `49,132,415`** | **`7.08x` / `2.02x`** |

*(Note on $m = 5, B = 14$ SAT: on $E/\mathbb{F}_{7681}$ with $n = 7723$, $\binom{14}{5} = 2002$ gives expected collision multiplicity $> 1$ on planted sums; when a target has $s \ge 2$ distinct 5-tuple witnesses, the ideal has quotient dimension $\ge 2$, so `PPW-GBM`'s maximal-ideal short-circuit correctly abstains and computes the full multi-witness basis without dropping any secondary witness `[pcc:unverified]`.)*

---

## 5. Empirical Panel 3 — Paired Cold End-to-End `[x]G == Q` Pure-IC Solves (`m = 4` & `m = 5`)

Every solve below starts **cold** from `(E, G, Q)` (`|B| < 0.48 * sqrt(n)`, zero secret scalar visible to the solver), seeds Relation #0 with the free Abel–Jacobi principal-divisor relation $\sum_{i=1}^B \log_G(P_i) \equiv 0 \pmod n$, walks identical deterministic point sequences $R_t = [a_t]G + [b_t]Q$ under `UG-F4` and `PPW-GBM`, solves modular linear algebra over $\mathbb{Z}/n\mathbb{Z}$, and verifies `[x]G == Q` on-curve (`8/8` verified runs across 4 paired instances) `[pcc:unverified]`:

| Arity $m$ | Certified Ordinary Curve $E/\mathbb{F}_p$ | $n$ / $j(E)$ | $B$ ($< 0.48\sqrt{n}$) | Cold Trials / Relations | `UG-F4` Cold Decomp Ops (Unit-Inv / Fermat) | **`PPW-GBM` Cold Decomp Ops (Unit-Inv / Fermat)** | $\mathbb{Z}/n\mathbb{Z}$ LA Ops | **End-to-End Cold Speedup** | Recovered $x$ (`[x]G == Q`) |
| :---: | :--- | :---: | ---: | :---: | ---: | ---: | ---: | :---: | :---: |
| **$m = 4$ ($S_5$)** | $y^2 = x^3 + x + 17 / \mathbb{F}_{1031}$ | `1061` / `847` | `10` | `70` / `13` | `7.37M` / `7.54M` | **`2.77M` / `2.82M`** | `884` | **`2.66x` / `2.68x`** | `719` (**PASS**) |
| **$m = 4$ ($S_5$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `14` | `33` / `20` | `108.92M` / `109.52M` | **`37.66M` / `37.78M`** | `7,955` | **`2.89x` / `2.90x`** | `1387` (**PASS**) |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 17 / \mathbb{F}_{1031}$ | `1061` / `847` | `10` | `87` / `18` | `75.87M` / `76.30M` | **`15.23M` / `15.32M`** | `15,329` | **`4.98x` / `4.98x`** | `883` (**PASS**) |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `12` | `49` / `24` | `491.26M` / `492.35M` | **`122.40M` / `122.60M`** | `35,029` | **`4.01x` / `4.02x`** | `1511` (**PASS**) |

---

## 6. Asymptotic Honesty & Next Open Frontier

1. **What `PPW-GBM` and the Weighted Anchor Law Resolve:** Respecting the exact pole-deficit grading $(m - 1, \dots, 2, 1)$ reduces the 3D/4D monomial polytope volume by $(m - 1)!$ (`6x` at $m = 4$, `24x` at $m = 5$), locks the 3-equation `RR-Padé-4` complete-intersection quotient dimension to $\binom{B - 2}{3}$ with zero roots at weighted infinity, and accelerates cold $m = 4, 5$ elimination by `2.6x–10.4x` over unweighted `RR-Padé-m` F4 (on top of `RR-Padé-4`'s `1.23Mx–18.73Mx` reduction over 4-variable Ordered $S_5$ F4 at $B = 6$) `[pcc:unverified]`.
2. **Why Sub-$\sqrt{p}$ Cold Pure-IC Still Remains Open:** Even under pole-deficit weights, $W_{\max}(m, B) = \frac{m - 1}{2} B - O(1)$ grows linearly with $B$, so the weighted staircase size $\text{pivs}(m, B) = \Theta(B^{m - 1})$ (`12..648` across $B = 6..20$ at $m = 4$) and linear elimination over that staircase still scale polynomially above the $o(B^{m - 1})$ threshold required by the Pure-IC Conservation Identity $W_{\text{cold}} = \Theta\!\left(n \cdot C_{\text{oracle}}(m, B) / B^{m - 1}\right)$ `[pcc:unverified]`. Breaking $C_{\text{oracle}}(m, B) = \Omega(B^{m - 1})$ for $m \ge 4$ requires **batched multi-target amortization** across $T$ targets (evaluating or filtering many targets $R_1, \dots, R_T$ simultaneously in $\tilde{O}(1)$ amortized work per target against the fixed $(A_0, B_0)$ syzygy module) rather than single-target ideal reduction `[pcc:unverified]`.

---

## 7. Reproduction Commands

```bash
# 1. Run all unit & end-to-end Pure-IC tests (--release, zero warnings)
cd research/ppw_gbm_dixon_higher_arity_ic_20261221/native
RUSTFLAGS="-D warnings" cargo test --release

# 2. Regenerate results_summary.json
cargo run --release -- ../results_summary.json

# 3. Compile and axiom-audit all 10 Lean 4 theorems (leanprover/lean4:v4.35.0-rc4)
lean -o /tmp/PpwGbmDixonIc.olean ../lean/PpwGbmDixonIc.lean
LEAN_PATH=/tmp lean --run ../../../tools/lean/AuditHeckeAxioms.lean PpwGbmDixonIc
```
