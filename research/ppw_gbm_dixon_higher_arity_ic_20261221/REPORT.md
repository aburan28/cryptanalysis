# Pole-Deficit Weighted Quasihomogeneous Elimination (`PPW-GBM`) and `(3, 2, 1)`-Cayley–Dixon Higher-Arity (`m in {4, 5}`) Pure Index Calculus

## 1. Executive Summary & Scope

Every experiment, lemma, and solver in this study operates strictly under the repository's **Pure Index Calculus on Ordinary Non-Special Prime-Field Elliptic Curves** rules (`ecdlp-index-calculus-only`) `[pcc:unverified]`:

1. **Strictly Ordinary Non-Special Curves Only (`j != 0, 1728`), Including $O(\log n)$ M31 / Large-Prime Hasse Admission:** Every benchmark and discrete-logarithm curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ passes programmatic admission checks (`CertifiedOrdinaryCurveFp::new` for toy primes $p \le 2 \cdot 10^6$ and `CertifiedOrdinaryCurveFp::from_hasse_verified_order` for M31 $p = 2^{31} - 1 = 2147483647$ and 60-bit primes in `native/src/fp_curve.rs`) verifying prime $p > 3$, $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\} \pmod p$, $\Phi_2(j, \{0, 1728\}) \not\equiv 0$, $\Phi_3(j, \{0, 1728\}) \not\equiv 0$, Frobenius discriminant $4p - t^2 \notin \{u^2, 3 u^2\}$ (excluding all curves $\mathbb{F}_p$-isogenous by Tate's theorem to $j \in \{0, 1728\}$), prime group order $n \ne p$, non-supersingularity ($t \not\equiv 0 \pmod p$), MOV embedding degree $k_{\text{emb}} \ge 25$, and strict sub-$\sqrt{n}$ factor-base sizing $|\mathcal{B}| < 0.48\sqrt{n}$ `[pcc:unverified]`. Exhaustive `0..p` enumeration is used only inside small-toy curve fixture setup (`count_points_qr_bitset`, `first_generator`) and never inside any solver; for M31 $E/\mathbb{F}_{2147483647} : y^2 = x^3 + 3x + 45$ ($n = 2147512823$, $t = -29175$, $j = 2109381427$, $G = (1, 7)$), `from_hasse_verified_order` verifies `#E(F_p) = n` online in $O(\log n)$ operations with `u128`-safe counted point arithmetic and zero `0..p` scans `[pcc:unverified]`.
2. **100% Pure Algebraic Index Calculus Only:** Zero Baby-Step Giant-Step (BSGS), Pollard $\rho$, Kangaroo, distinguished-point walks, meet-in-the-middle / birthday tables, or solver `0..p` scans appear anywhere; univariate root finding uses purely algebraic Cantor–Zassenhaus splitting (`cz_rational_roots` with counted Tonelli–Shanks quadratic splitting under RAII panic-safe, reentrant `with_op_counting`), Stage 1 builds deterministic `0%`-rejection Riemann–Roch principal-divisor Padé bases ($\sum_{i=1}^B P_i = \mathcal{O}$), Stage 2 solves algebraic $(m-1)$-variable witness systems with per-query fresh caches (`global_piv` is allocated locally and dropped on every query), and Stage 3 solves modular linear algebra over $\mathbb{Z}/n\mathbb{Z}$ with direct on-curve `[x]G == Q` verification `[pcc:unverified]`.

### Headline Contributions

- **Constructive Top-Form Regular-Sequence Proof & Gröbner Verification of $\dim A_3 = \binom{B - 2}{3}$ at $m = 4$ (`S_5`):** Under pole-deficit weights $\text{wt}(u_1, v_0, u_2) = (3, 2, 1)$ on the stripped `RR-Padé-4` remainder system $(\widetilde{R}_0, R_1, R_2, R_3)$, the four equations have weighted degrees $(B - 3, B, B - 2, B - 4)$ for every even $B \ge 6$ `[pcc:unverified]`. Pure monomial anchors alone are necessary but *not* sufficient to rule out weighted-projective roots (for example, $(u_2^2 - v_0, u_1 - u_2^3, v_0^2 - u_2^4)$ has pure anchors at $B = 6$ yet vanishes at $(1, 1, 1)$); however, for the actual `RR-Padé-4` construction in odd characteristic with $y_R \ne 0$, giving $z$ weight $2$ and normalizing by $\text{lc}(A_0) \ne 0$ yields top weighted dividend $P_{\text{top}}(z) = z^h(z + V)$ ($h = B/2 \ge 3$, $(X, V, U) = (u_1, v_0, u_2)$) and top monic divisor $H_{\text{top}}(z) = z K(z)$ with $K(z) = z^3 + (2V - U^2)z^2 + (V^2 - 2XU)z - X^2$, whose top remainder components $([z^3]R_{\text{top}}, -2 y_R X Q_{\text{top}}(0), [z^2]R_{\text{top}})$ vanish over $\overline{\mathbb{F}_p}$ only at $(X, V, U) = (0, 0, 0)$ (Section 2.1), forming a homogeneous regular sequence of quotient dimension $\frac{(B-4)(B-3)(B-2)}{3 \cdot 2 \cdot 1} = \binom{B - 2}{3}$ (verified directly against the 3-equation Gröbner staircase at $B \in \{6, 8, 10\}$ in `tests::three_eq_groebner_quotient_dim_and_cayley_dixon_bezout_degrees_hold`; no Bézout claim is made for $m = 5$) `[pcc:unverified]`.
- **Hardened Multi-Probe `(3, 2, 1)`-Weighted Cayley–Dixon Eliminant (`Cayley-Dixon-4`):** Probing 5 distinct specialization points $\tau \in \{1, 2, 3, 5, 17\} \bmod p$ via single-pass pivot tracking to lock the generic maximal rank `rk`, verifying the Lagrange interpolant on a `+1` holdout node, reporting the actual interpolated degree `elim_u2.len() - 1` (with lossless 4-equation `ppw_gbm_core` fallback on any vanishing/degenerate minor), `Cayley-Dixon-4` collapses unweighted Macaulay width (`355` columns at $B = 16$) to a **`35 x 35` minor** and achieves **actual determinant degree $\binom{B - 2}{3} = 4, 20, 56, 364$ at $B \in \{6, 8, 10, 16\}$** (`121` vs `120` at $B = 12$ and `222` vs `220` at $B = 14$, where the `17x17` and `27x27` sub-blocks incur `+1/+2` degree slack from non-square bivariate row/column support) `[pcc:unverified]`. Because 3-equation Cayley–Dixon defers the 4th overdetermined equation $R_1$ until post-interpolation root filtering (`33.04M` ops on UNSAT at $B = 16$), 4-equation `PPW-GBM` (`1.85M` ops) is **`17.87x` faster** at $B = 16$ `[pcc:unverified]`.
- **Per-Query Pole-Deficit Weighted Gebauer–Möller Echelon + Maximal-Ideal Linear Short-Circuit (`PPW-GBM`):** Combining pole-deficit weighted grevlex ordering (`(3, 2, 1)` at $m = 4$; `(4, 3, 2, 1)` at $m = 5$), per-query memoization of tail-reduced shifted reducers (`global_piv`, reset fresh on every target), and an exact Maximal-Ideal Linear Short-Circuit matches the empirical regularity fits $W_{\max}(4, B) = \frac{3}{2} B - 3$ and $W_{\max}(5, B) = 2 B - 7$ for even $B \ge 10$ (`W_max(4, 6) = 4`, `W_max(4, 8) = 8`, `W_max(5, 8) = 8`) `[pcc:unverified]`:
  - At **$m = 4$ ($S_5$)** on $E/\mathbb{F}_{7681}$ ($n = 7723, j = 133$), `PPW-GBM` reduces modeled unit-inv ops against our in-crate unweighted `UG-F4` baseline by **`6.58x` UNSAT / `9.08x` SAT** at $B = 16$ (`3.06x` / `3.60x` wall-clock) and **`6.03x` UNSAT / `10.37x` SAT** at $B = 20$ (`3.59x` / `4.77x` wall-clock), outperforming multi-step weighted `WP-F4` on every $m = 4$ cell `[pcc:unverified]`.
  - At **$m = 5$ ($S_6$, 5-summand)** on $E/\mathbb{F}_{7681}$, `PPW-GBM` reduces UNSAT ops over `UG-F4` by **`4.36x–7.08x`** (`5.25x` UNSAT wall-clock at $B = 14$) and single-witness SAT ops ($B = 8..12$) by **`2.31x–5.82x`** (`2.02x` on multi-witness SAT at $B = 14$ where the 1-witness short-circuit rightly abstains; note `WP-F4` uses fewer modeled ops at $B = 12$ UNSAT `1.71M` vs `1.94M` and $B = 14$ multi-witness SAT `39.82M` vs `49.13M`, while `PPW-GBM` is faster on $B = 8, 10$, $B = 12$ SAT, and $B = 14$ UNSAT) `[pcc:unverified]`.
  - **Paired Full-Cold End-to-End `[x]G == Q` Pure-IC Solves (`8/8` verified runs across $m = 4$ and $m = 5$ with bit-identical query-stream hashes):** Counting complete cold work (factor-base construction, walk steps, per-query system build, elimination, $\mathbb{Z}/n\mathbb{Z}$ LA on both arms, and `[x]G == Q` verification), `PPW-GBM` achieves **`2.63x` (`1.52x` wall)** at $m = 4, p = 1031, B = 10$, **`2.89x` (`1.80x` wall)** at $m = 4, p = 2017, B = 14$, **`4.96x` (`2.39x` wall)** at $m = 5, p = 1031, B = 10$, and **`4.01x` (`2.13x` wall)** at $m = 5, p = 2017, B = 12$ (`492.49M` $\to$ `122.74M` total-cold Fermat ops) `[pcc:unverified]`.
- **Scope-Qualified Lean 4 Package (`12` lemmas, `0` `sorry`, `0` user/trusted axioms):** `lean/PpwGbmDixonIc.lean` (`import Lean`, zero external dependencies, clean `lake build`) checks 7 commutative-ring identities (`Lean.Grind.CommRing`) and 5 closed-form arithmetic/divisibility sanity lemmas (`omega`/`decide`), passing `tools/lean/AuditHeckeAxioms.lean` (`audited 12 theorems; 0 failing, 0 trusted`, using only core Lean axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

![Visual Summary](REPORT.svg)

---

## 2. Constructive Top-Form Regular-Sequence Proof (`m = 4`) & Scope-Qualified Lean 4 Lemmas

### 2.1 Why Actual `RR-Padé-4` Top Weighted Forms Have No Weighted-Infinity Roots

Let $h = B/2 \ge 3$ for even $B \ge 6$, assume $\text{char}(\mathbb{F}_p) \ne 2$ and $y_R \ne 0$, write $(X, V, U) = (u_1, v_0, u_2)$ with pole-deficit weights $(3, 2, 1)$, and assign $z = x - x_R$ weight $2$ `[pcc:unverified]`. Normalizing $A_0(z + x_R)$ by its nonzero degree-$h$ leading coefficient ($B_0$ has degree $\le h - 2$, so $B_0(z + x_R) U_w(z)$ has total `(3, 2, 1; 2)`-weight at most $2(h - 2) + 5 = 2h + 1 < 2h + 2$), the top weight-$(2h + 2)$ form of $P_w(z)$ is $P_{\text{top}}(z) = z^h(z + V)$, and the top weight-$8$ form of the monic divisor $\widetilde{N}_w(z)$ is $H_{\text{top}}(z) = z K(z)$ where $K(z) = z^3 + (2V - U^2)z^2 + (V^2 - 2XU)z - X^2$ `[pcc:unverified]`. Writing $P_{\text{top}}(z) = Q_{\text{top}}(z) H_{\text{top}}(z) + R_{\text{top}}(z)$ ($\deg_z R_{\text{top}} \le 3$), the top forms of $R_3, R_2, R_1$ are $[z^3]R_{\text{top}}, [z^2]R_{\text{top}}, [z^1]R_{\text{top}}$, while $c_0/v_0$ has leading weight-$3$ form $2 y_R X$ and $P_w(0)/v_0$ has weight $0$, so $\widetilde{R}_0$ has weight-$(B - 3)$ top form $-2 y_R X Q_{\text{top}}(0)$ `[pcc:unverified]`.

Suppose the three top forms $([z^3]R_{\text{top}}, -2 y_R X Q_{\text{top}}(0), [z^2]R_{\text{top}})$ vanish simultaneously over $\overline{\mathbb{F}_p}$, so $R_{\text{top}}(z) = R_{1,\text{top}} z$ `[pcc:unverified]`:
1. If $X \ne 0$, then $-2 y_R X Q_{\text{top}}(0) = 0 \implies Q_{\text{top}}(0) = 0$, so comparing $z^1$ coefficients in $z^h(z + V) = Q_{\text{top}}(z) z K(z) + R_{1,\text{top}} z$ forces $R_{1,\text{top}} = 0$ and $K(z) \mid z^{h-1}(z + V)$; since $K(0) = -X^2 \ne 0$, $\gcd(K(z), z^{h-1}) = 1$, impossible because $\deg_z K = 3 > 1 = \deg_z(z + V)$; hence **$X = 0$** `[pcc:unverified]`.
2. At $X = 0$, $H_{\text{top}}(z) = z^2 L(z)$ with $L(z) = z^2 + (2V - U^2)z + V^2$ (Lean Lemma 6), so $z^2 \mid P_{\text{top}}$ forces $R_{1,\text{top}} = 0$ and $L(z) \mid z^{h-2}(z + V)$; if $V \ne 0$, $L(0) = V^2 \ne 0$ prevents degree-$2$ $L(z)$ from dividing linear $(z + V)$, hence **$V = 0$** `[pcc:unverified]`.
3. At $X = V = 0$, $H_{\text{top}}(z) = z^3(z - U^2)$ (Lean Lemma 6) divides $z^{h+1}$, forcing **$U = 0$** `[pcc:unverified]`.

Specializing $X = U = 0$ gives $K(z) = z(z + V)^2$ (Lean Lemma 6) and nonzero top degrees $[z^3]R_{\text{top}}(0, V, 0) = (h - 2)(-V)^{h-2}$, $[z^2]R_{\text{top}}(0, V, 0) = (h - 2)V(-V)^{h-2}$ (and at $h = 3$, Lemma 7 checks the explicit $B = 6$ identity directly), establishing that $(R_3, \widetilde{R}_0, R_2)$ has no roots on $\mathbb{P}(3, 2, 1)_\infty$ and has filtered complete-intersection quotient length $\frac{(B-4)(B-3)(B-2)}{6} = \binom{B - 2}{3}$ `[pcc:unverified]`.

### 2.2 Scope-Qualified Lean 4 Lemmas (`lean/PpwGbmDixonIc.lean`)

Table 1 distinguishes the 7 commutative-ring identities (`Lean.Grind.CommRing`) from the 5 closed-form integer recurrence/divisibility checks (`omega`/`decide`; general-degree polynomial division induction and scheme-theoretic weighted Bézout over Mathlib are not formalized in `PpwGbmDixonIc.lean` and are instead cross-checked via 3-equation Gröbner staircase enumeration in `lib.rs`) `[pcc:unverified]`:

| # | Lean 4 Lemma (`PpwGbmDixonIc`) | Category | Exact Statement Checked in Lean 4 (`0` `sorry`) |
| ---: | :--- | :---: | :--- |
| 1 | `m4_witness_norm_vanishes_at_neg_target` | Ring Identity | $y_R^2 = f_0 \implies (-y_R v_0)^2 - f_0 v_0^2 = 0$ ($z^0$ cancellation at $m = 4$) `[pcc:unverified]` |
| 2 | `m4_witness_norm_c0_divisible_by_v0` | Ring Identity | $\alpha_1 v_0^2 + 2 y_R^2 v_0 + 2 y_R v_0 u_1 = v_0(\alpha_1 v_0 + 2 y_R^2 + 2 y_R u_1)$ ($v_0 \mid c_0$ at $m = 4$) `[pcc:unverified]` |
| 3 | `m5_witness_norm_c0_divisible_by_v0` | Ring Identity | $\alpha_1 v_0^2 + 2 y_R^2 v_0 v_1 + 2 y_R v_0 u_1 = v_0(\alpha_1 v_0 + 2 y_R^2 v_1 + 2 y_R u_1)$ ($v_0 \mid c_0$ at $m = 5$) `[pcc:unverified]` |
| 4 | `cayley_dixon_numerator_annihilates_common_root` | Ring Identity | Vanishing 3rd row $(g_{1,\bar{b}}, g_{2,\bar{b}}, g_{3,\bar{b}}) = (0, 0, 0)$ annihilates `det3` `[pcc:unverified]` |
| 5 | `maximal_ideal_linear_short_circuit_refutation` | Ring Identity | Linear decomposition modulo $(u_1 - a_1, v_0 - a_0, u_2 - a_2) = (0, 0, 0)$ forces $f = f_{\text{eval}}$ `[pcc:unverified]` |
| 6 | `m4_top_divisor_cascade_factorizations` | Ring Identity | $K(z)\big|_{X=U=0} = z(z+V)^2$, $K(z)\big|_{X=0} = z(z^2+(2V-U^2)z+V^2)$, $zK(z)\big|_{X=V=0} = z^3(z-U^2)$ `[pcc:unverified]` |
| 7 | `m4_b6_top_forms_force_u4_zero` | Ring Identity | Explicit $B = 6$ top division identity & $(X = 0, U^2 - V = 0, 2XU - V^2 = 0) \implies U^4 = 0$ `[pcc:unverified]` |
| 8 | `m4_weighted_remainder_degree_bounds` | Arithmetic | Recurrence arithmetic `(steps = halfB - 2)` evaluates to `(B - 4, B - 3, B - 2, B)` for even $B \ge 6$ `[pcc:unverified]` |
| 9 | `pigeonhole_monic_u1_anchor_exists_unique` | Arithmetic | Uniquely one integer in `(B - 4, B - 3, B - 2)` is divisible by `3` for all $B \ge 6$ `[pcc:unverified]` |
| 10 | `even_b_monic_v0_anchors` | Arithmetic | Both `B - 4 >= 2` and `B - 2` are divisible by `2` for all even $B \ge 6$ `[pcc:unverified]` |
| 11 | `weighted_bezout_binomial_quotient_dim` | Arithmetic | `6 | (B - 4)(B - 3)(B - 2)` for all $B \ge 6$, evaluating to `4, 20, 56, 120, 220, 364, 816` at $B = 6..20$ `[pcc:unverified]` |
| 12 | `ppw_gbm_regularity_strictly_below_ordered_macaulay` | Arithmetic | For even $B \ge 10$, $2(3(B/2) - 3) < 3B + 5$ and $2(4(B/2) - 7) < 4B + 6$ `[pcc:unverified]` |

---

## 3. Empirical Panel 1 — `m = 4` (`S_5`) Ladder on $E/\mathbb{F}_{7681}$ ($n = 7723, j = 133$)

All four in-crate solvers run on identical `SmallX_Principal` factor bases and identical UNSAT / planted `++++` SAT targets on $E/\mathbb{F}_{7681} : y^2 = x^3 + x + 6$ ($n = 7723, t = -41, j = 133, k_{\text{emb}} \ge 25$) under identical `FieldOpCounts` instrumentation (`unit-inv = adds + muls + invs`; `Fermat = adds + muls + 23 * invs` on $p = 7681$, matching `fermat_inv_muls(7681) == 23`; `global_piv` reset fresh per query) `[pcc:unverified]`:

| $B$ | $(3,2,1)$ Weights $(\widetilde{R}_0, R_1, R_2, R_3)$ | $u_1$ Anchor | $\binom{B-2}{3}$ / Actual Dixon `(rk, deg)` | `UG-F4` Ops (UNSAT / SAT) [Wall] | `WP-F4` Ops (UNSAT / SAT) | `Cayley-Dixon-4` Ops (UNSAT / SAT) | **`PPW-GBM` `(W_max, pivs)` & Ops (UNSAT / SAT) [Wall]** | **`PPW-GBM` vs `UG-F4` Ops (UNSAT / SAT) [Wall]** |
| ---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: |
| **6** | `(3, 6, 4, 2)` | $\widetilde{R}_0: u_1^1$ | `4` / `(2, 4)` | `324` / `2,915` [`43`/`48us`] | `268` / `2,874` | `2,543` / `5,363` | `(4, 12)` **`204` / `2,715`** [`11`/`19us`] | **`1.59x` / `1.07x`** [`3.9x`/`2.5x`] `[pcc:unverified]` |
| **8** | `(5, 8, 6, 4)` | $R_2: u_1^2$ | `20` / `(6, 20)` | `11,230` / `17,626` [`233`/`256us`] | `4,572` / `11,655` | `41,324` / `44,796` | `(8, 35)` **`3,588` / `6,461`** [`107`/`97us`] | **`3.13x` / `2.73x`** [`2.2x`/`2.6x`] `[pcc:unverified]` |
| **10** | `(7, 10, 8, 6)` | $R_3: u_1^2$ | `56` / `(10, 56)` | `101,291` / `116,269` [`1.18`/`1.28ms`] | `42,147` / `90,506` | `340,796` / `344,743` | `(12, 81)` **`34,665` / `38,343`** [`0.73`/`0.66ms`] | **`2.92x` / `3.03x`** [`1.6x`/`1.9x`] `[pcc:unverified]` |
| **12** | `(9, 12, 10, 8)` | $\widetilde{R}_0: u_1^3$ | `120` / `(17, 121)` | `499,703` / `789,244` [`6.56`/`8.26ms`] | `204,926` / `517,383` | `1,959,023` / `1,967,317` | `(15, 145)` **`191,634` / `196,622`** [`3.56`/`3.46ms`] | **`2.61x` / `4.01x`** [`1.8x`/`2.4x`] `[pcc:unverified]` |
| **14** | `(11, 14, 12, 10)` | $R_2: u_1^4$ | `220` / `(27, 222)` | `2,387,138` / `4,638,862` [`24.5`/`42.4ms`] | `689,638` / `2,058,607` | `9,570,716` / `9,580,151` | `(18, 230)` **`670,529` / `677,490`** [`13.0`/`12.6ms`] | **`3.56x` / `6.85x`** [`1.9x`/`3.4x`] `[pcc:unverified]` |
| **16** | `(13, 16, 14, 12)` | $R_3: u_1^4$ | `364` / `(35, 364)` | `12,159,360` / `16,889,384` [`203.8`/`306.7ms`] | `2,194,255` / `7,277,196` | `33,043,839` / `33,061,230` | `(21, 332)` **`1,849,177` / `1,859,298`** [`66.6`/`85.1ms`] | **`6.58x` / `9.08x`** [`3.1x`/`3.6x`] `[pcc:unverified]` |
| **20** | `(17, 20, 18, 16)` | $R_2: u_1^6$ | `816` / — | `72,009,738` / `123,961,519` [`1.50`/`2.03s`] | `14,042,290` / `54,603,744` | — | `(27, 648)` **`11,936,240` / `11,955,421`** [`418.5`/`424.3ms`] | **`6.03x` / `10.37x`** [`3.6x`/`4.8x`] `[pcc:unverified]` |

---

## 4. Empirical Panel 2 — `m = 5` (`S_6`, 5-Summand) Ladder on $E/\mathbb{F}_{7681}$

Under pole-deficit weights $\text{wt}(u_1, v_0, u_2, v_1) = (4, 3, 2, 1)$, the 5 stripped `RR-Padé-5` equations $(\widetilde{R}_0, R_1, R_2, R_3, R_4)$ in 4 variables have weighted degrees $(B - 3,\; B + 1,\; B - 1,\; B - 3,\; B - 5)$ and match the empirical fit $W_{\max}(5, B) = 2 B - 7$ for even $B \ge 10$ (`W_max(5, 8) = 8`) `[pcc:unverified]`:

| $B$ | `(4,3,2,1)` Weights | `UG-F4` `(d_reg, cols)` & Ops (UNSAT / SAT) [Wall] | `WP-F4` `(W_max, cols)` & Ops (UNSAT / SAT) | **`PPW-GBM` `(W_max, pivs)` & Ops (UNSAT / SAT) [Wall]** | **`PPW-GBM` vs `UG-F4` Ops (UNSAT / SAT) [Wall]** |
| ---: | :---: | ---: | ---: | ---: | :---: |
| **8** | `(5, 9, 7, 5, 3)` | `(4, 48)` `11,377` / `17,558` [`0.48`/`2.54ms`] | `(9, 57)` `4,626` / `12,721` | `(8, 37)` **`2,608` / `7,605`** [`96`/`91us`] | **`4.36x` / `2.31x`** [`5.0x`/`27.9x`] `[pcc:unverified]` |
| **10** | `(7, 11, 9, 7, 5)` | `(6, 152)` `865,723` / `898,063` [`16.6`/`15.0ms`] | `(13, 181)` `178,053` / `341,358` | `(13, 151)` **`159,561` / `165,456`** [`12.5`/`8.47ms`] | **`5.43x` / `5.43x`** [`1.3x`/`1.8x`] `[pcc:unverified]` |
| **12** | `(9, 13, 11, 9, 7)` | `(8, 323)` `8,881,659` / `11,317,351` [`120.8`/`152.8ms`] | `(17, 384)` `1,713,420` / `4,199,521` | `(17, 364)` **`1,936,000` / `1,944,038`** [`58.6`/`127.7ms`] | **`4.59x` / `5.82x`** [`2.1x`/`1.2x`] `[pcc:unverified]` |
| **14** | `(11, 15, 13, 11, 9)` | `(10, 703)` `85,696,061` / `99,457,647` [`1.26`/`1.06s`] | `(21, 787)` `14,035,313` / `39,819,733` | `(21, 699)` **`12,097,168` / `49,133,514`** [`239.6`/`771.3ms`] | **`7.08x` / `2.02x`** [`5.3x`/`1.4x`] `[pcc:unverified]` |

*(Regime comparison note: at $m = 5, B = 12$ UNSAT, batch `WP-F4` uses `1.71M` modeled ops vs `PPW-GBM`'s `1.94M` because eager tail-reduction of `global_piv` reducers pays upfront before unit detection, whereas on $B = 12$ 1-witness SAT `PPW-GBM` is `2.16x` cheaper than `WP-F4` (`1.94M` vs `4.20M`); at $m = 5, B = 14$ SAT, $\binom{14}{5} = 2002$ over $n = 7723$ produces a multi-witness collision ($s \ge 2$), so `PPW-GBM`'s 1-witness maximal-ideal short-circuit rightly abstains and computes the full multi-witness Gröbner basis `[pcc:unverified]`.)*

---

## 5. Empirical Panel 3 — Paired Full-Cold End-to-End `[x]G == Q` Pure-IC Solves (`m = 4` & `m = 5`)

Every solve below starts **100% cold** from `(E, G, Q)` (`|B| < 0.48 * sqrt(n)`, zero secret scalar visible to the solver), verifies bit-identical query streams via `stream_fnv64`, records $\mathbb{Z}/n\mathbb{Z}$ linear algebra ops on **both** arms, and reports **both** elimination-stage Fermat ops (`Decomp`) and **complete total-cold Fermat ops (`TotalCold` = factor-base setup + walk + system build + elimination + LA + `[x]G == Q` verification)** alongside measured `--release` wall-clock times (`8/8` verified solves) `[pcc:unverified]`:

| Arity $m$ | Ordinary Curve $E/\mathbb{F}_p$ | $n$ / $j(E)$ | $B$ | Tr / Rels (`stream_fnv64`) | `UG-F4` TotalCold (Decomp) Ops [Wall] | **`PPW-GBM` TotalCold (Decomp) Ops [Wall]** | LA Ops (Both) | **TotalCold (Decomp) [Wall] Speedup** | Recovered $x$ (`[x]G == Q`) |
| :---: | :--- | :---: | ---: | :---: | ---: | ---: | ---: | :---: | :---: |
| **$m = 4$ ($S_5$)** | $y^2 = x^3 + x + 17 / \mathbb{F}_{1031}$ | `1061` / `847` | `10` | `70` / `13` (`0x17ee..956e`) | `7.61M` (`7.54M`) [`73.3ms`] | **`2.89M` (`2.82M`) [`48.3ms`]** | `884` | **`2.63x`** (`2.67x`) [**`1.52x`**] | `719` (**PASS**) `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `14` | `33` / `20` (`0x34dc..2c9c`) | `109.65M` (`109.52M`) [`1.12s`] | **`37.92M` (`37.79M`) [`0.62s`]** | `8,502` | **`2.89x`** (`2.90x`) [**`1.80x`**] | `1387` (**PASS**) `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 17 / \mathbb{F}_{1031}$ | `1061` / `847` | `10` | `87` / `18` (`0x7961..fe9c`) | `76.39M` (`76.31M`) [`0.71s`] | **`15.41M` (`15.32M`) [`0.30s`]** | `15,329` | **`4.96x`** (`4.98x`) [**`2.39x`**] | `883` (**PASS**) `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `12` | `49` / `24` (`0xf1ff..d2b4`) | `492.49M` (`492.36M`) [`4.72s`] | **`122.74M` (`122.60M`) [`2.22s`]** | `35,029` | **`4.01x`** (`4.02x`) [**`2.13x`**] | `1511` (**PASS**) `[pcc:unverified]` |

---

## 6. Asymptotic Honesty & Multi-Target Frontier

1. **What `PPW-GBM` and the Top-Form Regular-Sequence Proof Establish:** Respecting the pole-deficit grading $(m - 1, \dots, 2, 1)$ trims the $(m-1)$-dimensional monomial polytope volume by $(m - 1)!$ (`6x` at $m = 4$, `24x` at $m = 5$), proves $\dim A_3 = \binom{B - 2}{3}$ for `RR-Padé-4` in odd characteristic with $y_R \ne 0$, and reduces single-target $m \in \{4, 5\}$ elimination work by `2.6x–10.4x` against unweighted `UG-F4` `[pcc:unverified]`.
2. **Why Cold Pure-IC Remains Above $O(\sqrt{p})$:** Because $W_{\max}(m, B) = \frac{m - 1}{2} B - O(1)$ still grows linearly with $B$ for $B \ge 10$, single-target elimination over the weighted staircase costs $C_{\text{oracle}}(m, B) = \Omega(B^{m - 1})$, yielding $\Theta(p)$ total cold relation-collection work at $B \approx p^{1/m}$ (strictly above generic $O(\sqrt{p})$ square-root methods); lowering per-target work further requires multi-target amortization across batches of candidate targets `[pcc:unverified]`.

---

## 7. Reproduction Commands (Linux & macOS Portable)

```bash
# 1. Run all 6 unit, M31 Hasse-admission, & cold Pure-IC test suites (--release, zero warnings)
cd research/ppw_gbm_dixon_higher_arity_ic_20261221/native
RUSTFLAGS="-D warnings -C debuginfo=0" cargo test --release

# 2. Regenerate results_summary.json
RUSTFLAGS="-D warnings -C debuginfo=0" cargo run --release -- ../results_summary.json

# 3. Build via Lake and axiom-audit all 12 Lean 4 lemmas (leanprover/lean4:v4.35.0-rc4)
cd ../lean
lake build
lean -o /tmp/PpwGbmDixonIc.olean PpwGbmDixonIc.lean
LEAN_PATH=/tmp lean --run ../../../tools/lean/AuditHeckeAxioms.lean PpwGbmDixonIc
```
