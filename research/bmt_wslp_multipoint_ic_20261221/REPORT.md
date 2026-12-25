# Batched Multi-Target Selective-Linear Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`) and Unified Stripped `m in {3, 4, 5}` (`S_4`, `S_5`, `S_6`) Pure Index Calculus

## 1. Executive Summary & Scope

Every experiment, lemma, and solver in this study operates strictly under the repository's **Pure Index Calculus on Ordinary Non-Special Prime-Field Elliptic Curves** rules (`ecdlp-index-calculus-only`) `[pcc:unverified]`:

1. **Strictly Ordinary Non-Special Curves Only (`j != 0, 1728`), Including $O(\log n)$ 60-Bit Hasse Verification:** Every benchmark and discrete-logarithm curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ passes programmatic admission checks (`VerifiedOrdinaryCurveFp::new` for small toy primes $p \le 10^5$ and `VerifiedOrdinaryCurveFp::from_hasse_verified_order` for large primes in `native/src/fp_curve.rs`) verifying prime $p > 3$, $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\} \pmod p$, $\Phi_2(j, \{0, 1728\}) \not\equiv 0$, $\Phi_3(j, \{0, 1728\}) \not\equiv 0$, Frobenius discriminant $4p - t^2 \notin \{u^2, 3 u^2\}$ (excluding all curves $\mathbb{F}_p$-isogenous by Tate's theorem to $j \in \{0, 1728\}$), prime group order $n \ne p$, non-supersingularity ($t \not\equiv 0 \pmod p$), MOV embedding degree $k_{\text{emb}} \ge 25$, and strict sub-$\sqrt{n}$ factor-base sizing $|\mathcal{B}| < 0.48\sqrt{n}$ `[pcc:unverified]`. For the 60-bit curve $E/\mathbb{F}_{576460752303424831} : y^2 = x^3 + 3x + 26$, the prime group order $n = 576460752280335551$ was computed offline via PARI/GP `ellcard` (Schoof–Elkies–Atkin) and is verified online in $O(\log n)$ field operations via deterministic Miller–Rabin primality checks on $p$ and $n$, $[n]G = \mathcal{O}$ for $G = (2, 26032013860719085) \ne \mathcal{O}$, and Hasse-interval uniqueness $p + 1 + \lceil 2\sqrt{p}\rceil < 2n$ (`0..p` enumeration is used solely during toy-curve fixture setup for $p \le 10^5$ and never inside any solver) `[pcc:unverified]`.
2. **100% Pure Algebraic Index Calculus Only:** Zero Baby-Step Giant-Step (BSGS), Pollard $\rho$, Kangaroo, distinguished-point walks, meet-in-the-middle / birthday tables, or solver `0..p` scans are used; univariate root finding uses purely algebraic Cantor–Zassenhaus splitting (`cz_roots`), Stage 1 builds deterministic `0%`-rejection Riemann–Roch principal-divisor Padé bases ($\sum_{i=1}^B P_i = \mathcal{O}$), Stage 2 compiles and executes algebraic straight-line syzygy elimination across batches of $T$ candidate targets $(x_{R_t}, y_{R_t})$, and Stage 3 solves modular linear algebra over $\mathbb{Z}/n\mathbb{Z}$ with direct on-curve `[x]G == Q` verification `[pcc:unverified]`.

### Headline Contributions

- **Unified Chart-Boundary Stripping Across $m \in \{3, 4, 5\}$ (`S_4`, `S_5`, `S_6`) & Exact `(2, 1)` Infinity-Corrected Stripped Quotient Dimension at $m = 3$:** At $m = 3$ ($S_4$, witness $U_w(z) = -y_R v_0 + u_1 z + z^2$, $V_w(z) = v_0$ under pole-deficit weights $\text{wt}(u_1, v_0) = (2, 1)$), both $c_0(u_1, v_0) = -v_0(2 y_R u_1 + \alpha_1 v_0)$ and $P_w(0) = v_0(A_0(x_R) + y_R B_0(x_R))$ factor identically through the chart-boundary coordinate $v_0$, yielding $R_0(u_1, v_0) = v_0 \widetilde{R}_0(u_1, v_0)$ with stripped `(2, 1)`-weighted degrees $(\widetilde{R}_0, R_1, R_2) = (B - 3, B - 1, B - 3)$ `[pcc:unverified]`. Because $B - 3$ is odd for even $B \ge 6$, every top-weight monomial of $\widetilde{R}_0$ and $R_2$ has odd $v_0$-exponent and vanishes at the weighted-infinity point $[u_1 : v_0] = [1 : 0] \in \mathbb{P}(2, 1)_\infty$ (Theorem 4), subtracting $\frac{1}{2}$ from the raw weighted product $\frac{(B - 3)^2}{2}$ and fixing the generic 2-equation affine quotient dimension $\dim_{\mathbb{F}_p} \mathbb{F}_p[u_1, v_0]/\langle \widetilde{R}_0, R_2 \rangle = \frac{(B - 3)^2 - 1}{2} = \frac{(B - 2)(B - 4)}{2} = 4, 12, 24, 40, 60, 84, 144, 220$ across $B \in \{6, 8, 10, 12, 14, 16, 20, 24\}$ (verified directly against the 2-equation Gröbner basis staircase in `tests::unified_m345_boundary_stripping_and_m3_m4_quotient_dimensions`, alongside $\binom{B - 2}{3}$ at $m = 4$ where $[1 : 0 : 0]$ is blocked by a pure $u_1$ anchor) `[pcc:unverified]`.
- **Gorenstein Socle Nullstellensatz Ceiling vs Intermediate Weight-Drop Straight-Line Elimination:** At $m = 4$ ($S_5$), a 3-equation `(3, 2, 1)`-weighted complete intersection of degrees $(B - 4, B - 3, B - 2)$ has Artinian Gorenstein socle weight $\sigma(B) = (B - 4) + (B - 3) + (B - 2) - 6 = 3B - 15$ and 4-equation Macaulay Nullstellensatz degree ceiling $\sigma(B) + B = 4B - 15$ (`49` at $B = 16$; empirically exceeding $2B = 16$ already at $B = 8$), whereas compiling intermediate weight-drop S-polynomials into a straight-line syzygy DAG keeps every node strictly inside $W_{\max}(4, B) = \frac{3}{2} B - 3$ ($B \ge 10$, `21` at $B = 16$) `[pcc:unverified]`.
- **Hardened 2-Probe `BMT-SL-WSLP` Compiler & Multi-Target Montgomery Batch Executor:** Given a fixed factor base $(A_0, B_0)$, `BMT-SL-WSLP` compiles the pole-deficit weighted elimination trace over $\mathbb{F}_p \times \mathbb{F}_p$ on two distinct UNSAT probe targets (`MAX_PROBE_CANDIDATE_STEPS = 4096`), automatically aborts and retries with a fresh distinct probe pair (`MAX_PROBE_PAIR_RETRIES = 8`, zero panics and zero silently dropped S-polynomials) if either probe hits a single-coordinate leading-coefficient cancellation, enumerates the exact active monomial alphabet over all inputs, pivots, and alive shifted generator supports (guaranteeing zero active `usize::MAX` shift entries, with lossless `ppw_gbm_solve` fallback on any target rank-drop or multi-witness collision), and batches pivot normalizations across $T$ targets via Montgomery simultaneous inversion `[pcc:unverified]`. Across both **compile-inclusive Cold-$T$ / amortized modeled field-op counts** (`unit-inv = adds + muls + invs`, `Fermat(p) = adds + muls + M_inv(p) * invs`, `f256 = adds + muls + 380 * invs`; shifts are pre-mapped index gathers incurring `0` $\mathbb{F}_p$ arithmetic ops) and **measured `--release` wall-clock timings**:
  - **Panel 1 (`m = 3`, $S_4$ on $E/\mathbb{F}_{65521}$, $T = 64$):** **`1.01x–1.82x` Cold-64 (`1.06x–1.98x` amort, `1.58x–5.29x` f256) modeled op speedups** and **`1.57x–76.67x` Cold-64 wall-clock speedups** (`7.93x` at $B = 24$: `1.345s` $\to$ `0.169s`) over our `PPW-GBM` baseline, plus **`6.35x–11.06x` amort (`5.85x–10.15x` Cold-64)** over `RR-Padé-S4-Res` and **`1.43x–4.70x`** over `UG-F4` `[pcc:unverified]`.
  - **Panel 2 (`m \in \{4, 5\}$ on $E/\mathbb{F}_{65521}$):** **`1.13x–1.80x` Cold-$T$ (`1.19x–1.99x` amort, `1.38x–3.34x` f256) modeled op speedups** and **`3.36x–28.88x` Cold-$T$ wall-clock speedups** over `PPW-GBM` (`9.91s` $\to$ `0.63s` = **`15.67x`** cold wall-clock at $m = 4, B = 16$; `19.51s` $\to$ `2.31s` = **`8.43x`** cold wall-clock at $m = 5, B = 14$), and **`3.83x–12.33x` amort** over `UG-F4` `[pcc:unverified]`.
  - **Panel 3 (60-Bit Verified Ordinary Curve $E/\mathbb{F}_{576460752303424831}$, $66$ muls/Fermat inv):** **`15.18x–50.84x` modular inversion compression** (`201` vs `10,218` inversions at $m = 4, B = 14$, `0` fallbacks across all `9/9` cells), **`1.35x–2.11x` Cold-$T$ (`1.45x–2.39x` amort) modeled 60-bit Fermat-op speedups**, and **`4.95x–14.65x` Cold-$T$ wall-clock speedups** over `PPW-GBM` (`4.25x–11.45x` modeled Fermat ops over `UG-F4`) `[pcc:unverified]`.
  - **Panel 4 (`12/12` Paired Cold End-to-End `[x]G == Q` Solves Across $m = 3, 4, 5$ with Complete Cold Accounting & Identical Query-Stream Hashes):** Counting all base setup, symmetric walk, system construction, online 2-probe compilation, elimination, $\mathbb{Z}/n\mathbb{Z}$ linear algebra, and `[x]G == Q` verification ops, `BMT-SL-WSLP` achieves **`1.07x–1.47x` total-cold Fermat-op (`1.08x–2.21x` f256) speedups** and **`1.95x–4.09x` end-to-end cold wall-clock speedups** over `PPW-GBM` (**`3.23x–6.20x` total-cold Fermat ops** over `UG-F4`) `[pcc:unverified]`.
- **Lean 4 Ring-Identity & Arithmetic Sanity Formalization (`13` theorems, `0` `sorry`, `0` user/trusted axioms):** `lean/BmtWslpUnifiedIc.lean` (`import Lean`, zero external dependencies, clean `lake build`) checks 8 commutative-ring identities (`Lean.Grind.CommRing`) and 5 closed-form integer recurrence/bound lemmas (`omega`/`decide`), passing `tools/lean/AuditHeckeAxioms.lean` (`audited 13 theorems; 0 failing, 0 trusted`, using only core Lean axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

![Visual Summary](REPORT.svg)

---

## 2. Unified `m in {3, 4, 5}` Theory & Scope-Qualified Lean 4 Lemmas (`BmtWslpUnifiedIc.lean`)

Let $\mathcal{B} = \{P_1, \dots, P_B\} \subset E(\mathbb{F}_p)$ be a size-$B$ principal-divisor factor base satisfying $\sum_{i=1}^B P_i = \mathcal{O}$ (`0%` construction rejections), with unique 1D Riemann–Roch section $A_0(x) - y B_0(x) \in \mathcal{L}(B\mathcal{O})$ ($\deg A_0 = B/2$, $\deg B_0 = (B - 4)/2$ for even $B \ge 6$) `[pcc:unverified]`. For each candidate target $R_t = (x_{R_t}, y_{R_t}) \in E(\mathbb{F}_p)$ ($y_{R_t} \ne 0$) in shifted coordinate $z = x - x_{R_t}$, the witness section $U_w(z) - y V_w(z) \in \mathcal{L}((m + 1)\mathcal{O})$ vanishing at $-R_t = (0, -y_{R_t})$ is parameterized under pole-deficit weights $(m - 1, \dots, 2, 1)$ by `[pcc:unverified]`:

- **$m = 3$ ($S_4$, weights $\text{wt}(u_1, v_0) = (2, 1)$):** $U_w(z) = -y_R v_0 + u_1 z + z^2$, $V_w(z) = v_0$, yielding stripped remainders $(\widetilde{R}_0, R_1, R_2)$ of `(2, 1)`-weights $(B - 3, B - 1, B - 3)$ and 2-equation affine quotient dimension $\dim_{\mathbb{F}_p}\mathbb{F}_p[u_1, v_0]/\langle \widetilde{R}_0, R_2 \rangle = \frac{(B - 2)(B - 4)}{2}$ `[pcc:unverified]`.
- **$m = 4$ ($S_5$, weights $\text{wt}(u_1, v_0, u_2) = (3, 2, 1)$):** $U_w(z) = -y_R v_0 + u_1 z + u_2 z^2$, $V_w(z) = v_0 + z$, yielding stripped remainders $(\widetilde{R}_0, R_1, R_2, R_3)$ of `(3, 2, 1)`-weights $(B - 3, B, B - 2, B - 4)$ and 3-equation quotient dimension $\binom{B - 2}{3}$ `[pcc:unverified]`.
- **$m = 5$ ($S_6$, weights $\text{wt}(u_1, v_0, u_2, v_1) = (4, 3, 2, 1)$):** $U_w(z) = -y_R v_0 + u_1 z + u_2 z^2 + z^3$, $V_w(z) = v_0 + v_1 z$, yielding stripped remainders $(\widetilde{R}_0, R_1, R_2, R_3, R_4)$ of `(4, 3, 2, 1)`-weights $(B - 3, B + 1, B - 1, B - 3, B - 5)$ `[pcc:unverified]`.

To keep formalization claims exact, Table 1 separates the 8 commutative-ring identities (`Lean.Grind.CommRing`) from the 5 closed-form integer recurrence and inequality checks (`omega`/`decide`; polynomial division induction, Gröbner quotient dimensions, and Hasse's elliptic-curve bound `#E(F_p) <= p + 1 + 2*sqrt(p)` themselves are verified algebraically/empirically in the Rust test suite rather than formalized over Mathlib schemes) `[pcc:unverified]`:

| # | Lean 4 Lemma (`BmtWslpUnifiedIc`) | Category | Exact Statement Checked in Lean 4 (`0` `sorry`) |
| ---: | :--- | :---: | :--- |
| 1 | `m3_witness_norm_vanishes_at_neg_target` | Ring Identity | $y_R^2 = f_0 \implies (-y_R v_0)^2 - f_0 v_0^2 = 0$ ($z^0$ cancellation at $m = 3$) `[pcc:unverified]` |
| 2 | `m3_witness_norm_c0_divisible_by_v0` | Ring Identity | $-2 y_R v_0 u_1 - \alpha_1 v_0^2 = -v_0 (2 y_R u_1 + \alpha_1 v_0)$ ($v_0 \mid c_0$) `[pcc:unverified]` |
| 3 | `m3_pade_eval_at_zero_divisible_by_v0` | Ring Identity | $a_0 v_0 - b_0(-y_R v_0) = v_0 (a_0 + y_R b_0)$ ($v_0 \mid P_w(0) \implies v_0 \mid R_0$) `[pcc:unverified]` |
| 4 | `m3_odd_weight_monomial_vanishes_at_v0_zero` | Ring Identity | $v_0 = 0 \implies u_1^a v_0^{2b} v_0 = 0$ (odd `(2, 1)`-weight vanishing at $[1 : 0] \in \mathbb{P}(2, 1)_\infty$) `[pcc:unverified]` |
| 5 | `wslp_spoly_step_preserves_vanishing` | Ring Identity | $g_i = g_j = r_1 = r_2 = 0 \implies (\text{sh}_i g_i - \text{sh}_j g_j) - l_1 r_1 - l_2 r_2 = 0$ `[pcc:unverified]` |
| 6 | `two_distinct_roots_evaluation_det_nonzero` | Ring Identity | $1 \cdot b - 1 \cdot a = 0 \implies a = b$ ($2 \times 2$ evaluation independence) `[pcc:unverified]` |
| 7 | `two_probe_product_ring_syzygy_soundness` | Ring Identity | $(a_0 - b_0 = 0 \land a_1 - b_1 = 0) \leftrightarrow (a_0 = b_0 \land a_1 = b_1)$ in $K \times K$ `[pcc:unverified]` |
| 8 | `montgomery_batch_inversion_three_way` | Ring Identity | $(a_1 a_2 a_3)\text{inv} = 1 \implies$ prefix-suffix products recover $a_1^{-1}, a_2^{-1}, a_3^{-1}$ `[pcc:unverified]` |
| 9 | `m3_weighted_remainder_degree_bounds` | Arithmetic | Closed-form step arithmetic gives `(w_r0_tilde, w_r1, w_r2) = (B - 3, B - 1, B - 3)` for even $B \ge 6$ `[pcc:unverified]` |
| 10 | `m3_stripped_affine_quotient_dim_formula` | Arithmetic | $(B - 3)^2 - 1 = (B - 2)(B - 4)$ is even, giving $\frac{(B-2)(B-4)}{2} = 4, 12, 24, 40, 60, 84$ at $B = 6..16$ `[pcc:unverified]` |
| 11 | `gorenstein_socle_and_wslp_degree_gap` | Arithmetic | $(B - 4) + (B - 3) + (B - 2) - 6 = 3B - 15$ and $3(B/2) - 3 < 4B - 15$ for even $B \ge 6$ `[pcc:unverified]` |
| 12 | `montgomery_batch_inversion_fermat_savings` | Arithmetic | $3(T - 1) + M_{\text{inv}} < T \cdot M_{\text{inv}}$ for all integers $T \ge 2$ and $M_{\text{inv}} \ge 4$ `[pcc:unverified]` |
| 13 | `hasse_prime_order_uniqueness_no_scan` | Arithmetic | $\text{cardE} > 0$, $\text{cardE} = k \cdot n$, and $\text{cardE} < 2n \implies k = 1 \land \text{cardE} = n$ `[pcc:unverified]` |

---

## 3. Empirical Panel 1 — Unified Stripped `m = 3` (`S_4`) Ladder on $E/\mathbb{F}_{65521}$ ($T = 64$)

Panel 1 compares our four in-crate implementations on 64 deterministic targets (`56` UNSAT + `8` planted `+++` SAT; `54` UNSAT + `10` SAT at $B = 24$) on $E/\mathbb{F}_{65521} : y^2 = x^3 + 3x + 53$ ($n = 65029, t = 493, j = 56719$): unstripped bivariate resultant `RR-Padé-S4-Res`, stripped unweighted `UG-F4`, stripped `(2, 1)`-weighted `PPW-GBM` (with `global_piv` reset fresh per target), and batched `BMT-SL-WSLP` (`head_only_intermediate = true`), reporting both **Cold-64 (compile-inclusive)** and **amortized** modeled unit-inv ops alongside measured `--release` wall-clock batch times `[pcc:unverified]`:

| $B$ | $\frac{(B-2)(B-4)}{2}$ | Pivs $\to$ Shifts | `S4-Res` Ops/Tgt | `UG-F4` Ops/Tgt | `PPW-GBM` Ops/Tgt (64-Tgt Wall) | **`BMT` Cold-64 / Amort Ops (Exec+Comp Wall)** | Batch Invs (`BMT`/`PPW`) | **Cold-64 / Amort (f256) Op Speedup vs `PPW` [Cold Wall]** | **Amort Speedup vs `S4-Res` / `UG`** |
| ---: | ---: | :---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **6** | `4` | `7 -> 2` | `1,848` | `416` | `308` (`0.46ms`) | **`304`** / `291` (`0.15+0.15ms`) | `69`/`384` | **`1.01x`** / `1.06x` (`3.69x`) [**`1.57x`**] | **`6.35x` / `1.43x`** `[pcc:unverified]` |
| **8** | `12` | `18 -> 5` | `8,295` | `1,875` | `1,560` (`1.63ms`) | **`856`** / `787` (`0.73+0.21ms`) | `74`/`831` | **`1.82x`** / `1.98x` (`5.29x`) [**`1.74x`**] | **`10.54x` / `2.38x`** `[pcc:unverified]` |
| **10** | `24` | `28 -> 7` | `25,159` | `6,550` | `4,218` (`6.04ms`) | **`2,478`** / `2,274` (`0.58+0.80ms`) | `80`/`1,404` | **`1.70x`** / `1.85x` (`4.56x`) [**`4.38x`**] | **`11.06x` / `2.88x`** `[pcc:unverified]` |
| **12** | `40` | `40 -> 8` | `60,316` | `16,195` | `9,523` (`9.05ms`) | **`6,132`** / `5,649` (`0.98+0.68ms`) | `90`/`2,107` | **`1.55x`** / `1.69x` (`3.56x`) [**`5.45x`**] | **`10.68x` / `2.87x`** `[pcc:unverified]` |
| **14** | `60` | `54 -> 9` | `123,934` | `43,699` | `19,298` (`17.85ms`) | **`13,328`** / `12,321` (`1.83+1.15ms`) | `103`/`2,939` | **`1.45x`** / `1.57x` (`2.84x`) [**`6.00x`**] | **`10.06x` / `3.55x`** `[pcc:unverified]` |
| **16** | `84` | `70 -> 10` | `228,212` | `93,675` | `35,941` (`397.5ms`) | **`26,168`** / `24,251` (`3.19+1.99ms`) | `118`/`3,899` | **`1.37x`** / `1.48x` (`2.37x`) [**`76.67x`**] | **`9.41x` / `3.86x`** `[pcc:unverified]` |
| **20** | `144` | `108 -> 12` | `619,492` | `303,424` | `103,171` (`662.0ms`) | **`82,267`** / `76,607` (`57.3+5.57ms`) | `250`/`6,203` | **`1.25x`** / `1.35x` (`1.79x`) [**`10.53x`**] | **`8.09x` / `3.96x`** `[pcc:unverified]` |
| **24** | `220` | `154 -> 14` | — | `888,310` | `246,898` (`1,344.7ms`) | **`202,868`** / `189,082` (`96.7+72.8ms`) | `215`/`9,036` | **`1.22x`** / `1.31x` (`1.58x`) [**`7.93x`**] | — / **`4.70x`** `[pcc:unverified]` |

---

## 4. Empirical Panel 2 — Higher-Arity `m in {4, 5}` (`S_5`, `S_6`) Batches on $E/\mathbb{F}_{65521}$

Panel 2 benchmarks `UG-F4`, `PPW-GBM`, and `BMT-SL-WSLP` across $m = 4$ ($S_5$, $B = 8..20$, $T = 64$, `head_only_intermediate = false`) and $m = 5$ ($S_6$, 5-summand, $B = 8..14$, $T \in \{64, 32\}$, `head_only_intermediate = true`) on $E/\mathbb{F}_{65521}$ (`100%` witness-tuple agreement across all targets) `[pcc:unverified]`:

| Arity $m$ | $B$ | $T$ | Pivs $\to$ Shifts | `UG-F4` Ops/Tgt | `PPW-GBM` Ops/Tgt ($T$-Tgt Wall) | **`BMT` Cold-$T$ / Amort Ops (Exec+Comp Wall)** | Batch Invs (`BMT`/`PPW`) | **Cold-$T$ / Amort (f256) Op Speedup vs `PPW` [Cold Wall]** | **Amort vs `UG-F4`** |
| :---: | ---: | ---: | :---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **$m = 4$ ($S_5$)** | **8** | `64` | `35 -> 13` | `12,163` | `4,055` (`8.15ms`) | **`3,377`** / `3,172` (`0.66+0.40ms`) | `121`/`1,507` | **`1.20x`** / `1.28x` (`3.34x`) [**`7.70x`**] | **`3.83x`** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **10** | `64` | `81 -> 31` | `103,486` | `36,084` (`316.8ms`) | **`25,759`** / `23,972` (`8.87+2.07ms`) | `212`/`3,312` | **`1.40x`** / `1.51x` (`2.21x`) [**`28.96x`**] | **`4.32x`** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **12** | `64` | `145 -> 50` | `536,001` | `192,036` (`1.074s`) | **`122,751`** / `113,212` (`92.9+73.2ms`) | `186`/`6,171` | **`1.56x`** / `1.70x` (`2.00x`) [**`6.46x`**] | **`4.73x`** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **14** | `64` | `230 -> 71` | `2,704,148` | `670,972` (`3.731s`) | **`464,242`** / `429,820` (`179.7+168.1ms`) | `260`/`10,277` | **`1.45x`** / `1.56x` (`1.70x`) [**`10.73x`**] | **`6.29x`** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **16** | `64` | `332 -> 85` | `12,752,146` | `1,849,945` (`9.912s`) | **`1,415,590`** / `1,316,562` (`209.8+422.8ms`) | `338`/`15,899` | **`1.31x`** / `1.41x` (`1.47x`) [**`15.67x`**] | **`9.69x`** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **20** | `64` | `648 -> 140` | — | `11,938,341` (`59.35s`) | **`9,467,877`** / `8,808,283` (`1.59+1.39s`) | `635`/`32,387` | **`1.26x`** / `1.36x` (`1.38x`) [**`19.91x`**] | — `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **8** | `64` | `42 -> 24` | `12,189` | `3,266` (`3.46ms`) | **`2,902`** / `2,749` (`0.63+0.40ms`) | `142`/`1,276` | **`1.13x`** / `1.19x` (`3.01x`) [**`3.36x`**] | **`4.43x`** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **10** | `64` | `162 -> 90` | `869,919` | `162,829` (`502.3ms`) | **`90,681`** / `82,953` (`26.5+8.96ms`) | `287`/`4,751` | **`1.80x`** / `1.96x` (`2.26x`) [**`14.15x`**] | **`10.49x`** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **12** | `32` | `379 -> 192` | `9,188,374` | `1,936,814` (`2.642s`) | **`1,158,961`** / `972,910` (`82.5+272.0ms`) | `245`/`6,011` | **`1.67x`** / `1.99x` (`2.06x`) [**`7.45x`**] | **`9.44x`** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **14** | `32` | `748 -> 360` | `87,319,443` | `12,099,403` (`19.51s`) | **`8,296,031`** / `7,079,637` (`0.62+1.69s`) | `447`/`12,474` | **`1.46x`** / `1.71x` (`1.73x`) [**`8.43x`**] | **`12.33x`** `[pcc:unverified]` |

---

## 5. Empirical Panel 3 — 60-Bit Strictly Ordinary Prime-Field Curve ($p = 576460752303424831$)

Panel 3 runs on the 60-bit strictly ordinary curve $E/\mathbb{F}_{576460752303424831} : y^2 = x^3 + 3x + 26$ ($n = 576460752280335551$ from offline PARI/GP `ellcard` / SEA, verified online in $O(\log n)$ via `from_hasse_verified_order`, $t = 23089281$, $j = 74600803239266753$), reporting modeled 60-bit Fermat-op counts (`adds + muls + 66 * invs`, where `fermat_inv_muls(p) = 66` for $a^{p-2} \bmod p$) alongside measured wall-clock batch times `[pcc:unverified]`. Across all `9/9` cells, `BMT-SL-WSLP` incurs **`0` fallbacks** and compresses modular inversions by **`15.18x–50.84x`** `[pcc:unverified]`:

| Arity $m$ | $B$ | $T$ | `UG-F4` 60-Bit Fermat Ops/Tgt | `PPW-GBM` 60-Bit Fermat Ops ($T$-Tgt Wall) | **`BMT` Cold-$T$ / Amort Fermat Ops (Exec+Comp Wall)** | Batch Invs (`PPW` $\to$ `BMT`) | **Inv Cut** | **Cold-$T$ / Amort Fermat Speedup vs `PPW` [Cold Wall] & vs `UG`** |
| :---: | ---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **$m = 3$** | **10** | `64` | `11,767` | `5,658` (`7.50ms`) | **`2,682`** / `2,370` (`0.96+0.40ms`) | `1,374 -> 50` | **`27.48x`** | **`2.11x`** / `2.39x` [**`5.53x`**] & **`4.96x`** `[pcc:unverified]` |
| **$m = 3$** | **14** | `64` | `54,570` | `22,276` (`89.17ms`) | **`13,631`** / `12,418` (`12.9+2.06ms`) | `2,910 -> 74` | **`39.32x`** | **`1.63x`** / `1.79x` [**`5.96x`**] & **`4.39x`** `[pcc:unverified]` |
| **$m = 3$** | **20** | `64` | `319,519` | `109,423` (`293.9ms`) | **`81,323`** / `75,246` (`18.0+11.4ms`) | `6,174 -> 125` | **`49.39x`** | **`1.35x`** / `1.45x` [**`10.00x`**] & **`4.25x`** `[pcc:unverified]` |
| **$m = 4$** | **10** | `64` | `115,435` | `38,426` (`98.19ms`) | **`24,588`** / `22,574` (`5.77+2.37ms`) | `3,242 -> 92` | **`35.24x`** | **`1.56x`** / `1.70x` [**`12.06x`**] & **`5.11x`** `[pcc:unverified]` |
| **$m = 4$** | **12** | `64` | `544,847` | `198,233` (`514.5ms`) | **`123,278`** / `113,330` (`69.2+10.8ms`) | `6,122 -> 137` | **`44.69x`** | **`1.61x`** / `1.75x` [**`6.43x`**] & **`4.81x`** `[pcc:unverified]` |
| **$m = 4$** | **14** | `64` | `2,579,371` | `681,214` (`1.833s`) | **`464,977`** / `429,886` (`254+118ms`) | `10,218 -> 201` | **`50.84x`** | **`1.47x`** / `1.58x` [**`4.93x`**] & **`6.00x`** `[pcc:unverified]` |
| **$m = 5$** | **8** | `64` | `19,600` | `4,629` (`21.09ms`) | **`3,208`** / `2,961` (`1.03+0.41ms`) | `1,214 -> 80` | **`15.18x`** | **`1.44x`** / `1.56x` [**`14.65x`**] & **`6.62x`** `[pcc:unverified]` |
| **$m = 5$** | **10** | `64` | `895,556` | `165,190` (`514.2ms`) | **`86,261`** / `78,217` (`51.1+9.63ms`) | `4,673 -> 137` | **`34.11x`** | **`1.92x`** / `2.11x` [**`8.47x`**] & **`11.45x`** `[pcc:unverified]` |
| **$m = 5$** | **12** | `32` | `9,100,044` | `1,949,123` (`2.806s`) | **`1,161,074`** / `973,466` (`152+255ms`) | `5,983 -> 217` | **`27.57x`** | **`1.68x`** / `2.00x` [**`6.90x`**] & **`9.35x`** `[pcc:unverified]` |

---

## 6. Empirical Panel 4 — Paired Cold End-to-End `[x]G == Q` Pure-IC Solves (`m = 3, 4, 5`)

Every solve below starts **100% cold** from `(E, G, Q)` (`|B| < 0.48 * sqrt(n)`, zero secret scalar visible to the solver), uses symmetric batch walk advancement across all three arms (`UG-F4`, `PPW-GBM`, `BMT-SL-WSLP`), verifies bit-identical candidate query streams via `stream_fnv64`, and reports **complete total-cold Fermat ops** (summing principal factor-base setup, walk initialization and step additions, per-query system construction, online 2-probe $\mathbb{F}_p \times \mathbb{F}_p$ compilation, elimination, $\mathbb{Z}/n\mathbb{Z}$ linear algebra, and on-curve `[x]G == Q` verification) alongside measured `--release` cold wall-clock times (`12/12` verified runs) `[pcc:unverified]`:

| Arity $m$ | Verified Ordinary Curve $E/\mathbb{F}_p$ | $n$ / $j(E)$ | $B$ / $T$ | Tr / Rels (`stream_fnv64`) | `UG-F4` Total Cold Ops (Wall) | `PPW-GBM` Total Cold Ops (Wall) | **`BMT-SL-WSLP` Total Cold Ops (Wall)** | **Total-Cold Speedup vs `PPW` (Fermat / f256 / Wall) & `UG`** | Recovered $x$ (`[x]G == Q`) |
| :---: | :--- | :---: | :---: | :---: | ---: | ---: | ---: | :---: | :---: |
| **$m = 3$ ($S_4$)** | $y^2 = x^3 + 2x + 13 / \mathbb{F}_{4099}$ | `4021` / `2756` | `14` / `32` | `160` / `16` (`0x45e8..c689`) | `7,449,175` (`131.6ms`) | `3,402,991` (`74.7ms`) | **`2,308,418` (`18.3ms`)** | **`1.47x` / `2.21x` / `4.09x`** & **`3.23x`** | `2741` (**PASS**) `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `12` / `32` | `64` / `23` (`0x3ca3..e2ad`) | `39,092,765` (`538.0ms`) | `14,040,727` (`274.9ms`) | **`10,760,434` (`97.8ms`)** | **`1.30x` / `1.43x` / `2.81x`** & **`3.63x`** | `1387` (**PASS**) `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 17 / \mathbb{F}_{1031}$ | `1061` / `847` | `10` / `32` | `63` / `15` (`0xaa26..aab2`) | `55,323,267` (`675.2ms`) | `11,458,875` (`259.2ms`) | **`8,930,110` (`114.8ms`)** | **`1.28x` / `1.37x` / `2.26x`** & **`6.20x`** | `883` (**PASS**) `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `12` / `16` | `32` / `15` (`0xb9fa..f079`) | `319,173,044` (`3.785s`) | `89,512,344` (`1.783s`) | **`83,916,342` (`0.916s`)** | **`1.07x` / `1.08x` / `1.95x`** & **`3.80x`** | `1511` (**PASS**) `[pcc:unverified]` |

---

## 7. Asymptotic Cost Accounting & Chow-Degree Duality Obstruction

1. **Explicit Asymptotic Cost vs Generic $O(\sqrt{p})$:** At factor-base size $B \approx p^{1/m}$, an $m$-summand walk target splits over $\mathcal{B}$ with probability $\approx \frac{B^m}{m!\, p}$, so collecting $B + O(1)$ relations requires $\Theta\!\left(m!\, \frac{p}{B^{m-1}}\right)$ candidate trials `[pcc:unverified]`. Because post-specialization elimination over the weighted staircase (`UG-F4`, `PPW-GBM`, and `BMT-SL-WSLP`) executes $C_{\text{oracle}}(m, B) = \Theta(B^{m-1})$ arithmetic nodes per target, total cold relation-collection work scales as $\Theta\!\left(\frac{p}{B^{m-1}} \cdot B^{m-1}\right) = \Theta(p)$ field operations — **strictly worse asymptotically than generic $O(\sqrt{p})$ square-root methods** `[pcc:unverified]`. Accordingly, `BMT-SL-WSLP` is a concrete constant-factor, symbolic-overhead, and modular-inversion amortization advance on the `RR-Padé` elimination kernel (`1.95x–15.67x` cold wall-clock speedups and `15.18x–50.84x` inversion compression), **not** a sub-$\sqrt{p}$ ECDLP break `[pcc:unverified]`.
2. **Why Unspecialized Pre-Elimination Hits the Chow-Degree Barrier:** Eliminating the witness variables $w = (u_1, v_0, \dots)$ *before* specializing $(x_R, y_R)$ produces a curve equation $\Psi_{B, m}(x_R, y_R) = 0$ vanishing on all signed $m$-sums $\pm P_{i_1} \pm \dots \pm P_{i_m}$, which necessarily has degree $\Theta(2^{m-1}\binom{B}{m}) = \Theta(B^m)$ and requires $\Omega(B^m) = \Omega(p)$ cold precomputation `[pcc:unverified]`. Reaching sub-$\sqrt{p}$ Pure-IC therefore requires breaking $C_{\text{oracle}}(m, B) = \Omega(B^{m-1})$ *without* expanding $\Psi_{B, m}(x_R, y_R)$ — i.e., coupled cross-target $(R_t, w)$ bilinear reduction where $T$ targets share internal algebraic evaluations in $o(B^{m-1})$ amortized work `[pcc:unverified]`.

---

## 8. Reproduction Commands (Linux & macOS Portable)

```bash
# 1. Run all 6 unit & cold end-to-end Pure-IC test suites (--release, zero warnings)
cd research/bmt_wslp_multipoint_ic_20261221/native
RUSTFLAGS="-D warnings -C debuginfo=0" cargo test --release

# 2. Regenerate results_summary.json across Panels 1-4
RUSTFLAGS="-D warnings -C debuginfo=0" cargo run --release -- ../results_summary.json

# 3. Build via Lake and axiom-audit all 13 Lean 4 lemmas (leanprover/lean4:v4.35.0-rc4)
cd ../lean
lake build
lean -o /tmp/BmtWslpUnifiedIc.olean BmtWslpUnifiedIc.lean
LEAN_PATH=/tmp lean --run ../../../tools/lean/AuditHeckeAxioms.lean BmtWslpUnifiedIc
```
