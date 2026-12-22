# Batched Multi-Target Selective-Linear Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`) and Unified Stripped `m in {3, 4, 5}` (`S_4`, `S_5`, `S_6`) Pure Index Calculus

## 1. Executive Summary & Scope

Every experiment, theorem, and solver in this study operates strictly under the repository's **Pure Index Calculus on Ordinary Non-Special Prime-Field Elliptic Curves** rules (`ecdlp-index-calculus-only`) `[pcc:unverified]`:

1. **Strictly Ordinary Non-Special Curves Only (`j != 0, 1728`), Including $O(\log n)$ 60-Bit Hasse Verification:** Every benchmark and discrete-logarithm curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ passes programmatic admission checks (`VerifiedOrdinaryCurveFp::new` and `VerifiedOrdinaryCurveFp::from_hasse_verified_order` in `native/src/fp_curve.rs`) verifying prime $p > 3$, $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\} \pmod p$, $\Phi_2(j, \{0, 1728\}) \not\equiv 0$, $\Phi_3(j, \{0, 1728\}) \not\equiv 0$, Frobenius discriminant $4p - t^2 \notin \{u^2, 3 u^2\}$ (excluding all curves $\mathbb{F}_p$-isogenous by Tate's theorem to $j \in \{0, 1728\}$), prime group order $n \ne p$, non-supersingularity ($t \not\equiv 0 \pmod p$), MOV embedding degree $k_{\text{emb}} \ge 25$, and strict sub-$\sqrt{n}$ factor-base sizing $|\mathcal{B}| < 0.48\sqrt{n}$ `[pcc:unverified]`. For 60-bit prime fields where point counting by $0..p$ enumeration is both infeasible and forbidden, `from_hasse_verified_order` verifies `#E(F_p) = n` in $O(\log n)$ field operations via deterministic primality testing of $p$ and $n$, $[n]G = \mathcal{O}$ for $G \ne \mathcal{O}$, and Hasse-interval uniqueness $p + 1 + 2\lfloor\sqrt{p}\rfloor < 2n$ (Theorem 12) `[pcc:unverified]`.
2. **100% Pure Algebraic Index Calculus Only:** Zero Baby-Step Giant-Step (BSGS), Pollard $\rho$, Kangaroo, distinguished-point walks, meet-in-the-middle / birthday tables, or `0..p` root scans appear anywhere in the codebase; univariate root finding uses purely algebraic Cantor–Zassenhaus splitting (`cz_roots`), Stage 1 builds deterministic `0%`-rejection Riemann–Roch principal-divisor Padé bases ($\sum_{i=1}^B P_i = \mathcal{O}$), Stage 2 compiles and executes algebraic straight-line syzygy elimination across batches of $T$ candidate targets $(x_{R_t}, y_{R_t})$, and Stage 3 solves modular linear algebra over $\mathbb{Z}/n\mathbb{Z}$ with direct on-curve `[x]G == Q` verification `[pcc:unverified]`.

### Headline Contributions

- **Unified Chart-Boundary Stripping Across $m \in \{3, 4, 5\}$ (`S_4`, `S_5`, `S_6`) & Universal $\binom{B - 2}{m - 1}$ Binomial Weighted Bézout Law:** At $m = 3$ ($S_4$, witness $U_w(z) = -y_R v_0 + u_1 z + z^2$, $V_w(z) = v_0$ under pole-deficit weights $\text{wt}(u_1, v_0) = (2, 1)$), we prove (Theorems 1–3, 8–9) that both $c_0(u_1, v_0) = -v_0(2 y_R u_1 + \alpha_1 v_0)$ and $P_w(0) = v_0(A_0(x_R) + y_R B_0(x_R))$ factor identically through the chart-boundary coordinate $v_0$, yielding $R_0(u_1, v_0) = v_0 \widetilde{R}_0(u_1, v_0)$ with stripped `(2, 1)`-weighted degrees $(\widetilde{R}_0, R_1, R_2) = (B - 3, B - 1, B - 3)$ `[pcc:unverified]`. Removing this previously unstripped $v_0 = 0$ boundary component drops the 2-equation $(2, 1)$-weighted Bézout quotient dimension at $m = 3$ to $\frac{(B - 3)(B - 2)}{2 \cdot 1} = \binom{B - 2}{2} = 6, 15, 28, 45, 66, 91, 153, 231$ across $B \in \{6, 8, 10, 12, 14, 16, 20, 24\}$, unifying the $(m - 1)$-equation weighted Bézout law $\binom{B - 2}{m - 1}$ across $m = 2$ ($B - 2$), $m = 3$ ($\binom{B - 2}{2}$), and $m = 4$ ($\binom{B - 2}{3}$) `[pcc:unverified]`.
- **Exact Artinian Gorenstein Socle Diagnosis vs Intermediate Weight-Drop Straight-Line Elimination:** We prove (Theorem 10) that for $m = 4$ ($S_5$), the 3-equation `(3, 2, 1)`-weighted complete intersection $A_3 = \mathbb{F}_p[u_1, v_0, u_2]/\langle R_3, \widetilde{R}_0, R_2 \rangle$ has Artinian Gorenstein socle weight $\sigma(B) = (B - 4) + (B - 3) + (B - 2) - 6 = 3B - 15$, forcing any raw input-only 4-equation Macaulay Nullstellensatz matrix to expand up to weight $\sigma(B) + B = 4B - 15$ (`49` at $B = 16$) `[pcc:unverified]`. By contrast, compiling intermediate weight-drop S-polynomials into a straight-line syzygy DAG keeps every node strictly inside $W_{\max}(4, B) = \frac{3}{2} B - 3$ (`21` at $B = 16$) `[pcc:unverified]`.
- **Batched Multi-Target Selective-Linear Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`):** Given a fixed factor base $(A_0, B_0)$, `BMT-SL-WSLP` compiles the pole-deficit weighted elimination trace once over the 2-probe product ring $\mathbb{F}_p \times \mathbb{F}_p$ (Theorem 6, separating universal syzygy cancellations `[0, 0]` from single-probe accidental zeros), eliminates all runtime monomial-exponent hashing, pair-queue maintenance, and dynamic sparse allocation, leaves intermediate shifted pivots un-tail-reduced (`0` field ops per `ShiftGenerator`, trimming `332` `PPW-GBM` pivots down to `85` kept shifts at $m = 4, B = 16$ and `54` pivots down to `9` kept shifts at $m = 3, B = 14$), selectively tail-reduces only the $m - 1$ low-weight linear generators for inline Maximal-Ideal Triangular Linear Short-Circuit evaluation (`0` fallbacks on `24/27` benchmark cells across Panels 1–3, including `9/9` cells on the 60-bit curve), and batches pivot normalizations across $T$ targets via Montgomery simultaneous inversion (Theorems 7 & 11) `[pcc:unverified]`:
  - **Panel 1 (`m = 3`, $S_4$ on $E/\mathbb{F}_{65521}$, $T = 64$):** `BMT-SL-WSLP` is **`6.35x–11.06x` faster than `RR-Padé-S4-Res`** (`2,274` vs `25,159` unit-inv ops at $B = 10$ = **`11.06x`**; `12,321` vs `123,934` at $B = 14$ = **`10.06x`**; `76,607` vs `619,492` at $B = 20$ = **`8.09x`**), **`1.43x–4.70x` faster than `UG-F4`**, and **`1.06x–1.98x` unit-inv (`1.58x–5.29x` 256-bit Fermat-equiv) faster than `PPW-GBM`** `[pcc:unverified]`.
  - **Panel 2 (`m \in \{4, 5\}$ on $E/\mathbb{F}_{65521}$):** At $m = 4$ ($S_5, T = 64$), `BMT-SL-WSLP` achieves **`1.28x–1.70x` unit-inv (`1.38x–3.34x` 256-bit Fermat-equiv) speedups over `PPW-GBM`** and **`3.83x–9.69x` over `UG-F4`** (`113.2k` vs `192.0k` `PPW-GBM` / `536.0k` `UG-F4` at $B = 12$) `[pcc:unverified]`. At $m = 5$ ($S_6$, 5-summand), `BMT-SL-WSLP` achieves **`1.19x–1.99x` unit-inv (`1.73x–3.01x` 256-bit Fermat-equiv) speedups over `PPW-GBM`** and **`4.43x–12.33x` over `UG-F4`** (`972.9k` vs `1.94M` `PPW-GBM` / `9.19M` `UG-F4` at $B = 12$; `7.08M` vs `12.10M` `PPW-GBM` / `87.32M` `UG-F4` at $B = 14$) `[pcc:unverified]`.
  - **Panel 3 (60-Bit Strictly Ordinary Curve $E/\mathbb{F}_{576460752303424831}$, $n = 576460752280335551, j = 74600803239266753$):** Montgomery simultaneous pivot inversion compresses modular inversions by **`15.18x–50.84x`** (`201` vs `10,218` inversions across 64 targets at $m = 4, B = 14$, with `0` fallbacks across all `9/9` cells) and delivers **`1.45x–2.39x` real 60-bit Fermat-op speedups over `PPW-GBM`** (**`4.25x–11.45x` over `UG-F4`**) `[pcc:unverified]`.
  - **Panel 4 (Paired Cold End-to-End `[x]G == Q` Pure-IC Solves, `12/12` Verified Runs Charging Online 2-Probe Compilation Inside the Cold Ledger):** Even when charging the 2-probe $\mathbb{F}_p \times \mathbb{F}_p$ compilation cost directly inside the cold relation-collection ledger, `BMT-SL-WSLP` beats cold `PPW-GBM` across every arity $m \in \{3, 4, 5\}$ (`1.48x` cold Fermat / `2.43x` f256 at $m = 3, B = 14$; `1.31x` / `1.44x` at $m = 4, B = 12$; `1.28x` / `1.38x` at $m = 5, B = 10$; `1.07x` / `1.08x` at $m = 5, B = 12$) and beats cold `UG-F4` by **`3.25x–6.21x`** `[pcc:unverified]`.
- **Lean 4 Formalization (`12` theorems, `0` `sorry`, `0` trusted axioms):** All twelve algebraic, weighted-Bézout, Artinian Gorenstein socle, Montgomery batch-inversion, and Hasse prime-order uniqueness theorems in `lean/BmtWslpUnifiedIc.lean` compile natively under `leanprover/lean4:v4.35.0-rc4` and pass `tools/lean/AuditHeckeAxioms.lean` (`audited 12 theorems; 0 failing, 0 trusted`) `[pcc:unverified]`.

![Visual Summary](REPORT.svg)

---

## 2. Unified `m in {3, 4, 5}` Theory & Machine-Checked Lean 4 Theorems (`BmtWslpUnifiedIc.lean`)

Let $\mathcal{B} = \{P_1, \dots, P_B\} \subset E(\mathbb{F}_p)$ be a size-$B$ principal-divisor factor base satisfying $\sum_{i=1}^B P_i = \mathcal{O}$ (`0%` construction rejections), with unique 1D Riemann–Roch section $A_0(x) - y B_0(x) \in \mathcal{L}(B\mathcal{O})$ ($\deg A_0 = B/2$, $\deg B_0 = (B - 4)/2$ for even $B \ge 6$) `[pcc:unverified]`. For each candidate target $R_t = (x_{R_t}, y_{R_t}) \in E(\mathbb{F}_p)$ in shifted coordinate $z = x - x_{R_t}$, the witness section $U_w(z) - y V_w(z) \in \mathcal{L}((m + 1)\mathcal{O})$ vanishing at $-R_t = (0, -y_{R_t})$ is parameterized under pole-deficit weights $(m - 1, \dots, 2, 1)$ by `[pcc:unverified]`:

- **$m = 3$ ($S_4$, weights $\text{wt}(u_1, v_0) = (2, 1)$):** $U_w(z) = -y_R v_0 + u_1 z + z^2$, $V_w(z) = v_0$, yielding stripped remainders $(\widetilde{R}_0, R_1, R_2)$ of exact `(2, 1)`-weights $(B - 3, B - 1, B - 3)$ `[pcc:unverified]`.
- **$m = 4$ ($S_5$, weights $\text{wt}(u_1, v_0, u_2) = (3, 2, 1)$):** $U_w(z) = -y_R v_0 + u_1 z + u_2 z^2$, $V_w(z) = v_0 + z$, yielding stripped remainders $(\widetilde{R}_0, R_1, R_2, R_3)$ of exact `(3, 2, 1)`-weights $(B - 3, B, B - 2, B - 4)$ `[pcc:unverified]`.
- **$m = 5$ ($S_6$, weights $\text{wt}(u_1, v_0, u_2, v_1) = (4, 3, 2, 1)$):** $U_w(z) = -y_R v_0 + u_1 z + u_2 z^2 + z^3$, $V_w(z) = v_0 + v_1 z$, yielding stripped remainders $(\widetilde{R}_0, R_1, R_2, R_3, R_4)$ of exact `(4, 3, 2, 1)`-weights $(B - 3, B + 1, B - 1, B - 3, B - 5)$ `[pcc:unverified]`.

| # | Lean 4 Theorem (`BmtWslpUnifiedIc`) | Mathematical Statement Verified (`0` `sorry`) |
| ---: | :--- | :--- |
| 1 | `m3_witness_norm_vanishes_at_neg_target` | $(-y_R v_0)^2 - f(x_R) v_0^2 = 0$ on $y_R^2 = f(x_R)$, proving $z \mid (U_w^2 - f(z + x_R) V_w^2)$ at $m = 3$ `[pcc:unverified]` |
| 2 | `m3_witness_norm_c0_divisible_by_v0` | Exact factorization $c_0(u_1, v_0) = -v_0 (2 y_R u_1 + \alpha_1 v_0)$ divisible by chart-boundary $v_0$ `[pcc:unverified]` |
| 3 | `m3_pade_eval_at_zero_divisible_by_v0` | $P_w(0) = v_0 (A_0(x_R) + y_R B_0(x_R))$, proving $R_0(u_1, v_0) = v_0 \widetilde{R}_0(u_1, v_0)$ at $m = 3$ `[pcc:unverified]` |
| 4 | `wslp_spoly_step_preserves_vanishing` | Every shifted S-polynomial reduction step preserves common zeros $w^*$, certifying `0` false UNSATs `[pcc:unverified]` |
| 5 | `two_distinct_roots_evaluation_det_nonzero` | Distinct witness coordinates $a \ne b$ have nonzero $2 \times 2$ evaluation determinant $b - a \ne 0$ `[pcc:unverified]` |
| 6 | `two_probe_product_ring_syzygy_soundness` | $(a_0 - b_0 = 0 \land a_1 - b_1 = 0) \leftrightarrow (a_0 = b_0 \land a_1 = b_1)$ in $\mathbb{F}_p \times \mathbb{F}_p$ `[pcc:unverified]` |
| 7 | `montgomery_batch_inversion_three_way` | Single inverse $(a_1 a_2 a_3)^{-1}$ plus prefix-suffix products recovers $a_1^{-1}, a_2^{-1}, a_3^{-1}$ `[pcc:unverified]` |
| 8 | `m3_weighted_remainder_degree_bounds` | Inductive `(2, 1)`-weight bound proves $(\widetilde{R}_0, R_1, R_2) = (B - 3, B - 1, B - 3)$ for all even $B \ge 6$ `[pcc:unverified]` |
| 9 | `universal_binomial_bezout_m3` | $2 \mid (B - 2)(B - 3)$ with $\binom{B - 2}{2} = 6, 15, 28, 45, 66, 91, 153, 231$ across $B = 6..24$ `[pcc:unverified]` |
| 10 | `gorenstein_socle_and_wslp_degree_gap` | Artinian Gorenstein socle $3B - 15$ forces Macaulay bound $4B - 15 > \frac{3}{2} B - 3 = W_{\max}(4, B)$ `[pcc:unverified]` |
| 11 | `montgomery_batch_inversion_fermat_savings` | $3(T - 1) + M_{\text{inv}} < T \cdot M_{\text{inv}}$ for all batch sizes $T \ge 2$ and $M_{\text{inv}} \ge 4$ `[pcc:unverified]` |
| 12 | `hasse_prime_order_uniqueness_no_scan` | `cardE = k * n`, `cardE > 0`, and `cardE < 2 * n` force `k = 1` and `#E(F_p) = n` in $O(\log n)$ ops `[pcc:unverified]` |

---

## 3. Empirical Panel 1 — Unified Stripped `m = 3` (`S_4`) Ladder on $E/\mathbb{F}_{65521}$ ($T = 64$)

Panel 1 compares four solvers on 64 deterministic targets (`56` UNSAT + `8` planted `+++` SAT; `54` UNSAT + `10` SAT at $B = 24$) on the verified strictly ordinary curve $E/\mathbb{F}_{65521} : y^2 = x^3 + 3x + 53$ ($n = 65029, t = 493, j = 56719$): unstripped bivariate resultant `RR-Padé-S4-Res` (`f4_and_resultant.rs`), stripped unweighted `UG-F4`, stripped `(2, 1)`-weighted `PPW-GBM`, and batched `BMT-SL-WSLP` (`head_only_intermediate = true`) `[pcc:unverified]`:

| $B$ | $\binom{B-2}{2}$ | Pivots $\to$ Kept Shifts | `RR-Padé-S4-Res` Ops/Target | `UG-F4` Ops/Target | `PPW-GBM` Ops/Target | **`BMT-SL-WSLP` Amort / Cold-64 Ops** | Batch Invs (`BMT` vs `PPW`) | Fallbacks | **Speedup vs `S4-Res` / `UG-F4` / `PPW` (Unit / f256)** |
| ---: | ---: | :---: | ---: | ---: | ---: | :---: | :---: | ---: | :---: |
| **6** | `6` | `7 -> 2` | `1,848` | `416` | `308` | **`291`** / `307` | `69` vs `384` | `0` | **`6.35x`** / **`1.43x`** / **`1.06x` (`3.69x`)** `[pcc:unverified]` |
| **8** | `15` | `18 -> 5` | `8,295` | `1,875` | `1,560` | **`787`** / `862` | `74` vs `831` | `0` | **`10.54x`** / **`2.38x`** / **`1.98x` (`5.29x`)** `[pcc:unverified]` |
| **10** | `28` | `28 -> 7` | `25,159` | `6,550` | `4,218` | **`2,274`** / `2,490` | `80` vs `1,404` | `0` | **`11.06x`** / **`2.88x`** / **`1.85x` (`4.56x`)** `[pcc:unverified]` |
| **12** | `45` | `40 -> 8` | `60,316` | `16,195` | `9,523` | **`5,649`** / `6,153` | `90` vs `2,107` | `0` | **`10.68x`** / **`2.87x`** / **`1.69x` (`3.56x`)** `[pcc:unverified]` |
| **14** | `66` | `54 -> 9` | `123,934` | `43,699` | `19,298` | **`12,321`** / `13,364` | `103` vs `2,939` | `0` | **`10.06x`** / **`3.55x`** / **`1.57x` (`2.84x`)** `[pcc:unverified]` |
| **16** | `91` | `70 -> 10` | `228,212` | `93,675` | `35,941` | **`24,251`** / `26,224` | `118` vs `3,899` | `0` | **`9.41x`** / **`3.86x`** / **`1.48x` (`2.37x`)** `[pcc:unverified]` |
| **20** | `153` | `108 -> 12` | `619,492` | `303,424` | `103,171` | **`76,607`** / `82,381` | `250` vs `6,203` | `1` | **`8.09x`** / **`3.96x`** / **`1.35x` (`1.79x`)** `[pcc:unverified]` |
| **24** | `231` | `154 -> 14` | — | `888,310` | `246,898` | **`189,082`** / `203,073` | `215` vs `9,036` | `0` | — / **`4.70x`** / **`1.31x` (`1.58x`)** `[pcc:unverified]` |

**Why `BMT-SL-WSLP` Dominates `RR-Padé-S4-Res` by `6.35x–11.06x` at $m = 3$:** `RR-Padé-S4-Res` leaves $R_0(u_1, v_0)$ unstripped at weight $B - 2$ and evaluates two bivariate Sylvester resultants over $\mathbb{F}_p[v_0]$ on every UNSAT target (`25,159` ops at $B = 10$; `123,934` ops at $B = 14`), whereas stripping $v_0 \mid R_0$ to weight $B - 3$ and compiling the 3-equation `(2, 1)`-weighted syzygy DAG needs only `7` to `14` un-tail-reduced `ShiftGenerator` nodes across $B = 10..24$ (`2,274` ops at $B = 10$; `12,321` ops at $B = 14`) `[pcc:unverified]`.

---

## 4. Empirical Panel 2 — Higher-Arity `m in {4, 5}` (`S_5`, `S_6`) Batches on $E/\mathbb{F}_{65521}$

Panel 2 benchmarks `UG-F4`, `PPW-GBM`, and `BMT-SL-WSLP` across $m = 4$ ($S_5$, $B = 8..20$, $T = 64$, `head_only_intermediate = false`) and $m = 5$ ($S_6$, 5-summand, $B = 8..14$, $T \in \{64, 32\}$, `head_only_intermediate = true`) on $E/\mathbb{F}_{65521}$ (`100%` exact witness-tuple agreement across all targets) `[pcc:unverified]`:

| Arity $m$ | $B$ | $T$ | Pivots $\to$ Kept Shifts | `UG-F4` Ops/Target | `PPW-GBM` Ops/Target | **`BMT-SL-WSLP` Amort / Cold-$T$ Ops** | Batch Invs (`BMT` vs `PPW`) | Fallbacks | **Speedup vs `UG-F4` / `PPW` (Unit / f256)** |
| :---: | ---: | ---: | :---: | ---: | ---: | :---: | :---: | ---: | :---: |
| **$m = 4$ ($S_5$)** | **8** | `64` | `35 -> 13` | `12,163` | `4,055` | **`3,172`** / `3,386` | `121` vs `1,507` | `0` | **`3.83x`** / **`1.28x` (`3.34x`)** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **10** | `64` | `81 -> 31` | `103,486` | `36,084` | **`23,972`** / `25,778` | `212` vs `3,312` | `1` | **`4.32x`** / **`1.51x` (`2.21x`)** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **12** | `64` | `145 -> 50` | `536,001` | `192,036` | **`113,212`** / `122,793` | `186` vs `6,171` | `0` | **`4.73x`** / **`1.70x` (`2.00x`)** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **14** | `64` | `230 -> 71` | `2,704,148` | `670,972` | **`429,820`** / `464,323` | `260` vs `10,277` | `0` | **`6.29x`** / **`1.56x` (`1.70x`)** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **16** | `64` | `332 -> 85` | `12,752,146` | `1,849,945` | **`1,316,562`** / `1,415,735` | `338` vs `15,899` | `0` | **`9.69x`** / **`1.41x` (`1.47x`)** `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | **20** | `64` | `648 -> 140` | — | `11,938,341` | **`8,808,283`** / `9,468,258` | `635` vs `32,387` | `0` | — / **`1.36x` (`1.38x`)** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **8** | `64` | `42 -> 24` | `12,189` | `3,266` | **`2,749`** / `2,908` | `142` vs `1,276` | `0` | **`4.43x`** / **`1.19x` (`3.01x`)** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **10** | `64` | `162 -> 90` | `869,919` | `162,829` | **`82,953`** / `90,696` | `287` vs `4,751` | `1` | **`10.49x`** / **`1.96x` (`2.26x`)** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **12** | `32` | `379 -> 192` | `9,188,374` | `1,936,814` | **`972,910`** / `1,159,036` | `245` vs `6,011` | `0` | **`9.44x`** / **`1.99x` (`2.06x`)** `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | **14** | `32` | `748 -> 360` | `87,319,443` | `12,099,403` | **`7,079,637`** / `8,296,198` | `447` vs `12,474` | `0` | **`12.33x`** / **`1.71x` (`1.73x`)** `[pcc:unverified]` |

---

## 5. Empirical Panel 3 — 60-Bit Strictly Ordinary Prime-Field Curve ($p = 576460752303424831$)

To measure genuine large-characteristic inversion amortization without synthetic cost extrapolation, Panel 3 runs directly on the verified 60-bit strictly ordinary curve $E/\mathbb{F}_{576460752303424831} : y^2 = x^3 + 3x + 26$ ($n = 576460752280335551$, Frobenius trace $t = 23089281$, $j = 74600803239266753$, $66$ multiplications per Fermat inversion $a^{p-2} \bmod p$) `[pcc:unverified]`. Across all `9/9` `(arity, B)` cells, `BMT-SL-WSLP` incurs **`0` fallbacks** and compresses modular inversions by **`15.18x–50.84x`** `[pcc:unverified]`:

| Arity $m$ | $B$ | $T$ | `UG-F4` Real 60-Bit Fermat Ops/Target | `PPW-GBM` Real 60-Bit Fermat Ops/Target | **`BMT-SL-WSLP` Real 60-Bit Fermat Ops/Target** | Batch Inversions (`PPW` $\to$ `BMT`) | **Inversion Compression** | Fallbacks | **Real 60-Bit Fermat Speedup (`vs PPW` / `vs UG`)** |
| :---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: | ---: | :---: |
| **$m = 3$** | **10** | `64` | `11,767` | `5,658` | **`2,370`** | `1,374 -> 50` | **`27.48x`** | `0` | **`2.39x` / `4.96x`** `[pcc:unverified]` |
| **$m = 3$** | **14** | `64` | `54,570` | `22,276` | **`12,418`** | `2,910 -> 74` | **`39.32x`** | `0` | **`1.79x` / `4.39x`** `[pcc:unverified]` |
| **$m = 3$** | **20** | `64` | `319,519` | `109,423` | **`75,246`** | `6,174 -> 125` | **`49.39x`** | `0` | **`1.45x` / `4.25x`** `[pcc:unverified]` |
| **$m = 4$** | **10** | `64` | `115,435` | `38,426` | **`22,574`** | `3,242 -> 92` | **`35.24x`** | `0` | **`1.70x` / `5.11x`** `[pcc:unverified]` |
| **$m = 4$** | **12** | `64` | `544,847` | `198,233` | **`113,330`** | `6,122 -> 137` | **`44.69x`** | `0` | **`1.75x` / `4.81x`** `[pcc:unverified]` |
| **$m = 4$** | **14** | `64` | `2,579,371` | `681,214` | **`429,886`** | `10,218 -> 201` | **`50.84x`** | `0` | **`1.58x` / `6.00x`** `[pcc:unverified]` |
| **$m = 5$** | **8** | `64` | `19,600` | `4,629` | **`2,961`** | `1,214 -> 80` | **`15.18x`** | `0` | **`1.56x` / `6.62x`** `[pcc:unverified]` |
| **$m = 5$** | **10** | `64` | `895,556` | `165,190` | **`78,217`** | `4,673 -> 137` | **`34.11x`** | `0` | **`2.11x` / `11.45x`** `[pcc:unverified]` |
| **$m = 5$** | **12** | `32` | `9,100,044` | `1,949,123` | **`973,466`** | `5,983 -> 217` | **`27.57x`** | `0` | **`2.00x` / `9.35x`** `[pcc:unverified]` |

---

## 6. Empirical Panel 4 — Paired Cold End-to-End `[x]G == Q` Pure-IC Solves (`m = 3, 4, 5`)

Every solve below starts **100% cold** from `(E, G, Q)` (`|B| < 0.48 * sqrt(n)`, zero secret scalar visible to the solver), seeds Relation #0 with the free Abel–Jacobi principal-divisor relation $\sum_{i=1}^B \log_G(P_i) \equiv 0 \pmod n$, **charges `BMT-SL-WSLP`'s online 2-probe $\mathbb{F}_p \times \mathbb{F}_p$ compilation cost directly inside the cold op ledger**, collects relations in batches of $T \in \{16, 32\}$ candidate targets $R_t = [a_t]G + [b_t]Q$ against identical point streams under `UG-F4` and `PPW-GBM`, solves modular linear algebra over $\mathbb{Z}/n\mathbb{Z}$, and verifies `[x]G == Q` on-curve (`12/12` verified runs across 4 paired instances spanning $m = 3, 4, 5$) `[pcc:unverified]`:

| Arity $m$ | Verified Ordinary Curve $E/\mathbb{F}_p$ | $n$ / $j(E)$ | $B$ / $T$ | Trials / Rels | `UG-F4` Cold Fermat Ops | `PPW-GBM` Cold Fermat Ops | **`BMT-SL-WSLP` Cold Fermat Ops (incl. compile)** | **Cold Speedup vs `PPW` (Fermat / f256) & `UG`** | Recovered $x$ (`[x]G == Q`) |
| :---: | :--- | :---: | :---: | :---: | ---: | ---: | ---: | :---: | :---: |
| **$m = 3$ ($S_4$)** | $y^2 = x^3 + 2x + b / \mathbb{F}_{4099}$ | `4021` / `2756` | `14` / `32` | `160` / `16` | `7,421,261` | `3,375,077` | **`2,281,556`** | **`1.48x` (`2.43x`)** / **`3.25x`** | `2741` (**PASS**) `[pcc:unverified]` |
| **$m = 4$ ($S_5$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `12` / `32` | `64` / `23` | `39,061,052` | `14,009,014` | **`10,730,911`** | **`1.31x` (`1.44x`)** / **`3.64x`** | `1387` (**PASS**) `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 17 / \mathbb{F}_{1031}$ | `1061` / `847` | `10` / `32` | `63` / `15` | `55,302,119` | `11,437,727` | **`8,909,665`** | **`1.28x` (`1.38x`)** / **`6.21x`** | `883` (**PASS**) `[pcc:unverified]` |
| **$m = 5$ ($S_6$)** | $y^2 = x^3 + x + 21 / \mathbb{F}_{2017}$ | `2027` / `1400` | `12` / `16` | `32` / `15` | `319,154,231` | `89,493,531` | **`83,899,697`** | **`1.07x` (`1.08x`)** / **`3.80x`** | `1511` (**PASS**) `[pcc:unverified]` |

---

## 7. Asymptotic Honesty — Post-Specialization `BMT-SL-WSLP` vs Unspecialized Chow-Degree Barrier

1. **What `BMT-SL-WSLP` and Unified $m \in \{3, 4, 5\}$ Stripping Resolve:** Unifying exact $v_0 \mid R_0$ chart-boundary stripping across $m \in \{3, 4, 5\}$ locks the $(m - 1)$-equation weighted Bézout quotient dimension to $\binom{B - 2}{m - 1}$, eliminates the `6.35x–11.06x` resultant overhead at $m = 3$, removes all dynamic Gröbner/F4 symbolic overhead via a 2-probe straight-line DAG with selective linear-only tail-reduction, and compresses modular inversions by up to **`50.84x`** on 60-bit prime fields `[pcc:unverified]`.
2. **Why Sub-$\sqrt{p}$ Cold Pure-IC Still Faces the Chow-Degree Duality Obstruction:** Why not eliminate the witness coordinates $w = (u_1, v_0, \dots)$ *before* specializing $(x_R, y_R)$ and then evaluate the resulting curve equation $\Psi_{B, m}(x_R, y_R) = 0$ across $T$ targets via fast multipoint evaluation? Because on the curve $y_R^2 = f(x_R)$, the target-specialized witness variety vanishes if and only if $R$ equals one of the $\binom{B}{m}$ signed factor-base $m$-sums $\pm P_{i_1} \pm \dots \pm P_{i_m}$, so the unspecialized Chow/eliminant polynomial $\Psi_{B, m}(x_R, y_R)$ necessarily has degree $\Theta(2^{m-1}\binom{B}{m}) = \Theta(B^m)$ `[pcc:unverified]`. Computing $\Psi_{B, m}$ cold costs $\Omega(B^m)$ operations before a single target is tested — exceeding the entire random-walk trial budget when $B = p^{1/m}$ — whereas post-specialization `BMT-SL-WSLP` avoids materializing the degree-$\Theta(B^m)$ eliminant but still executes $|V_{\text{DAG}}(m, B)| = \Theta(B^{m-1})$ straight-line arithmetic nodes per target `[pcc:unverified]`. Achieving $o(B^{m-1})$ amortized oracle cost without $\Omega(B^m)$ cold precomputation therefore requires **coupled $(R_t, w)$-homomorphism or algebraic-code batching** where $T$ targets share internal bilinear reductions without expanding $\Psi_{B, m}(x_R, y_R)$ `[pcc:unverified]`.

---

## 8. Reproduction Commands

```bash
# 1. Run all 5 unit & cold end-to-end Pure-IC test suites (--release, zero warnings)
cd research/bmt_wslp_multipoint_ic_20261221/native
RUSTFLAGS="-D warnings -C debuginfo=0" cargo test --release

# 2. Regenerate results_summary.json across Panels 1-4
RUSTFLAGS="-D warnings -C debuginfo=0" cargo run --release -- ../results_summary.json

# 3. Compile and axiom-audit all 12 Lean 4 theorems (leanprover/lean4:v4.35.0-rc4)
cd ../lean
TMPDIR=/private/tmp lean -o /private/tmp/BmtWslpUnifiedIc.olean BmtWslpUnifiedIc.lean
LEAN_PATH=/private/tmp lean --run ../../../tools/lean/AuditHeckeAxioms.lean BmtWslpUnifiedIc
```
