# Abel–Jacobi Riemann–Roch Padé (`RR-Padé`) Ordinate Graphs, $O(1)$-RAM Tower Percolation & Higher-Arity Remainder Duality for Prime-Field Pure Index Calculus

**Study ID:** `RR-PADE-PURE-IC-20261213` · **Tracking PR:** `#2787` · **Visual Summary:** `REPORT.svg` · **Combined PDF:** `REPORT.pdf` `[pcc:unverified]`

> **Scope, Curve Guardrails & Epistemic Standing:** Every algorithm, baseline, and measurement in this study operates strictly within the **Pure Index Calculus** paradigm (`|B u L| < 0.48 * sqrt(n)`, zero BSGS, zero Pollard $\rho$/Kangaroo, zero MITM tables) on **strictly ordinary non-special prime-field curves** ($E/\mathbb{F}_p: y^2 = x^3 + ax + b$ certified for $\Delta \not\equiv 0$, $j(E) \not\equiv 0, 1728 \pmod p$, Tate-non-$\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$ via $4p - t^2 \notin \square \cup 3\square$, $t \not\equiv 0 \pmod p$, $\#E(\mathbb{F}_p) \ne p$, and MOV embedding degree $k \ge 25$) `[pcc:unverified]`. All empirical operation counts, scaling slopes, and end-to-end discrete-log recoveries (`42/42` cold `[x]G == Q` solves across $p \in [1031, 16496639]$) carry `[pcc:unverified]` standing pending independent cross-model replay `[pcc:unverified]`. The `13` formal lemmas in `research/rr_pade_pure_ic_20261213/lean/RrPadePureIc.lean` (`leanprover/lean4:v4.35.0-rc4`, `0` `sorry`, `0` trusted axioms) certify the underlying commutative-ring, finite-chart field, boundary-stripping, `(2,1)`-exponent, and étale-product identities under `propext`, `Classical.choice`, and `Quot.sound` only, and do not certify empirical benchmark execution `[pcc:unverified]`.

---

## 1. Executive Summary & Attribution to Prior Repository Baselines

Recent prime-field index-calculus studies on `main` left three structural bottlenecks open `[pcc:unverified]`:

1. **The $1/(2d)!$ Split-Graph Construction Wall (`prime_qq_prym_relations`, PR `#2736`; `prime_m3_pencil_ratchet`, PR `#2755`; `prime_m4_ratchet`, PR `#2822`):** Polynomial ordinate graphs $y = h(x)$ ($B_0(x) = 1$, $\deg h = d$, $B = d + 3$ or $2d$) require $h(x)^2 - (x^3 + ax + b)$ to split completely over $\mathbb{F}_p$, occurring at random with Chebotarev density $\approx 1/(2d)!$ (requiring multi-trial stochastic Frobenius search at $d = 5, 6$ and becoming unreachable for $B \ge 16$), while keeping ordinate degree $B - 3$ on arbitrary bases `[pcc:unverified]`.
2. **The $O(L)$-RAM Sieve Bottleneck & $n^{3/4}$ Percolation Wall:** Standard 1-LP and 2-LP Pure-IC sieves materialize an $O(L)$ abscissa lookup table ($|\mathcal{L}| \propto n^{1/2}$) and leave untested whether coupling $m \ge 3$ principal-divisor hyperedges with $O(1)$-RAM algebraic-tower predicates lowers the $n^{3/4}$ field-operation exponent `[pcc:unverified]`.
3. **Higher-Arity ($m \ge 4$) Semaev Regularity Explosion & the Log-Depth Remainder Question:** Ordered Semaev $S_{m+1}$ elimination in $m$ abscissa variables reaches affine F4 peak pair degree `32` (`11.22B` F4 ops) already at $m = 4, B = 6$, while multiset quotient evaluation (`suite/research/s4_shared_grid_20261212` and `suite/research/s4_rank_profile_20261212`, PR `#2728`, which independently established $\mathbb{F}_p^N$ multiset-grid evaluation and Buchberger–Möller / Strassen rank-profile bounds on 10 fixed $S_4$ fixtures) scans $N = \binom{B + m - 1}{m}$ orbits `[pcc:unverified]`.

This study executes three parallel native-Rust and Lean-4 tracks (`suite/src/cryptanalysis/rr_pade_ic/`, `suite/src/cryptanalysis/rr_pade_percolation_ic.rs`, `suite/src/cryptanalysis/rr_pade_logdepth_probe.rs`) `[pcc:unverified]`:

- **Track 1 (`RR-Padé-4B`, `RR-Padé-S4`, `EQ-SBM` + `13` Lean 4 Theorems):** Replaces $y = h(x)$ with the **Abel–Jacobi Riemann–Roch Padé (`RR-Padé`) principal-divisor ordinate graph** $f_B(x, y) = A_0(x) - y B_0(x) \in \mathcal{L}(B\mathcal{O})$ constructed deterministically in **1 trial (`0%` rejections for every $B \ge 4$)** from $B - 1$ prescribed points plus $P_B = -\sum_{i=1}^{B-1} P_i$, halving degrees to $(\lfloor B/2 \rfloor, \lfloor (B-3)/2 \rfloor)$, supplying a free linear relation $\sum_{i=1}^B \log_G(P_i) \equiv 0 \pmod n$, and certifying zero finite-chart parasitic roots (`Theorem 1a–1c`) `[pcc:unverified]`. At $m = 2$ on `E/F_8209` (testing all 4 sign branches + tangent doubles), `RR-Padé-4B` runs in flat `26.7–28.9 B^2` ops (`12.09x–15.15x` faster than Dense 3-var F4 at $B = 6, 8$ and `1.86x–3.20x` faster than same-base `qq-horner` up to $B = 32$, whereas true split $B_0 = 1$ `qq-horner` is `1.38x–1.62x` cheaper per target at $B \in \{6, 8\}$ when constructible but unreachable for $B \ge 12$) `[pcc:unverified]`. At $m = 3$, `EQ-SBM` beats `s4_shared_grid` Closure by **`42.0x–136.6x` (SAT) and `555.9x` (UNSAT)** on the matched `p = 23` / `p = 1009` shared-grid panel (`29.9x–1,262x` vs Multiset F4; `3,935x–31,606x` vs Ordered $S_4$ F4) `[pcc:unverified]`. On same-curve large-prime point decomposition (`E/F_8209` and `E/F_7681`), `RR-Padé-S4` achieves $\tilde{O}(B^3)$ $(2,1)$-weighted resultant scaling (`4,401x–15,552x` faster than same-curve `Ordered S_4 F4` at $B = 6, 8$), while same-curve `EQ-SBM`'s hoisted $\Theta(N + s^3)$ scan has a smaller $B^3$ constant whenever $s \le 1$ (`1,025–21,485` vs `934–446,446` ops across $B = 6..20$), and both `m = 2` and `m = 3` pass `4/4` cold Sparse Krylov Wiedemann `[x]G == Q` solves `[pcc:unverified]`.
- **Track 2 (`O(1)`-RAM Algebraic-Tower LP Percolation, `12..24` Bits):** Verifies `36/36` cold `[x]G == Q` Pure-IC solves across 9 certified ordinary curves ($p = 3,889 \dots 16,496,639$, `4,212.5x` subgroup span) `[pcc:unverified]`. Replacing materialized $O(L)$ tables with $O(1)$-RAM Kummer (`3` words), Dickson–Chebyshev (`3` words), and projective 7-step Vélu 2-isogeny (`15` words) predicates drops stored LP vertex scaling from $|\mathcal{L}| \propto n^{0.5114}$ down to $n^{0.3384\text{--}0.3967}$ (`3.61x–4.66x` LP vertex compression at 24 bits; **`5.41x–6.98x` homogeneous `u64`-word memory reduction** vs preallocated `12*L`-word hash+DSU, and **`2.80x–3.33x`** vs `4*L` hash + lazy `8*peak_lp` DSU) `[pcc:unverified]`. Coupling $m = 3$ `RR-Padé` parabola hyperedges (`Arm C`) cuts 24-bit EC probes by **`13.33x`** (probe slope **`0.3772 < 0.5`** vs `0.6286` in `Arm B`); within homogeneous per-tower OLS ladders (`Kummer`: `0.66–0.73` vs `0.97` 0-LP; `Dickson`: `0.80–0.84` vs `1.01` 0-LP), `Arm B`, `Arm C`, and `Arm D` have overlapping 95% CIs around the $n^{3/4}$ floor (`Arm B` fastest at 24-bit Dickson: `66.75M` unit-inv / `67.13M` Fermat ops = `6.73x` vs 0-LP; `Arm D` fastest at 20b/22b Kummer and 21b Dickson), empirically confirming the **Oracle-Yield Conservation Law** $W = \Theta\!\left(\frac{n}{\sqrt{L}} \frac{C_{\text{oracle}}(m, B)}{B^{m - 3/2}}\right)$ `[pcc:unverified]`.
- **Track 3 (Higher-Arity `RR-Padé-m` at $m \in \{4, 5\}$ & Log-Depth Remainder Resolution):** Establishes pole-deficit `RR-Padé-m` with exact boundary stripping $R_0 = v_0 \widetilde{R}_0$, reducing $m = 4$ ($S_5$) at $B = 6$ from `4` vars (`d_max_pair = 32`, `8,232` cols, `11.22B` ops) to `3` vars (`ord_deg = (2,2,2,1)`, `d_reg = 3`, `12` cols, **`599` SAT / `1,296` UNSAT ops = `18,733,760x` / `1,228,829x` same-curve speedup**), scaling to $m = 4, B = 16$ and $m = 5$ ($S_6$, `20,386` ops at $B = 8$), and verifying `2/2` cold $m = 4$ `[x]G == Q` solves `[pcc:unverified]`. Probing 4 structured factor-base families and coupled quotient-ring towers establishes **Top-Form Regularity Invariance** ($d_{\text{reg}} = B - 3$ locked across `SmallX`, `Kummer_Coset`, `Dickson_T2`, and `Composite_Padé`) and **Quotient-Tower Degree–Variable Macaulay Duality** (lifting $k = 2, 3, 4$ tower steps drops $d_{\text{reg}}$ from `3, 5, 13` at direct $B = 6, 8, 16$ to `3, 4, 4`, but $\Theta(m \log B)$ auxiliary variables inflate Macaulay width from `173` to `43,909` columns) `[pcc:unverified]`.

---

## 2. Formal Algebraic Identities (`RrPadePureIc.lean`)

File `research/rr_pade_pure_ic_20261213/lean/RrPadePureIc.lean` compiles natively under `leanprover/lean4:v4.35.0-rc4` (`Lean.Grind` commutative-ring/field classes with zero `Pi` typeclass instance shadowing), is registered in `tools/lean/registered-mathlib-sources-20261117.json`, and passes `tools/lean/AuditHeckeAxioms.lean` (`audited 13 theorems; 0 failing, 0 trusted`, zero `sorry`, using only `propext`, `Classical.choice`, `Quot.sound`) `[pcc:unverified]`:

| Group | Checked Lean 4 Theorems (`RrPadePureIc.*`) | Exact Formalized Scope |
| :--- | :--- | :--- |
| Zero-parasitic norm & boundary stripping (`3` thms) | `elliptic_pade_norm_zero_parasitic`, `elliptic_pade_determinant_norm_annihilation`, `chart_boundary_power_stripping` | Over any commutative ring / field, $A_0(\xi) V(\xi) - B_0(\xi) U(\xi) = 0$ with finite-chart $V(\xi) \ne 0$ and $U(\xi)^2 = f(\xi) V(\xi)^2$ forces $A_0(\xi)^2 - f(\xi) B_0(\xi)^2 = 0$; stripping chart-boundary powers $u^k \cdot g = 0 \iff g = 0$ ($u \ne 0$) preserves all finite-chart roots `[pcc:unverified]`. |
| $m = 2$ `RR-Padé-4B` (`5` thms) | `m2_shifted_secant_norm_factorization`, `m2_horner_step_mod_shifted_norm`, `m2_same_sign_branch_iff`, `m2_four_branch_mixed_sign_eliminant_identities`, `m2_tangent_double_discriminant_iff` | Exact ring factorization of $-z \widetilde{N}_\lambda(z)$, Horner step invariance, same-sign $(++, --)$ linear collapse, mixed-sign $(+-, -+)$ Vieta eliminants $(M_1, M_0)$, and degree-4 tangent-double $[\pm 2]P_i = R$ discriminant $c_1^2 - 4 c_0 = 0$ `[pcc:unverified]`. |
| $m = 3$ `RR-Padé-S4` (`3` thms) | `m3_shifted_parabola_norm_factorization`, `m3_weighted_step_degree_invariance`, `m3_weighted_remainder_degree_bounds` | Ring factorization of $z \widetilde{N}_{s,u}(z)$ and `Nat` exponent-weight inequalities proving step weight preservation and remainder bounds $\operatorname{wt}_{(2,1)}(R_2, R_1, R_0) \le (B-3, B-1, B-2)$, $\deg_s \le \lfloor(B-1)/2\rfloor$ `[pcc:unverified]`. |
| `EQ-SBM` radicality (`2` thms) | `eq_sbm_etale_nilpotent_zero`, `eq_sbm_etale_square_radical` | Pointwise product-of-fields ($\iota \to F$) nilpotent-freeness `piSq (piMul q x) = piZero -> piMul q x = piZero` and unconditional square radicality `piSq f = piMul q y <-> f = piMul q z` `[pcc:unverified]`. |

---

## 3. Track 1 Empirical Results (`suite/src/cryptanalysis/rr_pade_ic/`, `track1_results.json`)

### 3.1 `m = 2` `RR-Padé-4B` vs Dense 3-Var F4, Same-Base `qq-horner` & True Split $B_0 = 1$ ($E/\mathbb{F}_{8209}: y^2 = x^3 + 17x + 7$, $n = 8263$, $j = 4404$)

Every row tests `4` planted SAT targets (`++`, `+-`, `-+`, and tangent double `[2]P_0`) plus deterministic walk targets (`100%` witness parity across all solvers; `180/180` exhaustive parity on $p \in \{131, 257, 1031\}$) `[pcc:unverified]`:

| $B$ | $(\deg A_0, \deg B_0)$ | Witnesses | `RR-Padé-4B` Mean Fermat Ops | `Ops / B^2` | Dense 3-Var `f4_fp` | Same-Base `qq-horner` ($B_0=1$) | True Split $B_0=1$ `qq` (Setup Rej.) | `RR-Padé-4B` vs F4 / Same-Base `qq` |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| `6` | `(3, 1)` | `4` | **`1,195.1`** | `33.20` | `14,449.9` | `2,227.9` | `739.0` (`1` rej.) | **`12.09x` / `1.86x`** `[pcc:unverified]` |
| `8` | `(4, 2)` | `4` | **`1,851.8`** | `28.93` | `28,060.4` | `4,487.8` | `1,340.0` (`0` rej.) | **`15.15x` / `2.42x`** `[pcc:unverified]` |
| `12` | `(6, 4)` | `4` | **`3,854.9`** | `26.77` | — | `11,216.7` | *unreachable* | **`2.91x` vs `qq`** `[pcc:unverified]` |
| `16` | `(8, 6)` | `4` | **`6,852.1`** | `26.77` | — | `20,520.2` | *unreachable* | **`2.99x` vs `qq`** `[pcc:unverified]` |
| `24` | `(12, 10)` | `7` | **`15,792.2`** | `27.42` | — | `48,645.4` | *unreachable* | **`3.08x` vs `qq`** `[pcc:unverified]` |
| `32` | `(16, 14)` | `10` | **`27,310.2`** | `26.67` | — | `87,340.0` | *unreachable* | **`3.20x` vs `qq`** `[pcc:unverified]` |

**Honest Trade-Off Note:** At small $B \in \{6, 8\}$ where a true split polynomial graph $y = h(x)$ ($B_0 = 1$, $\deg h = B/2$) can still be found by trial search, its trivial denominator ($\deg B_0 = 0$) makes per-target `qq-horner` evaluation `1.38x–1.62x` cheaper than `RR-Padé-4B` (`1,340.0` vs `1,851.8` at $B = 8$); `RR-Padé-4B` eliminates the $1/(2d)!$ split-graph setup barrier (`0` rejections at every $B$) and scales flatly as `~26.7 B^2` across $B = 12..32+$ where split $B_0 = 1$ graphs do not exist `[pcc:unverified]`.

### 3.2A Matched `s4_shared_grid_20261212` Multiset Gröbner Basis Panel (`p = 23, t = 0` & `p = 1009` UNSAT)

All four solvers run on the **exact same `(p, E, D, t)` inputs** and produce/certify the reduced grevlex basis of $(Q_t) + I_{\text{grid}}(D)$ (matching all `5` committed `s4_rank_profile_20261212` basis snapshots byte-for-byte) `[pcc:unverified]`:

| Fixture | Orbits $N$ | Hits $s$ | **`EQ-SBM` Fermat Ops** | `s4_shared_grid` Closure | Multiset F4 | Ordered $S_4$ F4 | `EQ-SBM` vs Closure / Multiset F4 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `p23-t0-w5` | `35` | `7` | **`1,118`** | `74,658` | `400,729` | `4,400,120` | **`66.8x` / `358.4x`** `[pcc:unverified]` |
| `p23-t0-w6` | `56` | `11` | **`2,362`** | `254,863` | `1,525,993` | `24,630,813` | **`107.9x` / `646.1x`** `[pcc:unverified]` |
| `p23-t0-w7` | `84` | `16` | **`5,094`** | `695,674` | `4,231,004` | `103,781,516` | **`136.6x` / `830.6x`** `[pcc:unverified]` |
| `p23-t0-w8` | `120` | `24` | **`14,855`** | `1,694,786` | `21,312,329` | `434,327,288` | **`114.1x` / `1,434.7x`** `[pcc:unverified]` |
| `p23-t0-w10` | `220` | `45` | **`86,453`** | `7,218,612` | `154,397,114` | `4,444,238,276` | **`83.5x` / `1,785.9x`** `[pcc:unverified]` |
| `p23-t0-w12` | `364` | `75` | **`335,573`** | `23,196,529` | `698,705,706` | `16,739,714,158` | **`69.1x` / `2,082.1x`** `[pcc:unverified]` |
| `p23-t0-w14` | `560` | `124` | **`1,471,341`** | `61,822,688` | `1,857,115,916` | `46,503,749,722` | **`42.0x` / `1,262.2x`** `[pcc:unverified]` |
| `p1009-t123-w7` (UNSAT) | `84` | `0` | **`1,465`** | `814,376` | `582,967` | — | **`555.9x` / `397.9x`** `[pcc:unverified]` |

### 3.2B Matched Same-Curve `m = 3` Scaling on $E/\mathbb{F}_{8209}$ (`RR-Padé-S4` vs Same-Curve `EQ-SBM`)

Evaluated on the **exact same `E/F_8209` factor base and exact same UNSAT ($s = 0$) and planted SAT ($s = 1$) targets** (see Table 5.1 for same-curve `RR-Padé-3` vs `Ordered S_4 F4` on `E/F_7681`: **`4,401x / 10,438x`** at $B = 6$ and **`4,984x / 15,552x`** at $B = 8$) `[pcc:unverified]`:

| $B$ | $\operatorname{wt}_{(2,1)}(R_2, R_1, R_0)$ | $\deg_s$ | Bézout $D_E$ | `RR-Padé-S4` Ops (UNSAT / SAT) | `RR-Padé-S4` `Ops / B^3` | Same-Curve `EQ-SBM` Ops (UNSAT / SAT, $s \le 1$) |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `6` | `(3, 5, 4)` | `2` | `7` | **`934` / `1,794`** | `4.32` | `1,025` / `1,089` `[pcc:unverified]` |
| `8` | `(5, 7, 6)` | `3` | `17` | `4,978` / `6,163` | `9.72` | **`2,014` / `2,027`** `[pcc:unverified]` |
| `10` | `(7, 9, 8)` | `4` | `31` | `15,987` / `16,946` | `15.99` | **`3,487` / `3,500`** `[pcc:unverified]` |
| `12` | `(9, 11, 10)` | `5` | `49` | `38,320` / `39,366` | `22.18` | **`5,540` / `5,553`** `[pcc:unverified]` |
| `14` | `(11, 13, 12)` | `6` | `71` | `80,023` / `81,181` | `29.16` | **`8,269` / `8,282`** `[pcc:unverified]` |
| `16` | `(13, 15, 14)` | `7` | `97` | `161,287` / `162,507` | `39.38` | **`11,770` / `11,783`** `[pcc:unverified]` |
| `20` | `(17, 19, 18)` | `9` | `161` | `444,857` / `446,446` | `55.61` | **`21,472` / `21,485`** `[pcc:unverified]` |

**Honest Same-Curve Crossover Finding:** On large-prime point decomposition ($p \gg B^3$) where $s \in \{0, 1\}$, `EQ-SBM`'s hoisted $\Theta(N + s^3)$ multiset streaming scan (`~2.7 B^3` ops) beats `RR-Padé-S4`'s subproduct-tree resultant (`~16–55 B^3` ops) for $B \in [8, 20]$, whereas `RR-Padé-S4` is pure algebraic polynomial elimination ($\tilde{O}(B^3)$ independent of $s$, winning when $s$ is large or in symbolic quotient extensions where point enumeration over $\Sigma_3(D)$ is unavailable) `[pcc:unverified]`. All `4` cold Track-1 Pure-IC solves (`RR-Padé-4B` at $p = 1031, 2017, 8209$ and `RR-Padé-S4` at $p = 1031, B = 8$) verified `[x]G == Q` via Sparse Krylov Wiedemann + the free Abel–Jacobi row `[pcc:unverified]`.

---

## 4. Track 2 Empirical Results: $O(1)$-RAM Algebraic-Tower LP Percolation (`rr_pade_percolation_ic.rs`, `track2_percolation_results.json`)

Across 8 strictly ordinary curves spanning `12..24` bits ($p = 3,889 \dots 16,496,639$, `4,212.5x` subgroup span, $|\mathcal{B} \cup \mathcal{L}|/\sqrt{n} \le 0.448 < 0.48$) plus a 16-bit general-prime projective 7-step Vélu 2-isogeny chain ablation ($p = 65,497$), all `36/36` scalar-blind cold Pure-IC runs verified `[x_rec]G == Q` `[pcc:unverified]`. Because `DicksonTorusCoset` (`14, 18, 21, 24` bits) costs ~2x more ops/eval than `KummerCoset` (`12, 16, 20, 22` bits), homogeneous per-tower Fermat-op OLS slopes are reported alongside pooled 8-point fits and homogeneous `u64`-word (`8`-byte) memory counts (`active_u64_words = tower_words + 4*L1 + 8*peak_lp`, charging `8` `u64` words per stored hash+DSU LP vertex) `[pcc:unverified]`:

| Pure-IC Arm (`36/36` `[x]G == Q`) | Kummer-Only Fermat Slope ($\pm$ CI) | Dickson-Only Fermat Slope ($\pm$ CI) | Pooled 8-Pt Slope ($\pm$ CI) | EC Probe Slope ($R^2$) | 24-Bit Dickson Cold Ops (Unit-Inv / Fermat) | 24-Bit LP Comp. (`L / peak_lp`) & `u64`-Word Cut (`vs 12L` / `vs 4L+8*lp`) |
| :--- | :---: | :---: | :---: | :---: | ---: | :---: |
| **Arm A (`Baseline_S3_0LP`)** | `0.9711` ($\pm 0.239$) | `1.0074` ($\pm 0.369$) | `1.0279` ($\pm 0.085$) | `0.8060` (`0.986`) | `449.48M` / `454.41M` | `1.00x` (`1.00x` / `1.00x`) `[pcc:unverified]` |
| **Arm B (`S3_Tower1LP_GainGraph`)** | `0.7297` ($\pm 0.220$) | **`0.7964`** ($\pm 0.177$) | `0.8288` ($\pm 0.105$) | `0.6286` (`0.997`) | **`66.75M` / `67.13M` (`6.73x`)** | **`4.66x`** (**`6.98x` / `3.33x`**, `2,691` words) `[pcc:unverified]` |
| **Arm C (`RRPade_Parabola_m3_TowerLP`)** | `0.6643` ($\pm 0.141$) | `0.8351` ($\pm 0.257$) | `0.8025` ($\pm 0.128$) | **`0.3772`** (`0.965`) | `107.38M` / `107.99M` (`12.72M` vs `15.34M` at 22b) | `3.61x` (`5.41x` / `2.80x`, `3,475` words) `[pcc:unverified]` |
| **Arm D (`Hybrid_S3_2LP_TowerPredicate`)** | **`0.6595`** ($\pm 0.180$) | `0.8066` ($\pm 0.129$) | **`0.7909`** ($\pm 0.107$) | `0.6517` (`0.991`) | `71.97M` / `72.36M` (`11.46M` vs `15.34M` at 22b) | `4.34x` (`6.38x` / `3.11x`, `2,947` words) `[pcc:unverified]` |

**Honest Evaluation of Track 2 Findings:**
1. **Homogeneous `u64`-Word Memory Collapse:** Storing only `3` (`Kummer`/`Dickson`) or `15` (`Velu-2^7`) Montgomery field constants plus `8` `u64` words per touched LP vertex drops peak LP vertex scaling from $|\mathcal{L}| \propto n^{0.5114}$ down to **`n^{0.3384\text{--}0.3967}`**, yielding `3.61x–4.66x` LP vertex compression at 24 bits (`6.98x` fewer `u64` words than preallocated `12*L` hash+DSU, and `3.33x` fewer `u64` words than `4*L` open-addressed hash + lazy `8*peak_lp` DSU in `Arm B`) `[pcc:unverified]`.
2. **Overlapping Percolation Exponents & Rung-by-Rung Winner Split:** Within homogeneous `Kummer` and `Dickson` sub-ladders, `Arm B`, `Arm C`, and `Arm D` all cluster around the $n^{3/4}$ birthday-percolation regime with overlapping 95% CIs: **1-LP `Arm B` wins the 24-bit Dickson rung (`66.75M` vs `71.97M` `Arm D` and `107.38M` `Arm C`)**, whereas **`Arm D` wins at 14b, 18b, 20b, 21b, and 22b (`11.46M` vs `15.34M` at 22b Kummer)** and **`Arm C` wins on `Velu16` (`1.18M` vs `1.24M`) while collapsing 24-bit EC probes by `13.33x` (`2,029` vs `27,040`, probe slope `0.3772 < 0.5`)** `[pcc:unverified]`. Because pairwise divided-difference scanning in `Arm C` costs $C_{\text{oracle}}(3, B) = \Theta(B^2 \log L)$, $W = \Theta\!\left(\frac{n}{\sqrt{L}} \frac{C_{\text{oracle}}(m, B)}{B^{m - 3/2}}\right)$ yields $B^2 / B^{3/2} = \sqrt{B}$, matching `Arm B`'s $B^1 / B^{1/2} = \sqrt{B}$ in total field ops `[pcc:unverified]`.

---

## 5. Track 3 Empirical Results: General `RR-Padé-m` ($m \ge 4$) & Log-Depth Remainder Duality (`rr_pade_logdepth_probe.rs`, `track3_logdepth_results.json`)

### 5.1 Same-Curve Pole-Deficit `RR-Padé-m` ($m = 3, 4, 5$) vs Ordered Semaev F4 ($E/\mathbb{F}_{7681}: y^2 = x^3 + x + 6$, $n = 7723$, $j = 133$)

In the pole-order-$(m+1)$ chart $v_0 y = -y_R v_0 + \sum_{j=1}^{m-2} v_j z^j + z^m$, exact boundary stripping $R_0 = v_0 \widetilde{R}_0$ yields $m$ zero-parasitic equations in $m - 1$ variables of ordinary degrees $(B-m, \dots, B-m, B-m-1)$ `[pcc:unverified]`. Note that for Ordered $S_{m+1}$ F4, `d_max_pair` denotes the measured affine F4 peak pair degree (`32` at $m = 4, B = 6$), whereas $d_{\text{Mac}} = (m - 1) B + 5$ (`23..53` at $m = 4$) is the homogeneous Macaulay index lower bound `[pcc:unverified]`:

| Arity $m$ | $B$ | `RR-Padé-m` Vars / Ord. Degs | `RR-Padé-m` $d_{\text{reg}}$ / Cols (UNSAT / SAT) | `RR-Padé-m` F4 Ops (UNSAT / SAT) | Ordered $S_{m+1}$ Vars / Meas. $d_{\max}$ (Homog. LB) / Cols | Ordered $S_{m+1}$ F4 Ops (UNSAT / SAT) | Same-Curve Speedup vs Ordered F4 |
| :---: | ---: | :---: | :---: | ---: | :---: | ---: | ---: |
| `3` ($S_4$) | `6` | `2` / `(3,3,2)` | `3` / `9, 16` | `1,086` / `2,065` | `3` / `14` (`14`) / `284, 693` | `4.78M` / `21.55M` | **`4,401x` / `10,438x`** `[pcc:unverified]` |
| `3` ($S_4$) | `8` | `2` / `(5,5,4)` | `5` / `18, 30` | `2,348` / `3,593` | `3` / `16` (`18`) / `504, 1,698` | `11.70M` / `55.88M` | **`4,984x` / `15,552x`** `[pcc:unverified]` |
| **`4` ($S_5$)** | **`6`** | **`3` / `(2,2,2,1)`** | **`3` / `12, 12`** | **`1,296` / `599`** | **`4` / `32` (`23`) / `6,561, 8,232`** | **`1.593B` / `11.222B`** | **`1,228,829x` / `18,733,760x`** `[pcc:unverified]` |
| **`4` ($S_5$)** | **`8`** | **`3` / `(4,4,4,3)`** | **`5` / `38, 65`** | **`13,879` / `23,658`** | `4` / OOM (`29`) / OOM | — | — `[pcc:unverified]` |
| **`4` ($S_5$)** | **`10`** | **`3` / `(6,6,6,5)`** | **`7` / `67, 198`** | **`125,843` / `210,981`** | `4` / OOM (`35`) / OOM | — | — `[pcc:unverified]` |
| **`4` ($S_5$)** | **`12`** | **`3` / `(8,8,8,7)`** | **`9` / `119, 425`** | **`646,706` / `1,214,574`** | `4` / OOM (`41`) / OOM | — | — `[pcc:unverified]` |
| **`4` ($S_5$)** | **`16`** | **`3` / `(12,12,12,11)`** | **`13` / `360, 1,620`** | **`16.48M` / `31.36M`** | `4` / OOM (`53`) / OOM | — | — `[pcc:unverified]` |
| **`5` ($S_6$)** | **`8`** | **`4` / `(3,3,3,3,2)`** | **`4` / `87`** | **`20,386`** | `5` / OOM (`> 37`) / OOM | — | — `[pcc:unverified]` |

Two end-to-end scalar-blind cold $m = 4$ Pure-IC ECDLP runs (`E/\mathbb{F}_{1031}, n = 1061, j = 847, B = 10 \to x = 719`; `E/\mathbb{F}_{2017}, n = 2027, j = 1400, B = 14`, needing `13` random trials for `17` relations $\to x = 1387$) verified `[x]G == Q` with `0` false positives `[pcc:unverified]`.

### 5.2 Resolution of the Log-Depth Rational Padé Remainder Conjecture (`2` Obstruction / Duality Laws)

1. **Top-Form Regularity Invariance & Chebotarev Wall:** Sweeping `SmallX_Principal`, `Kummer_Coset_Principal`, `Dickson_T2_Principal`, and `Composite_Polynomial_Pade` across $B \in \{6, 8, 10, 12, 16\}$ and $m \in \{3, 4\}$ (`32` cells in `track3_logdepth_results.json`) proves that $A_0(x)^2 - (x^3 + ax + b) B_0(x)^2 = c \prod_{i=1}^B (x - x_i)$ unconditionally locks $\deg A_0 = B/2$ for even $B$, making the top homogeneous ideal — and hence $d_{\text{reg}} = B - 3$ and UNSAT Macaulay widths (`12, 38, 67, 119, 360` cols at $m = 4$) — **invariant across all four structured abscissa families** `[pcc:unverified]`. Random composite Padé pairs $(A_0, B_0) = (\hat{A}(g(x)), \hat{B}(g(x)))$ split on $E(\mathbb{F}_p)$ at the Chebotarev rate $1/B!$ (`3/2,500` at $B = 6$, `1/60,000` at $B = 8$, `0/4,000` for $B \ge 10$) `[pcc:unverified]`.
2. **Coupled Quotient-Tower Degree–Variable Macaulay Duality:** Lifting $k \in \{2, 3, 4\}$ Dickson/composite tower steps (`fiber_deg = 4, 8, 16`) into $\mathbb{F}_p[w][z]/(\widetilde{N}_w(z))$ reduces every input equation to degree `2` and **collapses F4 regularity from $d_{\text{reg}} = B - 3$ (`3, 5, 13` for direct bases $B = 6, 8, 16$) down to $O(m \log B)$ (`3, 4, 4` at $m = 3$)**, confirming the degree half of the log-depth hypothesis `[pcc:unverified]`. However, introducing $m$ quotient-ring trace/norm witness variables per tower level expands the variable count to $\Theta(m \log B)$ (`7, 12, 17` variables vs `2` direct variables at $m = 3$), inflating Macaulay matrix width from `173` cols (`190,131` ops at $B = 16$) to `43,909` cols (`57.71B` ops at $k = 4$) `[pcc:unverified]`. Direct few-variable `RR-Padé-m` elimination (`m - 1` variables) therefore strictly dominates many-variable F4 quotient-tower lifting `[pcc:unverified]`.

---

## 6. Reproducibility Commands

```bash
cargo test --release --manifest-path suite/Cargo.toml --lib cryptanalysis::rr_pade
python3 -m unittest tools/lean/test_registered_mathlib_sources.py tools/lean/test_formal_projects.py tools/lean/test_current_corpus_gate.py
python3 experiments/plane-quartic-picard-transfer/check_fixture_custody.py --self-test
python3 tools/pcc/pcc.py lint-prose research/rr_pade_pure_ic_20261213/REPORT.md
```
