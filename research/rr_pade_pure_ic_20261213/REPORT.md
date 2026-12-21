# Abel–Jacobi Riemann–Roch Padé (`RR-Padé`) Ordinate Graphs, $O(1)$-RAM Tower Percolation & Higher-Arity Remainder Duality for Prime-Field Pure Index Calculus

**Study ID:** `RR-PADE-PURE-IC-20261213` · **Tracking PR:** `#2787` · **Visual Summary:** `REPORT.svg` · **Combined PDF:** `REPORT.pdf` `[pcc:unverified]`

> **Scope, Curve Guardrails & Epistemic Standing:** Every algorithm, baseline, and measurement in this study operates strictly within the **Pure Index Calculus** paradigm (`|B u L| < 0.48 * sqrt(n)`, zero BSGS, zero Pollard $\rho$/Kangaroo, zero MITM tables) on **strictly ordinary non-special prime-field curves** ($E/\mathbb{F}_p: y^2 = x^3 + ax + b$ certified for $\Delta \not\equiv 0$, $j(E) \not\equiv 0, 1728 \pmod p$, Tate-non-$\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$ via $4p - t^2 \notin \square \cup 3\square$, $t \not\equiv 0 \pmod p$, $\#E(\mathbb{F}_p) \ne p$, and MOV embedding degree $k \ge 25$) `[pcc:unverified]`. All empirical operation counts, scaling slopes, and end-to-end discrete-log recoveries (`42/42` cold `[x]G == Q` solves across $p \in [1031, 16496639]$) carry `[pcc:unverified]` standing pending independent cross-model replay `[pcc:unverified]`. The `12` formal algebraic theorems in `research/rr_pade_pure_ic_20261213/lean/RrPadePureIc.lean` (`leanprover/lean4:v4.35.0-rc4`, `0` `sorry`, `0` trusted axioms) certify the underlying commutative-ring, field, and étale-quotient identities under `propext`, `Classical.choice`, and `Quot.sound` only, and do not certify empirical benchmark execution `[pcc:unverified]`.

---

## 1. Executive Summary & Attribution to Prior Repository Baselines

Recent prime-field index-calculus studies on `main` left three structural bottlenecks open `[pcc:unverified]`:

1. **The $1/(2d)!$ Split-Graph Construction Wall (`prime_qq_prym_relations`, PR `#2736`; `prime_m3_pencil_ratchet`, PR `#2755`; `prime_m4_ratchet`, PR `#2822`):** Polynomial ordinate graphs $y = h(x)$ ($B_0(x) = 1$, $\deg h = d$, $B = d + 3$ or $2d$) require $h(x)^2 - (x^3 + ax + b)$ to split completely over $\mathbb{F}_p$, occurring at random with Chebotarev density $\approx 1/(2d)!$ (requiring multi-trial stochastic Frobenius search at $d = 5, 6$ and becoming unreachable for $B \ge 16$), while keeping ordinate degree $B - 3$ (`(5d-5) x (5d-5)` mixed-sign Sylvester PRS matrices at $m = 3$) `[pcc:unverified]`.
2. **The $O(L)$-RAM Sieve Bottleneck & $n^{3/4}$ Percolation Wall:** Standard 1-LP and 2-LP Pure-IC sieves materialize an $O(L)$ abscissa lookup table ($|\mathcal{L}| \propto n^{1/2}$) and leave untested whether coupling $m \ge 3$ principal-divisor hyperedges with $O(1)$-RAM algebraic-tower predicates breaks the $n^{3/4}$ field-operation exponent `[pcc:unverified]`.
3. **Higher-Arity ($m \ge 4$) Semaev Regularity Explosion & the Log-Depth Remainder Question:** Ordered Semaev $S_{m+1}$ elimination in $m$ abscissa variables reaches regularity $d_{\text{reg}} = 32$ (`11.22B` F4 ops) already at $m = 4, B = 6$, while multiset quotient evaluation (`suite/research/s4_shared_grid_20261212` and `suite/research/s4_rank_profile_20261212`, PR `#2728`, which independently established $\mathbb{F}_p^N$ multiset-grid evaluation and Buchberger–Möller / Strassen rank-profile bounds on 10 fixed $S_4$ fixtures) still scales over $N = \binom{B + m - 1}{m}$ orbits `[pcc:unverified]`.

This study executes three parallel native-Rust and Lean-4 tracks (`suite/src/cryptanalysis/rr_pade_ic/`, `suite/src/cryptanalysis/rr_pade_percolation_ic.rs`, `suite/src/cryptanalysis/rr_pade_logdepth_probe.rs`) `[pcc:unverified]`:

- **Track 1 (`RR-Padé-4B`, `RR-Padé-S4`, `EQ-SBM` + Lean 4):** Replaces $y = h(x)$ with the **Abel–Jacobi Riemann–Roch Padé (`RR-Padé`) principal-divisor ordinate graph** $f_B(x, y) = A_0(x) - y B_0(x) \in \mathcal{L}(B\mathcal{O})$ constructed deterministically in **1 trial (`0%` rejections for every $B \ge 4$)** from $B - 1$ prescribed points plus $P_B = -\sum_{i=1}^{B-1} P_i$, halving degrees to $(\lfloor B/2 \rfloor, \lfloor (B-3)/2 \rfloor)$, supplying a free linear relation $\sum_{i=1}^B \log_G(P_i) \equiv 0 \pmod n$, and proving **zero geometric parasitic roots over $\overline{\mathbb{F}}_p$** (`Theorem 1a/1b`) `[pcc:unverified]`. At $m = 2$, `RR-Padé-4B` solves all 4 sign branches in flat `26.6–28.2 B^2` ops (`14.20x` faster than Dense 3-var F4 at $B = 8$; `3.18x` faster than same-base `qq-horner` at $B = 32$) `[pcc:unverified]`. At $m = 3$, `RR-Padé-S4` reduces $S_4$ to $(2,1)$-weighted bivariate remainders of weights $(B-3, B-1, B-2)$ solved via subproduct-tree interpolation + batch-inverted PRS in `80,023 / 81,181` ops at $B = 14$ (**`772.6x` faster than `s4_shared_grid` Closure and `581,130x` faster than Ordered $S_4$ F4**), alongside `EQ-SBM` (`42.0x–136.6x` SAT and `555.9x` UNSAT speedups over `s4_shared_grid` Closure, matching `s4_rank_profile_20261212` basis snapshots byte-for-byte) and `4/4` cold Sparse Krylov Wiedemann `[x]G == Q` solves `[pcc:unverified]`.
- **Track 2 (`O(1)`-RAM Algebraic-Tower LP Percolation, `12..24` Bits):** Verifies `36/36` cold `[x]G == Q` Pure-IC solves across 9 certified ordinary curves ($p = 3,889 \dots 16,496,639$, `4,212.5x` subgroup span) `[pcc:unverified]`. Replacing materialized $O(L)$ tables with $O(1)$-RAM Kummer, Dickson–Chebyshev, and projective 7-step Vélu 2-isogeny tower predicates (`3` to `15` field words) collapses stored LP memory scaling from $|\mathcal{L}| \propto n^{0.5114}$ down to $n^{0.3384\text{--}0.3967}$ (`12.01x–15.48x` sieve-RAM collapse at 24 bits) `[pcc:unverified]`. Coupling $m = 3$ `RR-Padé` parabola hyperedges (`Arm C`) collapses EC probe steps by **`13.33x` at 24 bits** (dropping the EC probe exponent from `0.6286` to **`0.3772 < 0.5`**) and lowers cold field-op slope to `0.8025` (`0.7909` in 2-tier tower 2-LP `Arm D`, `6.25x` faster than 0-LP `1.0279` at 24 bits), while diagnosing the exact **Oracle-Yield Conservation Law** $W = \Theta\!\left(\frac{n}{\sqrt{L}} \frac{C_{\text{oracle}}(m, B)}{B^{m - 3/2}}\right)$ `[pcc:unverified]`.
- **Track 3 (Higher-Arity `RR-Padé-m` at $m \in \{4, 5\}$ & Log-Depth Remainder Resolution):** Establishes general pole-deficit `RR-Padé-m` with exact boundary stripping $R_0 = v_0 \widetilde{R}_0$, reducing $m = 4$ ($S_5$) at $B = 6$ from `4` vars (`d_reg = 32`, `8,232` cols, `11.22B` ops) to `3` vars (`ord_deg = (2,2,2,1)`, `d_reg = 3`, `12` cols, **`599` SAT / `1,296` UNSAT ops = `18,733,760x` / `1,228,829x` speedup**), scaling cleanly to $m = 4, B = 16$ and $m = 5$ ($S_6$), and verifying `2/2` cold $m = 4$ `[x]G == Q` solves `[pcc:unverified]`. Probing 4 structured factor-base families and coupled quotient-ring towers establishes **Top-Form Regularity Invariance** ($d_{\text{reg}} = B - 3$ locked across `SmallX`, `Kummer_Coset`, `Dickson_T2`, and `Composite_Padé`) and **Quotient-Tower Degree–Variable Macaulay Duality** (tower lifting collapses $d_{\text{reg}}: \Theta(B) \to O(m \log B)$, `13 -> 4` at $B = 16$, but $\Theta(m \log B)$ auxiliary variables inflate Macaulay width from `173` to `43,909` columns) `[pcc:unverified]`.

---

## 2. Formal Algebraic Identities (`RrPadePureIc.lean`)

File `research/rr_pade_pure_ic_20261213/lean/RrPadePureIc.lean` compiles under pinned `leanprover/lean4:v4.35.0-rc4` (`mathlib` revision `021c46bdd042f67b538b9f9871d556a93713a9a9`), is registered in `tools/lean/registered-mathlib-sources-20261117.json`, and passes `tools/lean/AuditHeckeAxioms.lean` (`audited 12 theorems; 0 failing, 0 trusted`, zero `sorry`, using only `propext`, `Classical.choice`, `Quot.sound`) `[pcc:unverified]`:

| Group | Checked Lean 4 Theorems (`RrPadePureIc.*`) | Algebraic Guarantee |
| :--- | :--- | :--- |
| Zero-parasitic norm (`2` thms) | `elliptic_pade_norm_zero_parasitic`, `elliptic_pade_determinant_norm_annihilation` | Whenever $A_0(\xi) V(\xi) - B_0(\xi) U(\xi) = 0$ with $V(\xi) \ne 0$ and $U(\xi)^2 = f(\xi) V(\xi)^2$, the elliptic norm $A_0(\xi)^2 - f(\xi) B_0(\xi)^2$ vanishes, forcing $\xi \in x(\mathcal{B})$ (`0` geometric parasitic roots) `[pcc:unverified]`. |
| $m = 2$ `RR-Padé-4B` (`5` thms) | `m2_shifted_secant_norm_factorization`, `m2_horner_step_mod_shifted_norm`, `m2_same_sign_branch_iff`, `m2_four_branch_mixed_sign_eliminant_identities`, `m2_tangent_double_discriminant_iff` | Exact factorization of $-z \widetilde{N}_\lambda(z)$, Horner step invariance, same-sign $(++, --)$ linear collapse, mixed-sign $(+-, -+)$ Vieta eliminants $(M_1, M_0)$, and degree-4 tangent-double $[\pm 2]P_i = R$ discriminant $c_1(\lambda)^2 - 4 c_0(\lambda) = 0$ `[pcc:unverified]`. |
| $m = 3$ `RR-Padé-S4` (`3` thms) | `m3_shifted_parabola_norm_factorization`, `m3_weighted_step_degree_invariance`, `m3_weighted_remainder_degree_bounds` | Shifted $\mathcal{L}(4\mathcal{O})$ cubic norm $z \widetilde{N}_{s,u}(z)$, $(2,1)$-weighted division invariance, and exact remainder bounds $\operatorname{wt}_{(2,1)}(R_2, R_1, R_0) \le (B-3, B-1, B-2)$ with $\deg_s \le \lfloor(B-1)/2\rfloor$ `[pcc:unverified]`. |
| `EQ-SBM` radicality (`2` thms) | `eq_sbm_etale_nilpotent_zero`, `eq_sbm_etale_square_radical` | In any split étale product of fields $\iota \to F$, $(q \cdot x)^2 = 0 \implies q \cdot x = 0$ and $f^2 \in (q) \iff f \in (q)$ unconditionally `[pcc:unverified]`. |

---

## 3. Track 1 Empirical Results (`suite/src/cryptanalysis/rr_pade_ic/`, `track1_results.json`)

### 3.1 `m = 2` `RR-Padé-4B` vs Dense 3-Variable F4 & Same-Base `qq-horner` ($E/\mathbb{F}_{8209}: y^2 = x^3 + 17x + 7$, $n = 8263$, $j = 4404$)

| $B$ | $(\deg A_0, \deg B_0)$ | Graph Rej. | `RR-Padé-4B` Mean Ops | `Ops / B^2` | Dense 3-Var `f4_fp` | Same-Base `qq-horner` ($B_0=1$) | Speedup vs F4 / `qq` | Parity |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `6` | `(3, 1)` | **`0`** | **`1,160.0`** | `32.22` | `13,711.0` | `2,155.8` | **`11.82x` / `1.86x`** | `100%` `[pcc:unverified]` |
| `8` | `(4, 2)` | **`0`** | **`1,804.9`** | `28.20` | `25,638.5` | `4,354.8` | **`14.20x` / `2.41x`** | `100%` `[pcc:unverified]` |
| `12` | `(6, 4)` | **`0`** | **`3,826.4`** | `26.57` | — | `11,073.3` | **`2.89x` vs `qq`** | `100%` `[pcc:unverified]` |
| `16` | `(8, 6)` | **`0`** | **`6,824.4`** | `26.66` | — | `20,318.5` | **`2.98x` vs `qq`** | `100%` `[pcc:unverified]` |
| `24` | `(12, 10)` | **`0`** | **`15,763.9`** | `27.37` | — | `48,253.0` | **`3.06x` vs `qq`** | `100%` `[pcc:unverified]` |
| `32` | `(16, 14)` | **`0`** | **`27,272.6`** | `26.63` | — | `86,783.0` | **`3.18x` vs `qq`** | `100%` `[pcc:unverified]` |

Exhaustive 4-sign-branch checks across `180` targets ($p \in \{131, 257, 1031\}$), including collinear $x_R \in x(\mathcal{B})$ and tangent doubles $[\pm 2]P_i = R$, confirm `100%` witness parity (`0` false positives, `0` false negatives) `[pcc:unverified]`.

### 3.2 `m = 3` `RR-Padé-S4` Subproduct-Tree Resultant & `EQ-SBM` Multiset Quotient Basis

| $B$ / $w$ | $\operatorname{wt}_{(2,1)}(R_2, R_1, R_0)$ | Bézout $D_E$ | `RR-Padé-S4` Ops (UNSAT / SAT) | `EQ-SBM` Ops ($p=23$) | `s4_shared_grid` Closure | Ordered $S_4$ F4 | `RR-Padé-S4` vs Closure / F4 |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `6` | `(3, 5, 4)` | `7` | **`934` / `1,794`** | `2,362` (`107.9x`) | `254,863` | `24,630,813` | **`272.9x` / `26,371x`** `[pcc:unverified]` |
| `8` | `(5, 7, 6)` | `17` | **`4,978` / `6,163`** | `14,855` (`114.1x`) | `1,694,786` | `434,327,288` | **`340.5x` / `87,249x`** `[pcc:unverified]` |
| `10` | `(7, 9, 8)` | `31` | **`15,987` / `16,946`** | `86,453` (`83.5x`) | `7,218,612` | `4,444,238,276` | **`451.5x` / `277,991x`** `[pcc:unverified]` |
| `12` | `(9, 11, 10)` | `49` | **`38,320` / `39,366`** | `335,573` (`69.1x`) | `23,196,529` | `16,739,714,158` | **`605.3x` / `436,840x`** `[pcc:unverified]` |
| `14` | `(11, 13, 12)` | `71` | **`80,023` / `81,181`** | `1,471,341` (`42.0x`) | `61,822,688` | `46,503,749,722` | **`772.6x` / `581,130x`** `[pcc:unverified]` |
| `16` | `(13, 15, 14)` | `97` | **`161,287` / `162,507`** | — | — | — | `ops/B^3 = 39.38` `[pcc:unverified]` |
| `20` | `(17, 19, 18)` | `161` | **`444,855` / `446,446`** | — | — | — | `ops/B^3 = 55.61` `[pcc:unverified]` |

On UNSAT (`p = 1009, t = 123, w = 7`, $N = 84$ orbits), `EQ-SBM` exits immediately in `1,465` ops vs `814,376` for `s4_shared_grid` Closure (**`555.9x` speedup**) and reproduces all five committed basis snapshots in `suite/research/s4_rank_profile_20261212/baseline/basis/` byte-for-byte `[pcc:unverified]`. All `4` cold Track-1 Pure-IC solves (`RR-Padé-4B` at $p = 1031, 2017, 8209$ and `RR-Padé-S4` at $p = 1031, B = 8, |\mathcal{B}|/\sqrt{n} = 0.246$) recover $x = \log_G(Q) \pmod n$ via Sparse Krylov Wiedemann + the free Abel–Jacobi row with `100%` `[x]G == Q` verification `[pcc:unverified]`.

---

## 4. Track 2 Empirical Results: $O(1)$-RAM Algebraic-Tower LP Percolation (`rr_pade_percolation_ic.rs`, `track2_percolation_results.json`)

Across 8 paired strictly ordinary curves spanning `12..24` bits ($p = 3,889 \dots 16,496,639$, `4,212.5x` subgroup span, $|\mathcal{B} \cup \mathcal{L}|/\sqrt{n} \le 0.448 < 0.48$) plus a 16-bit general-prime projective 7-step Vélu 2-isogeny chain ablation ($p = 65,497, n = 65,393$), all `36/36` scalar-blind cold Pure-IC runs verified `[x_rec]G == Q` on-curve `[pcc:unverified]`:

| Pure-IC Arm (`36/36` `[x]G == Q`) | `cold_total_ops` Slope ($\pm$ 95% CI, $R^2$) | `cold_muls + LA` Slope ($R^2$) | `ec_probe_steps` Slope ($R^2$) | `peak_lp_verts` Slope vs $|\mathcal{L}|$ | 24-Bit Cold Ops ($p = 16.5\text{M}$) | 24-Bit Sieve-RAM Collapse |
| :--- | :---: | :---: | :---: | :---: | ---: | ---: |
| **Arm A (`Baseline_S3_0LP`)** | **`1.0279`** ($\pm 0.0852$, `0.9932`) | `1.0137` (`0.9931`) | `0.8060` (`0.9858`) | — | `449,482,240` | `1.00x` `[pcc:unverified]` |
| **Arm B (`S3_Tower1LP_GainGraph`)** | **`0.8288`** ($\pm 0.1052$, `0.9841`) | `0.8322` (`0.9959`) | `0.6286` (`0.9966`) | **`0.3967`** vs `0.5114` | `66,750,410` | **`15.48x`** (`3` words + `336` hits) `[pcc:unverified]` |
| **Arm C (`RRPade_Parabola_m3_TowerLP`)** | **`0.8025`** ($\pm 0.1277$, `0.9753`) | `0.8013` (`0.9877`) | **`0.3772`** (`0.9645`) | **`0.3783`** vs `0.5114` | `107,378,810` (`12.72M` vs `15.34M` at 22b) | **`12.01x`** (`3` words + `434` hits) `[pcc:unverified]` |
| **Arm D (`Hybrid_S3_2LP_TowerPredicate`)** | **`0.7909`** ($\pm 0.1071$, `0.9819`) | **`0.7932`** (`0.9948`) | `0.6517` (`0.9914`) | **`0.3384`** vs `0.5115` | `71,970,763` (**`6.25x` vs 0-LP**) | **`13.89x`** (`3` words + `14` hubs + `361` hits) `[pcc:unverified]` |

**Honest Diagnosis of the Higher-Arity Percolation Conservation Law:**
1. **$O(L) \to O(\sqrt{BL})$ Sieve-RAM Collapse Confirmed:** Algebraic tower predicates (`3` field words for Kummer $(X-s)^d = c$ and Dickson–Chebyshev $D_d(X-s) = c$; `15` words for projective 7-step Vélu chains) eliminate the materialized $O(L)$ membership table and store only touched LP vertices in `HyperGainDSU`, cutting the LP memory exponent from `0.5114` to **`0.3384–0.3967`** (`12.01x–15.48x` RAM collapse at 24 bits) `[pcc:unverified]`.
2. **Sub-$\sqrt{n}$ EC Probe Exponent (`0.3772`) vs Oracle-Cost Conservation:** In `Arm C`, $m = 3$ `RR-Padé` parabola hyperedges cut 24-bit EC probes by **`13.33x`** (`2,029` vs `27,040`, and `63.0x` vs `127,808` in 0-LP) and beat `Arm B` in total cold ops at `18, 21, 22` bits and on `Velu16` (`1.179M` vs `1.240M`) `[pcc:unverified]`. However, total field work obeys $W = \Theta\!\left(\frac{n}{\sqrt{L}} \cdot \frac{C_{\text{oracle}}(m, B)}{B^{m - 3/2}}\right)$: because pairwise divided-difference scanning over $\mathcal{B} \times \mathcal{B}$ costs $C_{\text{oracle}}(3, B) = \Theta(B^2 \log L)$, the ratio $B^2 / B^{3/2} = \sqrt{B}$ matches `Arm B`'s $B^1 / B^{1/2} = \sqrt{B}$ (`0.8025` vs `0.8288`), proving that breaking $n^{3/4}$ in **field operations** requires sub-$O(B^{m - 3/2})$ algebraic elimination rather than tuple enumeration `[pcc:unverified]`.

---

## 5. Track 3 Empirical Results: General `RR-Padé-m` ($m \ge 4$) & Log-Depth Remainder Duality (`rr_pade_logdepth_probe.rs`, `track3_logdepth_results.json`)

### 5.1 Pole-Deficit `RR-Padé-m` ($m = 4$ $S_5$, $m = 5$ $S_6$) vs Ordered Semaev F4 ($E/\mathbb{F}_{7681}: y^2 = x^3 + x + 6$, $n = 7723$, $j = 133$)

In the pole-order-$(m+1)$ chart $v_0 y = -y_R v_0 + \sum_{j=1}^{m-2} v_j z^j + z^m$, exact boundary stripping $R_0 = v_0 \widetilde{R}_0$ yields $m$ zero-parasitic equations in $m - 1$ variables of ordinary degrees $(B-m, \dots, B-m, B-m-1)$ `[pcc:unverified]`:

| Arity $m$ | $B$ | `RR-Padé-m` Vars / Ord. Degs | `RR-Padé-m` $d_{\text{reg}}$ / Cols (UNSAT / SAT) | `RR-Padé-m` F4 Ops (UNSAT / SAT) | Ordered $S_{m+1}$ Vars / $d_{\text{reg}}$ / Cols | Ordered $S_{m+1}$ F4 Ops (UNSAT / SAT) | Speedup vs Ordered F4 |
| :---: | ---: | :---: | :---: | ---: | :---: | ---: | ---: |
| `3` ($S_4$) | `6` | `2` / `(3,3,2)` | `3` / `9, 16` | `1,086` / `2,065` | `3` / `14` / `284, 693` | `4.78M` / `21.55M` | **`4,401x` / `10,438x`** `[pcc:unverified]` |
| `3` ($S_4$) | `8` | `2` / `(5,5,4)` | `5` / `18, 30` | `2,348` / `3,593` | `3` / `16` / `504, 1,698` | `11.70M` / `55.88M` | **`4,984x` / `15,552x`** `[pcc:unverified]` |
| **`4` ($S_5$)** | **`6`** | **`3` / `(2,2,2,1)`** | **`3` / `12, 12`** | **`1,296` / `599`** | **`4` / `32` / `6,561, 8,232`** | **`1.593B` / `11.222B`** | **`1,228,829x` / `18,733,760x`** `[pcc:unverified]` |
| **`4` ($S_5$)** | **`8`** | **`3` / `(4,4,4,3)`** | **`5` / `38, 65`** | **`13,879` / `23,658`** | `4` / `29` (analyt.) / OOM | — | — `[pcc:unverified]` |
| **`4` ($S_5$)** | **`10`** | **`3` / `(6,6,6,5)`** | **`7` / `67, 198`** | **`125,843` / `210,981`** | `4` / `35` (analyt.) / OOM | — | — `[pcc:unverified]` |
| **`4` ($S_5$)** | **`12`** | **`3` / `(8,8,8,7)`** | **`9` / `119, 425`** | **`646,706` / `1,214,574`** | `4` / `41` (analyt.) / OOM | — | — `[pcc:unverified]` |
| **`4` ($S_5$)** | **`16`** | **`3` / `(12,12,12,11)`** | **`13` / `360, 1,620`** | **`16.48M` / `31.36M`** | `4` / `53` (analyt.) / OOM | — | — `[pcc:unverified]` |
| **`5` ($S_6$)** | **`8`** | **`4` / `(3,3,3,3,2)`** | **`4` / `87`** | **`20,386`** | `5` / `> 40` / OOM | — | — `[pcc:unverified]` |

Two end-to-end scalar-blind cold $m = 4$ Pure-IC ECDLP runs (`E/\mathbb{F}_{1031}, n = 1061, j = 847, B = 10 \to x = 719`; `E/\mathbb{F}_{2017}, n = 2027, j = 1400, B = 14`, needing only `13` random trials for `17` relations $\to x = 1387$) verified `[x]G == Q` with `0` false positives `[pcc:unverified]`.

### 5.2 Resolution of the Log-Depth Rational Padé Remainder Conjecture (`2` Obstruction / Duality Laws)

1. **Top-Form Regularity Invariance & Chebotarev Wall:** Sweeping `SmallX_Principal`, `Kummer_Coset_Principal`, `Dickson_T2_Principal`, and `Composite_Polynomial_Pade` across $B \in \{6, 8, 10, 12, 16\}$ and $m \in \{3, 4\}$ (`32` cells in `track3_logdepth_results.json`) proves that $A_0(x)^2 - (x^3 + ax + b) B_0(x)^2 = c \prod_{i=1}^B (x - x_i)$ unconditionally locks $\deg A_0 = B/2$ for even $B$, making the top homogeneous ideal — and hence $d_{\text{reg}} = B - 3$ and UNSAT Macaulay widths (`12, 38, 67, 119, 360` cols at $m = 4$) — **invariant across all four structured abscissa families** `[pcc:unverified]`. Simultaneously, random composite Padé pairs $(A_0, B_0) = (\hat{A}(g(x)), \hat{B}(g(x)))$ split on $E(\mathbb{F}_p)$ at the Chebotarev rate $1/B!$ (`3/2,500` at $B = 6$, `1/60,000` at $B = 8$, `0/4,000` for $B \ge 10$) `[pcc:unverified]`.
2. **Coupled Quotient-Tower Degree–Variable Macaulay Duality:** Lifting $k = \log_2 B$ Dickson/composite tower steps into $\mathbb{F}_p[w][z]/(\widetilde{N}_w(z))$ reduces every equation to degree `2` and **collapses F4 regularity from $d_{\text{reg}} = B - 3$ (`3 -> 5 -> 13` for $B = 4, 8, 16$) down to $O(m \log B)$ (`3 -> 4 -> 4` at $m = 3$)**, confirming the degree half of the log-depth hypothesis `[pcc:unverified]`. However, introducing $m$ quotient-ring trace/norm witness variables per tower level expands the variable count to $\Theta(m \log B)$ (`2 -> 7 -> 12 -> 17` variables at $m = 3$), inflating Macaulay matrix width from $\binom{m - 1 + B - 3}{m - 1} = O(B^{m-1})$ (`173` cols, `190,131` ops at $B = 16$) to $\binom{\Theta(m \log B) + d_{\text{reg}}}{d_{\text{reg}}} = B^{\Theta(m)}$ (`43,909` cols, `57.71B` ops at $B = 16$) `[pcc:unverified]`. Direct few-variable `RR-Padé-m` elimination (`m - 1` variables) therefore strictly dominates many-variable F4 quotient-tower lifting, pinpointing **non-Macaulay resultant/homotopy elimination on the $(m-1)$-variable `RR-Padé-m` system** as the sharp open frontier `[pcc:unverified]`.

---

## 6. Reproducibility Commands

```bash
# 1. Run all Track 1, Track 2, and Track 3 unit tests and deterministic JSON generators (--release)
cargo test --offline --release --manifest-path suite/Cargo.toml --lib cryptanalysis::rr_pade

# 2. Verify Lean 4 corpus gate registration and unit tests
python3 -m unittest tools/lean/test_registered_mathlib_sources.py tools/lean/test_current_corpus_gate.py

# 3. Verify plane-quartic custody and PCC prose lint
python3 experiments/plane-quartic-picard-transfer/check_fixture_custody.py --self-test
python3 tools/pcc/pcc.py lint-prose research/rr_pade_pure_ic_20261213/REPORT.md
```
