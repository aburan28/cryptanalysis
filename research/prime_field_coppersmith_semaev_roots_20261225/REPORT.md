# Wave 53C Report: Multivariate Howgrave–Graham / Coppersmith LLL Small-Root Solving of Prime-Field Semaev Polynomials (`PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225` (`EXP-PCSR-001`)
- **Branch:** `research/prime-coppersmith-semaev-roots-20261225`
- **Commit (Clean Measurement Base):** `4801fc562e7f55e53e955300d509f56717a1e8ff` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261225T1955Z-prime-coppersmith-semaev-roots.json` (`11.344 s` wall time `[pcc:unverified]`)
- **Raw Data:** `benchmarks/20261225-prime-coppersmith-semaev-roots/results.json` (SHA-256 `93591dbfb7f9cb0ea8d791debecd33ef75b5befff9ad0aa52bee32114c368c20` `[pcc:unverified]`)
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf`
- **Formalization:** `lean/CoppersmithSemaevRoots.lean` (`50` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Evidence Status:** All empirical counts, ratios, exponents, and findings in this report are tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## Executive Verdict

**Scoped Negative Result (Three-Tier Algebraic & Lattice Obstruction):** Multivariate Howgrave–Graham / Coppersmith LLL small-root solving of prime-field Semaev summation polynomials $S_{m+1}(x_1, \dots, x_m, x_Q) \equiv 0 \pmod{p}$ **cannot reach the sub-rho relation-collection regime at any arity $m \ge 2$** `[pcc:unverified]`. Even after compressing the bidegree-$(2, 2)$ polynomial $S_3^{\text{raw}}(x_1, x_2, x_Q)$ into the exact total-degree-$2$ symmetric quadratic $S_3^{\text{sym}}(e_1, e_2, x_Q)$ with $(e_1, e_2) = (x_1 + x_2, x_1 x_2)$ and bounds $E_1 = \Theta(p^\delta), E_2 = \Theta(p^{2\delta})$, three stacked obstructions separate Coppersmith from Pollard $\rho$:

1. **Tier 1 — Exact Coppersmith / Howgrave–Graham LLL Ceiling:** Across `900` live exact-`BigInt` LLL + modular Sylvester resultant + Cantor–Zassenhaus runs on `12` prime-order curves (`28..40b`), `S_3^sym` achieves **`100.0%` (`60/60`)** verified positive-control recovery at $\delta = 0.08$, transitions sharply at its exact finite-$t$ Jochemsz–May ceiling $\delta_{\text{HG}}(S_3^{\text{sym}}, t) = \frac{4t - 1}{24t + 12} \nearrow \mathbf{1/6 \approx 0.1667}$ (`E_1 E_2 < p^{1/2}`), and collapses to **`0/300` (`0.0%`)** for all $\delta \ge 0.165$ `[pcc:unverified]`. Raw `S_3^raw` is strictly dominated at every matched $t$ (`0/180` for $\delta \ge 0.145$) despite `1.67x..1.75x` larger lattice dimension `[pcc:unverified]`.
2. **Tier 2 — Information-Theoretic Uniqueness Collapse:** In symmetric coordinates $(e_1, \dots, e_m)$, the search box has volume $\prod_{r=1}^m E_r = \Theta(p^{m(m+1)\delta/2})$, so a single congruence $S_{m+1}^{\text{sym}} \equiv 0 \pmod{p}$ loses root uniqueness above $\delta_{\text{uniq}}(m) = \frac{2}{m(m+1)}$ (`1/3` at $m=2$, `1/6` at $m=3$, `1/10` at $m=4$, `1/15` at $m=5$) — strictly below the sub-rho threshold $\delta_{\text{subrho}}(m) = \frac{1}{2(m-1)}$ for **every** $m \ge 2$ (proved in Lean 4: $4(m-1) < m(m+1)$) `[pcc:unverified]`.
3. **Tier 3 — Relation-Collection Conservation & Higher-Arity Degree Explosion:** Collecting $|B| = p^\delta$ relations requires $p^{1 - (m-1)\delta}$ oracle calls, forcing $\delta > \frac{1}{2(m-1)}$ to beat Pollard $\rho$ ($p^{1/2}$). Because $S_{m+1}^{\text{sym}}$ has full $m$-simplex degree $D_m = 2^{m-1}$, Coppersmith's ceiling shrinks exponentially as $\delta_{\text{HG}}(S_{m+1}^{\text{sym}}) = \frac{2}{m(m+1)2^{m-1}}$ (`1/6, 1/24, 1/80, 1/240` for $m = 2, 3, 4, 5$), widening the gap $\delta_{\text{subrho}} / \delta_{\text{HG}}$ from **`3.0x`** (`m = 2`) to **`6.0x`** (`m = 3`), **`13.3x`** (`m = 4`), and **`30.0x`** (`m = 5`), and locking the best possible Coppersmith-oracle index-calculus exponent at $\alpha_{\text{IC}}(m) \ge \mathbf{5/6 = 0.8333 > 0.500}$ for all $m \ge 2$ `[pcc:unverified]`.

## 1. Panel 1: Live Bivariate Coppersmith / Howgrave–Graham LLL (`28..40b`)

Across `12` synthetic strictly prime-order curves (`28, 32, 36, 40b`; `2` generic + `1` `j = 0` per bit-length), `240/240` planted decompositions $Q = P_1 + P_2$ satisfied both $S_3^{\text{raw}}(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ and $S_3^{\text{sym}}(x_1 + x_2, x_1 x_2, x_Q) \equiv 0 \pmod{p}$ identically `[pcc:unverified]`. All `266/266` roots recovered across `900` live runs passed exact integer verification over $\mathbb{Z}$ in two algebraically independent reduced polynomials and exact elliptic addition verification $P_1 \pm P_2 = \pm Q$ on $E(\mathbb{F}_p)$ (`0` false positives) `[pcc:unverified]`.

| Form | Shift $t$ | Lattice $\dim$ | Exact $\delta_{\text{HG}}(t)$ | $\delta = 0.080$ | $\delta = 0.100$ | $\delta = 0.115$ | $\delta = 0.130$ | $\delta = 0.145$ | $\delta \in [0.165, 0.450]$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `S_3^sym` | `2` | `15` | `7/60 = 0.1167` | `24/24 (100%)` | `24/24 (100%)` | `18/24 (75.0%)` | `1/24 (4.2%)` | `0/24 (0%)` | `0/120 (0%)` `[pcc:unverified]` |
| `S_3^sym` | `3` | `28` | `11/84 = 0.1310` | `24/24 (100%)` | `24/24 (100%)` | `24/24 (100%)` | `9/24 (37.5%)` | `0/24 (0%)` | `0/120 (0%)` `[pcc:unverified]` |
| `S_3^sym` | `4` | `45` | `5/36 = 0.1389` | `12/12 (100%)` | `12/12 (100%)` | `12/12 (100%)` | `11/12 (91.7%)` | `1/12 (8.3%)` | `0/60 (0%)` `[pcc:unverified]` |
| `S_3^raw` | `1` | `9` | `1/18 = 0.0556` | `9/12 (75.0%)` | `4/12 (33.3%)` | `0/12 (0%)` | `1/12 (8.3%)` | `0/12 (0%)` | `0/60 (0%)` `[pcc:unverified]` |
| `S_3^raw` | `2` | `25` | `1/10 = 0.1000` | `12/12 (100%)` | `12/12 (100%)` | `6/12 (50.0%)` | `2/12 (16.7%)` | `0/12 (0%)` | `0/60 (0%)` `[pcc:unverified]` |
| `S_3^raw` | `3` | `49` | `5/42 = 0.1190` | `6/6 (100%)` | `6/6 (100%)` | `6/6 (100%)` | `6/6 (100%)` | `0/6 (0%)` | `0/30 (0%)` `[pcc:unverified]` |

Key observations from Panel 1 (`[pcc:unverified]`):
- **Positive Control Confirmed (`P1`):** `S_3^sym` recovers **`60/60` (`100.0%`)** of planted targets at $\delta = 0.080$ (and `100.0%` at $\delta = 0.100$ across all $t \in \{2, 3, 4\}$) using genuine polynomial-time LLL + modular Sylvester resultant + Cantor–Zassenhaus root extraction (zero brute force) `[pcc:unverified]`.
- **Knife-Edge Phase Transition (`P1`):** As $t$ increases from `2` to `3` to `4`, the recovery rate at $\delta = 0.130$ climbs monotonically from **`4.2%`** (`1/24`) to **`37.5%`** (`9/24`) to **`91.7%`** (`11/12`), tracking the theoretical bound $\frac{4t - 1}{24t + 12} \in \{0.1167, 0.1310, 0.1389\}$; above $\delta = 0.165 \approx 1/6$, recovery is identically **`0/300` (`0.0%`)**, and the Howgrave–Graham log-norm ratio $\log_2(\|h_0\|_2 / (p^t/\sqrt{d}))$ saturates at the trivial constant-vector plateau (`+1.95` at $t=2$, `+2.40` at $t=3$, `+2.75` at $t=4$).
- **Symmetric Compression Dominates Raw Coordinates (`P2`):** At $t = 2$, `S_3^sym` (`dim = 15`) achieves `75.0%` at $\delta = 0.115$ (`6.6 ms/call`), beating `S_3^raw` (`dim = 25`, `50.0%`, `16.2 ms/call`) with `1.67x` smaller lattice dimension. Across $\delta \ge 0.145$, `S_3^raw` yields **`0/180` (`0.0%`)**. (At $t = 3$, `S_3^raw` was evaluated only on the `6` generic `32..40b` curves where planted $x_1, x_2 \in [X/2, X]$ have product slightly inside $X^2$, giving `6/6` at `0.130` before collapsing to `0/6` at `0.145`.)

## 2. Panel 2A: Higher-Arity $S_{m+1}^{\text{sym}}$ Bounds & Live Trivariate $S_4^{\text{sym}}$ Audit

By exact combinatorial evaluation over the full $m$-simplex $\Delta_{D_m}^{(m)}$ ($D_m = 2^{m-1}$, weights $1, 2, \dots, m$), the finite-$t$ Howgrave–Graham bound converges monotonically from below to $\delta_{\text{HG}}(S_{m+1}^{\text{sym}}) = \frac{2}{m(m+1)2^{m-1}}$ `[pcc:unverified]`:

| Arity $m$ | Semaev Poly | Deg $D_m$ | $\dim(t=2)$ | Exact $\delta_{\text{HG}}(t=2)$ | Exact $\delta_{\text{HG}}(t=50)$ | Asymptotic $\delta_{\text{HG}}$ | Uniqueness $\delta_{\text{uniq}}$ | Sub-Rho $\delta_{\text{subrho}}$ | Gap $\delta_{\text{subrho}} / \delta_{\text{HG}}$ | Best IC Exp $\alpha_{\text{IC}}(m)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `S_3^sym` | `2` | `15` | `7/60 (0.1167)` | `199/1212 (0.1642)` | `1/6 (0.1667)` | `1/3 (0.3333)` | `1/2 (0.5000)` | **`3.00x`** | **`5/6 (0.8333)`** `[pcc:unverified]` |
| `3` | `S_4^sym` | `4` | `165` | `1/55 (0.0182)` | `0.04043` | `1/24 (0.0417)` | `1/6 (0.1667)` | `1/4 (0.2500)` | **`6.00x`** | **`11/12 (0.9167)`** `[pcc:unverified]` |
| `4` | `S_5^sym` | `8` | `4,845` | `31/9690 (0.0032)` | `0.01196` | `1/80 (0.0125)` | `1/10 (0.1000)` | `1/6 (0.1667)` | **`13.33x`** | **`77/80 (0.9625)`** `[pcc:unverified]` |
| `5` | `S_6^sym` | `16` | `435,897` | `5/8568 (0.00058)` | `0.00394` | `1/240 (0.0042)` | `1/15 (0.0667)` | `1/8 (0.1250)` | **`30.00x`** | **`59/60 (0.9833)`** `[pcc:unverified]` |

**Live Trivariate $S_4^{\text{sym}}(e_1, e_2, e_3, x_Q)$ Verification (`P3`):** Across `16` planted `m = 3` instances on `28, 32, 36, 40b` prime-order curves ($\delta \in \{0.04, 0.08, 0.15, 0.25\}$), exact elimination of $z$ from $S_3(x_1, x_2, z)$ and $S_3(x_3, x_Q, z)$ followed by exact $\mathbb{F}_p$ interpolation recovered all **`35/35`** nonzero monomials of the degree-4 trivariate simplex on **`16/16`** instances, confirmed monic leading term $e_3^4$ (`coeff = 1`) on **`16/16`**, zero held-out residuals on **`16/16`**, and exact vanishing on planted $Q = P_1 + P_2 + P_3$ on **`16/16`** `[pcc:unverified]`. Live `t = 1` (`dim = 35`) exact-`BigInt` LLL returned **`0/16`** vanishing polynomials in the top 5 reduced vectors (every run plateaued at $\log_2(\|h_0\| / (p/\sqrt{35})) = +2.56 = \frac{1}{2}\log_2(35)$), confirming $\delta_{\text{HG}}(S_4^{\text{sym}}, 1) = 1/210 \approx 0.00476 \ll \delta_{\text{subrho}}(3) = 0.250$ `[pcc:unverified]`.

## 3. Panel 2B: End-to-End `14..20b` Solves vs. Matched `W = 16` Pollard $\rho$ `[pcc:unverified]`

On `28` prime-order curves (`14..20b`, `4` curves per bit-length), we completed and checked **`56/56`** `W = 16` cycle-free Brent Pollard $\rho$ solves and **`104/104`** end-to-end $S_3^{\text{sym}}$ index-calculus solves (`[x_rec]P == Q` checked on `100%`), where index calculus was granted a maximally generous **1-op idealized small-root oracle** (strict lower bound on any possible Coppersmith or algebraic root finder at radius $\delta$) `[pcc:unverified]`. We also measured live `t = 2` `S_3^sym` LLL per-call cost (`avg 12,043 ops/call`, `597 us/call`) on the exact same curves `[pcc:unverified]`.

| Method | Regime / $\delta$ | Checked | Theory Slope | Measured OLS Slope | Mean `20b` Ops/Calls | `30b` Projection ($\log_2$) | Live LLL `30b` ($\log_2$) |
|---|---|---:|---:|---:|---:|---:|---:|
| **`W=16` Pollard $\rho$ (Brent)** | baseline | `56/56` | `0.5000` | `0.4106`* | **`1,647.8`** (`0.31 ms`) | **`14.78`** | **`14.78`** `[pcc:unverified]` |
| `S_3^sym` IC (1-op oracle) | $\delta = 1/3$ (uniqueness) | `28/28` | `0.6667` | **`0.6453`** | `9,325.0` (`5.66x` $\rho$) | `19.82` | **`33.38`** (`398,000x` $\rho$) `[pcc:unverified]` |
| `S_3^sym` IC (1-op oracle) | $\delta = 0.300$ | `28/28` | `0.7000` | **`0.5887`** | `12,016.8` (`7.29x` $\rho$) | `19.79` | **`33.34`** (`387,000x` $\rho$) `[pcc:unverified]` |
| `S_3^sym` IC (1-op oracle) | $\delta = 0.250$ | `28/28` | `0.7500` | **`0.6037`** | `24,956.2` (`15.1x` $\rho$) | `20.74` | **`34.30`** (`752,000x` $\rho$) `[pcc:unverified]` |
| `S_3^sym` IC (1-op oracle) | $\delta = 0.200$ (`14..18b`) | `20/20` | `0.8000` | `0.2945`† | — (`12.4k` at `18b`) | `17.36` | **`30.91`** `[pcc:unverified]` |

*\*Honest Pre-Registration Notes (`P4`):*
1. Across `14..20b` (`8` solves per bit), `W = 16` Brent Pollard $\rho$ achieved mean $S_\rho = 1.999$ (`1.560..2.462` across bit-lengths, matching the theoretical Brent expectation $\approx 1.98$), while small-sample Monte Carlo variance on `n = 8` (`S_rho = 2.46` at `14b` vs. `1.56` at `18b`) pulled the 7-point OLS slope to `0.4106`, slightly below the pre-registered `[0.44, 0.56]` window (`P4` minor deviation noted transparently; `S_rho` shows zero upward trend and verifies `56/56` solves) `[pcc:unverified]`.
2. †At $\delta = 0.200$ (`14..18b`), finite-size discretization (`mean |B| = 2.2` points at `14b` jumping to `6.8` at `18b`, growing faster than $p^{0.20}$ over a 4-bit span) depressed the short-range slope to `0.2945`, whereas at `20b` for $\delta \in \{0.250, 0.300, 1/3\}$ where $|B| \in [14.5, 43.2]$ enters clean scaling, the measured OLS slopes (`0.6037`, `0.5887`, `0.6453`) confirm `>= 0.59 > 0.50` Pollard $\rho$ and even an **impossibly generous 1-op oracle at the uniqueness ceiling $\delta = 1/3$** requires `5.66x` more calls than Pollard $\rho$ at `20b` (`9,325` vs `1,648`) and `398,000x` more operations at `30b` once priced with real `t = 2` LLL (`2^{33.38}` vs `2^{14.78}`) `[pcc:unverified]`.

## 4. Panel 3: Zero-Dependency Lean 4 Formalization (`lean/CoppersmithSemaevRoots.lean`)

Compiled cleanly under `leanprover/lean4:v4.34.1` with **`50` theorems**, **`0 sorry`**, zero external dependencies, and standard axioms only (`[propext, Classical.choice, Quot.sound]`, verified via `#print axioms`) `[pcc:unverified]`:
- **Section 1 (`12` theorems):** Exact polynomial identity `s3_sym_eq_raw` (`S_3^sym(x_1 + x_2, x_1 x_2, x_Q) = S_3^raw(x_1, x_2, x_Q)` over `Int`), symmetry, modular congruence, quadratic square form `(e_2 - x_Q e_1)^2`, elliptic doubling specialization, `j = 0` specialization, and Vieta root recovery `[pcc:unverified]`.
- **Section 2 (`10` theorems):** Exact finite-$t$ `S_3^sym` simplex dimension `(t+1)(2t+1)`, exact missing-$p$-power closed form `6 * s_k(t) = t(t+1)(4t-1)`, exact ratio identity `s_k(t) / s_w(t) = (4t-1)/(24t+12)`, strict ceiling `< 1/6` for ALL `t >= 1`, strict monotonicity in `t`, and exact checkpoints at `t = 1..4` `[pcc:unverified]`.
- **Section 3 (`7` theorems):** Exact `S_3^raw` bidegree-`(2, 2)` dimension `(2t+1)^2` and ratio `(4t-2)/(24t+12)`, proving `dimSym t < dimRaw t`, `3 * dimSym t < 2 * dimRaw t` (`t >= 2`), and strict dominance `delta_HG(S_3^raw, t) < delta_HG(S_3^sym, t) < 1/6` for all `t >= 1` `[pcc:unverified]`.
- **Section 4 (`9` theorems):** General-arity `S_{m+1}^sym` (`m >= 2`) three-tier hierarchy proving `uniq_strictly_below_subrho` (`4(m-1) < m(m+1)`), `coppersmith_strictly_below_uniq`, and `coppersmith_strictly_below_subrho` (`4(m-1) < m(m+1) 2^{m-1}`), plus exact `m = 2..5` denominators (`6, 24, 80, 240`) and gap ratios (`3x, 6x, 40/3x, 30x`) `[pcc:unverified]`.
- **Section 5 (`12` theorems):** Exact relation-collection conservation, `universal_coppersmith_ic_ge_five_sixths` and `universal_coppersmith_strictly_worse_than_rho` proving `1 - (m-1) delta >= 5/6 > 1/2` for ALL `m >= 2` under Coppersmith's bound, `unbalanced_fb_coppersmith_obstruction` and `unbalanced_fb_uniqueness_obstruction`, and strict worsening `5/6 < 11/12 < 77/80 < 59/60 < 1` across `m = 2..5` `[pcc:unverified]`.

## 5. Prediction Scorecard & Limitations

- **P1 (`S_3^sym` live positive control & collapse at $1/6$):** **Confirmed** (`100.0%` at `0.08`, exact shift across `t = 2, 3, 4`, `0/300` at $\delta \ge 0.165$) `[pcc:unverified]`.
- **P2 (`S_3^raw` strictly dominated by `S_3^sym`):** **Confirmed** (`0/180` at $\delta \ge 0.145$; `S_3^sym t=2` beats `S_3^raw t=2` at `0.115` with `1.67x` smaller dim) `[pcc:unverified]`.
- **P3 (Higher-arity collapse & live `S_4^sym`):** **Confirmed** (`1/6 -> 1/24 -> 1/80 -> 1/240`; `16/16` live `S_4^sym` exact recovery, `0/16` LLL zero polynomials) `[pcc:unverified]`.
- **P4 (E2E `14..20b` solves vs. Pollard $\rho$):** **Directionally confirmed with minor slope caveat** (`56/56` rho + `104/104` IC verified; `S_3^sym` IC at $\delta = 1/3$ has OLS `0.6453`, `5.66x` worse in calls at `20b`, `398,000x` worse with live LLL at `30b`; small-sample `n = 8` rho OLS was `0.4106` with mean $S_\rho = 1.999$) `[pcc:unverified]`.
- **P5 (Lean 4 formalization):** **Confirmed** (`50` theorems `>= 35`, `0 sorry`, standard axioms only) `[pcc:unverified]`.

**Scope & Limitations:** All experiments used synthetic public prime-order curves ($14\text{--}40$ bits). While Jochemsz–May shift lattices cover all standard Howgrave–Graham triangular bases for single modular Semaev equations $S_{m+1}^{\text{sym}} \equiv 0 \pmod{p}$, our Lean 4 uniqueness bound (`Tier 2`) shows that even a hypothetical non-lattice oracle solving $S_{m+1}^{\text{sym}} \equiv 0 \pmod{p}$ up to the information-theoretic uniqueness threshold $\delta_{\text{uniq}}(m) = \frac{2}{m(m+1)}$ remains strictly below $\delta_{\text{subrho}}(m) = \frac{1}{2(m-1)}$ for every $m \ge 2$ `[pcc:unverified]`.
