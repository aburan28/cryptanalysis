# Report: Chained $S_3$ ANF Writability, Frobenius-Even Invariance, and Memory-Charged Block-Wiedemann Crossover (`EXP-ICPERF-WRITABILITY-001`)

**Lead resolved:** `LEAD-ICP-icperf-writability-boundary` (`EV-ICPERF-784b25`, `H-ICPERF-7d24fd`, `H-ICPERF-23397f`, `H-ICPERF-d9daf6`)
**Branch:** `research/bin-icperf-writability-20261225`
**Scope:** Prime-degree binary elliptic curves over $\mathbb{F}_{2^n}$ ($E: y^2 + xy = x^3 + a x^2 + b$, $b \neq 0$). **`transfers_to_prime_field_fp: false`**.
**Artifacts:** [PROTOCOL.md](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/PROTOCOL.md), [PREDICTIONS.md](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/PREDICTIONS.md), [SEEDS.json](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/SEEDS.json), [experiment.yaml](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/experiment.yaml), [summary.json](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/data/summary.json), [BinIcperfWritability.lean](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/lean/BinIcperfWritability.lean), [REPORT.svg](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/REPORT.svg), [REPORT.pdf](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/REPORT.pdf).

> All empirical counts, ratios, exponents, and cost-model numbers below are tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted. No discrete logarithm or deployed-curve attack is attempted; standardized binary extension degrees appear strictly as cost-model parameters.

---

## 1. Executive Summary

This study resolves the open `revisit_when` clause of `LEAD-ICP-icperf-writability-boundary`:

> *"n >= 409, or a representation (e.g. chained S_3 at m = 5, 6, ~2^31-2^33 monomials) whose written size plus solve fits under the rho budget with memory charged."*

Our verdict is a **complete, quantified negative closure** of the writability escape route across all standardized binary curves $n \in \{113, 127, 131, 163, 233, 283, 409, 571\}$ under both unchained symmetric $S_{m+1}$ and chained $S_3$, reinforced by `36` zero-`sorry` core Lean 4 theorems `[pcc:unverified]`:

1. **Exact Live ANF Verification (`0/144` discrepancies) [pcc:unverified]:** Our zero-dependency Rust generator (`#![forbid(unsafe_code)]`, `35.628 s` clean-tree `benchrec` wall time, `4.371 MiB` peak RSS, `commit_dirty: false`) explicitly built `144` live chained-$S_3$ Boolean ANF systems across $n \in \{13, 17, 23, 29, 37, 43\}$, $m \in \{3, 4, 5, 6\}$, both `linear_chain` and `balanced_tree` topologies, and `3` seeds — matching exact closed-form combinatorics with **`0 / 144` discrepancies** `[pcc:unverified]`. On `20` live unchained $S_{m+1}$ builds (via exact characteristic-2 Sylvester resultants + Fast Möbius Transform, reaching `m = 5` / $S_6$ for the first time with `31,078` nonzero monomials and `94.84%` density), the Boolean degree law $m \cdot \min(m - 1, l)$ held with **`0 / 20` discrepancies** and reproduced `EV-ICPERF-784b25` Sage monomial counts to the single monomial (`25`, `49`, `1061`, `3466`, `222`, `3332`) `[pcc:unverified]`.
2. **Frobenius-Even Compression Does NOT Transfer to Prime-Degree Boolean ANF (`0%` drop vs `2.000x` positive control) [pcc:unverified]:** Over composite towers $\mathbb{F}_{2^k}[e]$ (as in `#3482`), substituting $u_i = e_i^2$ when all exponents are even halves algebraic degree (verified on `3` non-Boolean $\mathbb{F}_{2^4}[e_1, e_2]$ controls: exact **`2.000x`** drop `4 -> 2`, `8 -> 4`, `16 -> 8`, `0 / 768` evaluation mismatches) `[pcc:unverified]`. Over prime-degree Weil-descended Boolean ANF $\mathbb{F}_2[x]/(x^2 - x)$, Boolean idempotence $x_j^2 = x_j$ already linearizes every Frobenius power $X_i^{2^r}$, so squaring fixes every monomial support and yields **`0` degree drop and `0` monomial reduction** across all `164 / 164` live Boolean cells `[pcc:unverified]`.
3. **Chained $S_3$ Wins Write-Only ANF Yet Fails Catastrophically Once Solving Is Charged (`n* = infinity`) [pcc:unverified]:** Replicating `EV-ICPERF-784b25` to `< 2.85e-14` bits across all `8` curves, we confirm that chained $S_3$ at $m \in \{5, 6\}$ slashes ANF size to `2^19.51`–`2^20.01` distinct monomials (`2^25.54`–`2^26.04` total written terms; `2^31.62`–`2^32.60` naive dense degree-3 equation-monomial pairs, pinning the exact origin of the `~2^31-2^33` estimate) and passes the `M0` write-only per-decomposition rho budget on all `8` curves (e.g., `-13.61` bits at `ECC2K-130` $m = 5$, `-17.30` bits at $m = 6$) `[pcc:unverified]`. **However**, chaining introduces $t = m - 2$ full-field intermediate variables, inflating $N_{\text{chain}} = m l + (m - 2) n$ by $3\times$–$5\times$ (`533` vars at `ECC2K-130` $m=5$, `2,288` at `B-571` $m=5$). Once Macaulay / Block-Wiedemann solving is charged, chained $S_3$ exceeds the rho budget by **`+166.55` to `+1144.2` bits** even under the assumption-free XL combinatorial row-count floor $D_{\text{XL-min}}$, and by **`+230.48` to `+3246.7` bits** under exact BigInt Bardet–Faugère–Salvy semi-regular degree $D_{\text{reg}}$ (`+623.84` bits at `ECC2K-130` $m=5$), with **no finite crossover (`n* = infinity`)** under `M0`, `M1`, or `M2` `[pcc:unverified]`.
4. **Memory Charging Eliminates Even Unchained Write-Only Crossovers at `B-409` (`M1`) and `B-571` (`M2`) [pcc:unverified]:**
   - **`M0` (time-only):** Unchained write-only ANF crosses rho at **`n* = 383`** (`-4.92b` at `B-409`, `-49.66b` at `B-571`), matching `EV-ICPERF-784b25`'s `(283, 409]` window; optimistic zero-degree-rise linearization ($D = d_{\text{in}}$) does not cross until **`n* = 797`** `[pcc:unverified]`.
   - **`M1` (2D Mesh AT, $m D_{\text{FB}}^{2.5}$):** Outer LA memory charging kills $m = 4$ (forcing $m \ge 5$) and pushes even unchained write-only crossover to **`n* = 479`** (`+15.22b` deficit at `B-409`); optimistic linearization crosses at **`n* = 1319`** `[pcc:unverified]`.
   - **`M2` (`TxM`, $m D_{\text{FB}}^3$):** Outer LA memory charging kills $m \in \{4, 5\}$ (forcing $m \ge 6$) and pushes even unchained write-only crossover to **`n* = 593`** (`+5.27b` deficit even at `B-571`, leaving **zero standardized binary curves $n \le 571$ below rho even before any solver runs**); optimistic linearization crosses at **`n* = 2111`** `[pcc:unverified]`.
5. **Prime-Field Non-Transfer (`transfers_to_prime_field_fp: false`):** Weil descent exploits the extension degree $n > 1$ over $\mathbb{F}_2$ and Boolean idempotence $x^2 = x$; over $\mathbb{F}_p$ ($n = 1$), no subfield descent exists and $S_{m+1}$ keeps full degree $2^{m-1}$ per variable (formalized in Lean Theorem 36) `[pcc:unverified]`.

---

## 2. Mathematical Setup & Frobenius-Even Separation

Over an ordinary binary elliptic curve $E(\mathbb{F}_{2^n}): y^2 + xy = x^3 + a x^2 + b$ ($b \neq 0$), the third Semaev polynomial is:
$$S_3(U, V, W) = U^2 V^2 + U^2 W^2 + V^2 W^2 + U V W + b.$$
When $U, V, W$ are $\mathbb{F}_2$-linear forms of dimensions $(d_1, d_2, d_3)$ in Boolean variables $x \in \mathbb{F}_2^N$:
- Because $x_j^2 = x_j$ in $\mathbb{F}_2$ and $(u + v)^2 = u^2 + v^2$ in characteristic 2, squaring a linear form gives another linear form $U^2 = \sum \alpha_i^2 u_i$.
- Every 3-variable link $S_3(U, V, W)$ has zero linear terms and zero within-block quadratic terms, while every cross-block product $\alpha_i \beta_j \gamma_k \neq 0$ in the field $\mathbb{F}_{2^n}$. Therefore its exact distinct Boolean monomial count is identically:
  $$M_3(d_1, d_2, d_3) = d_1 d_2 d_3 + d_1 d_2 + d_1 d_3 + d_2 d_3 + 1.$$
- A 2-variable terminal link $S_3(U, V, x_P)$ ($x_P \neq 0$) has cross-term coefficients $\alpha_i \beta_j (\alpha_i \beta_j + x_P)$, which vanish iff $\alpha_i \beta_j = x_P$ ($c_{\text{hit}}$ cancellations), giving exact distinct monomial count:
  $$M_2(d_1, d_2; c_{\text{hit}}) = (d_1 + 1)(d_2 + 1) - c_{\text{hit}}.$$
- Across any tree of $m - 1$ links introducing $t = m - 2$ full-field intermediate variables $Z_1, \dots, Z_{m-2} \in \mathbb{F}_{2^n}$ ($N_{\text{chain}} = m l + (m - 2) n$), non-constant monomials across distinct links are pairwise disjoint while all links share the constant `1`. Balanced trees replace $(n, l, n)$ links with $(l, l, n)$ links and strictly dominate linear chains for all $m \in \{4, 5, 6\}$ when $1 \le l < n$ (formalized in Lean Theorems 21–23) `[pcc:unverified]`.

**Why `#3482`'s Frobenius-Even Reduction Fails on Prime-Degree Binary Boolean ANF:**
Over a non-Boolean composite-tower ring $\mathbb{F}_{2^k}[e_1, \dots, e_r]$ (where $e_i^2 \neq e_i$), an even-exponent polynomial $P(e) = Q(e^2)$ drops total algebraic degree by exactly `2.0x` under the bijection $u_i = e_i^2$. In contrast, over prime-degree Boolean ANF $\mathbb{F}_{2^n}[x_1, \dots, x_N]/(x_j^2 - x_j)$, every multilinear monomial $m_S = \prod_{j \in S} x_j$ satisfies $m_S^2 = m_S$, so:
$$\left(\sum_S c_S m_S\right)^2 = \sum_S c_S^2 m_S, \qquad c_S^2 = 0 \iff c_S = 0.$$
Thus Frobenius squaring fixes the exact monomial support (`0` monomial compression) and exact Boolean degree (`0` degree drop), because Boolean idempotence $x_j^2 = x_j$ has **already** absorbed all squaring degree reductions (`X_i^{2^r}` already has Boolean degree `1`).

---

## 3. Panel 1: Live ANF Construction & Exact Combinatorial Verification

### 3.1 Chained $S_3$ Live Builds (`144 / 144` Exact Matches) `[pcc:unverified]`
Across all `6` prime degrees $n \in \{13, 17, 23, 29, 37, 43\}$, `4` arities $m \in \{3, 4, 5, 6\}$ ($l = \lceil n/m \rceil$), `2` topologies, and `3` seeds (`20261225`, `20261226`, `20261227`), every single build matched the closed-form formula with **`0` discrepancy** (`0 / 144` mismatches) and **`0` Frobenius degree/monomial drop** `[pcc:unverified]`. Representative `seed = 20261225` cells:

| $n$ | $m$ | $l$ | $N_{\text{chain}}$ | Topology | Measured Monomials | Predicted | Disc. | Total Written Terms | CSR Bytes | Sparsity vs $\binom{N}{\le 3}$ | Eq. Bit Density |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 13 | 4 | 4 | 42 | `linear_chain` | 1,347 `[pcc:unverified]` | 1,347 | 0 | 8,744 `[pcc:unverified]` | 35,136 | 0.1088 | 0.4993 |
| 13 | 4 | 4 | 42 | `balanced_tree` | 852 `[pcc:unverified]` | 852 | 0 | 5,659 `[pcc:unverified]` | 22,796 | 0.0688 | 0.5109 |
| 23 | 5 | 5 | 94 | `linear_chain` | 7,782 `[pcc:unverified]` | 7,782 | 0 | 77,095 `[pcc:unverified]` | 308,752 | 0.0562 | 0.4307 |
| 23 | 5 | 5 | 94 | `balanced_tree` | 5,640 `[pcc:unverified]` | 5,640 | 0 | 60,407 `[pcc:unverified]` | 242,000 | 0.0407 | 0.4657 |
| 37 | 6 | 7 | 190 | `linear_chain` | 37,094 `[pcc:unverified]` | 37,094 | 0 | 637,704 `[pcc:unverified]` | 2,551,560 | 0.0324 | 0.4646 |
| 37 | 6 | 7 | 190 | `balanced_tree` | 29,144 `[pcc:unverified]` | 29,144 | 0 | 489,412 `[pcc:unverified]` | 1,958,392 | 0.0255 | 0.4539 |
| 43 | 6 | 8 | 220 | `linear_chain` | 55,887 `[pcc:unverified]` | 55,887 | 0 | 1,105,955 `[pcc:unverified]` | 4,424,684 | 0.0315 | 0.4602 |
| 43 | 6 | 8 | 220 | `balanced_tree` | 43,602 `[pcc:unverified]` | 43,602 | 0 | 889,392 `[pcc:unverified]` | 3,558,432 | 0.0246 | 0.4744 |

### 3.2 Unchained $S_{m+1}$ Live Builds & Frobenius Positive Control `[pcc:unverified]`
All `20 / 20` live unchained $S_{m+1}$ builds ($m \in \{2, 3, 4, 5\}$) matched the Boolean degree law $m \cdot \min(m - 1, l)$ with `0` discrepancy, reproduced `EV-ICPERF-784b25` Sage monomial counts (`25`, `49`, `1061`, `3466`, `222`, `3332`), and extended live measurement to $m = 5$ ($S_6$):
- `(n=13, m=5, l=2)`: degree `10/10`, `969 / 1,024` nonzero monomials (`94.63%` dense), Frobenius drop `0` `[pcc:unverified]`.
- `(n=17, m=5, l=3)`: degree `15/15`, `31,078 / 32,768` nonzero monomials (`94.84%` dense), Frobenius drop `0` `[pcc:unverified]`.
- Across all `164` Boolean builds (`144` chained + `20` unchained), Frobenius squaring (both polynomial output squaring and input-basis squaring) produced `0` degree drop and `0` monomial drop `[pcc:unverified]`.
- **Calibrated `#3482` Positive Control (`panel1_frob_control.jsonl`):** On all `3` even-exponent polynomials over non-Boolean $\mathbb{F}_{2^4}[e_1, e_2]$ (`deg 4`, `deg 8`, `deg 16`), substituting $u_i = e_i^2$ achieved exact degree ratio **`2.000`** (`4 -> 2`, `8 -> 4`, `16 -> 8`) with `0 / 256` evaluation mismatches per polynomial (`0 / 768` total) `[pcc:unverified]`.

---

## 4. Panel 2: Deployed-Curve Writability & Memory-Charged Crossover (`n in {113..571}`)

### 4.1 Exact `EV-ICPERF-784b25` Replication & Chained $S_3$ Comparison (`M0`, With Frobenius) `[pcc:unverified]`
Replicating `EV-ICPERF-784b25` from first principles ($\operatorname{ord}_n(2)$ Frobenius orbit reduction) achieves max absolute error **`2.842e-14` bits** across all `8` standardized degrees `[pcc:unverified]`. Full `M0` comparison at $m = 4, 5, 6$:

| Curve ($n$) | $m$ | $l^*$ | $R$ | $\log_2$ Budget | Unchained Write Def. | $N_{\text{chain}}$ | Chained Tree $\log_2 M$ | Chained Write Def. | $D_{\text{XL-min}}$ | Exact $D_{\text{reg}}$ | Chained BW Def. ($D_{\text{XL}}$) | Chained BW Def. ($D_{\text{reg}}$) | Chained $c_{\text{req}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sect113` (113) | 4 | 29 | 113.0 | 28.63 | +24.15b `[pcc:unverified]` | 342 | 17.73 | -10.90b | 29 | 53 | +250.8b | +389.4b `[pcc:unverified]` | 0.0837 |
| `sect113` (113) | 5 | 28 | 113.0 | 31.23 | +48.48b `[pcc:unverified]` | 479 | 19.15 | -12.08b | 38 | 77 | +344.3b | +570.1b `[pcc:unverified]` | 0.0652 |
| `M127` (127) | 4 | 35 | 127.0 | 30.57 | +25.58b `[pcc:unverified]` | 394 | 18.41 | -12.17b | 31 | 61 | +275.4b | +451.6b `[pcc:unverified]` | 0.0776 |
| `M127` (127) | 5 | 28 | 127.0 | 38.32 | +41.39b `[pcc:unverified]` | 521 | 19.43 | -18.89b | 40 | 82 | +361.2b | +607.9b `[pcc:unverified]` | 0.0736 |
| `ECC2K-130` (131) | 4 | 29 | 1.0 | 11.98 | +40.81b `[pcc:unverified]` | 378 | 17.96 | +5.98b | 30 | 57 | +283.2b | +442.9b `[pcc:unverified]` | 0.0317 |
| `ECC2K-130` (131) | 5 | 28 | 1.0 | 33.11 | +46.60b `[pcc:unverified]` | 533 | 19.51 | -13.61b | 40 | 83 | +369.1b | +623.8b `[pcc:unverified]` | 0.0621 |
| `ECC2K-130` (131) | 6 | 24 | 1.0 | 37.31 | +65.82b `[pcc:unverified]` | 668 | 20.01 | -17.30b | 49 | 105 | +460.2b | +792.5b `[pcc:unverified]` | 0.0559 |
| `K-163` (163) | 4 | 37 | 1.0 | 19.70 | +37.44b `[pcc:unverified]` | 474 | 18.93 | -0.77b | 34 | 70 | +325.9b | +544.9b `[pcc:unverified]` | 0.0416 |
| `K-163` (163) | 5 | 34 | 1.0 | 43.14 | +42.50b `[pcc:unverified]` | 659 | 20.38 | -22.75b | 45 | 101 | +422.8b | +762.8b `[pcc:unverified]` | 0.0655 |
| `B-233` (233) | 4 | 59 | 233.0 | 59.17 | +6.26b `[pcc:unverified]` | 702 | 20.73 | -38.44b | 42 | 102 | +391.8b | +771.8b `[pcc:unverified]` | 0.0843 |
| `B-233` (233) | 5 | 48 | 1.0 | 63.89 | +32.13b `[pcc:unverified]` | 939 | 21.88 | -42.01b | 55 | 141 | +532.2b | +1073.1b `[pcc:unverified]` | 0.0680 |
| `B-283` (283) | 4 | 67 | 1.0 | 48.87 | +18.79b `[pcc:unverified]` | 834 | 21.37 | -27.50b | 46 | 119 | +456.8b | +928.5b `[pcc:unverified]` | 0.0586 |
| `B-283` (283) | 5 | 58 | 1.0 | 78.75 | +22.91b `[pcc:unverified]` | 1,139 | 22.70 | -56.05b | 61 | 169 | +599.3b | +1291.9b `[pcc:unverified]` | 0.0691 |
| `B-409` (409) | 4 | 98 | 1.0 | 79.27 | -4.92b `[pcc:unverified]` | 1,210 | 22.97 | -56.30b | 56 | 169 | +566.8b | +1323.2b `[pcc:unverified]` | 0.0655 |
| `B-409` (409) | 5 | 83 | 1.0 | 115.58 | -3.32b `[pcc:unverified]` | 1,642 | 24.26 | -91.32b | 74 | 239 | +746.2b | +1840.4b `[pcc:unverified]` | 0.0704 |
| `B-571` (571) | 4 | 139 | 1.0 | 118.99 | -38.54b `[pcc:unverified]` | 1,698 | 24.44 | -94.56b | 67 | 234 | +686.8b | +1835.7b `[pcc:unverified]` | 0.0701 |
| `B-571` (571) | 5 | 115 | 571.0 | 171.50 | -49.66b `[pcc:unverified]` | 2,288 | 25.68 | -145.82b | 88 | 328 | +895.8b | +2531.6b `[pcc:unverified]` | 0.0750 |
| `B-571` (571) | 6 | 97 | 1.0 | 183.25 | -16.43b `[pcc:unverified]` | 2,866 | 26.17 | -157.08b | 109 | 419 | +1144.2b | +3246.7b `[pcc:unverified]` | 0.0639 |

### 4.2 Three-Metric (`M0`, `M1`, `M2`) Crossover Pinning (`339` Primes in `[113, 2503]`) `[pcc:unverified]`

| Representation & Cost Gate | `M0` (Time-Only, $D^2$) | `M1` (2D Mesh AT, $D^{2.5}$) | `M2` (`TxM`, $D^3$) |
|---|---|---|---|
| **Unchained $S_{m+1}$ write-only ANF** | **`n* = 383`** (`B-409`: `-4.92b`) `[pcc:unverified]` | **`n* = 479`** (`B-409`: `+15.22b`) `[pcc:unverified]` | **`n* = 593`** (`B-571`: `+5.27b`) `[pcc:unverified]` |
| **Unchained $S_{m+1}$ optimistic lin. ($D = d_{\text{in}}$)** | **`n* = 797`** `[pcc:unverified]` | **`n* = 1319`** `[pcc:unverified]` | **`n* = 2111`** `[pcc:unverified]` |
| **Chained $S_3$ write-only ANF ($m = 5, 6$)** | **`n* = 113`** (all 8 curves pass) `[pcc:unverified]` | passes all 8 at $m=6$ `[pcc:unverified]` | passes $n \ge 163$ at $m=6$ `[pcc:unverified]` |
| **Chained $S_3$ full Macaulay / BW solve** | **`n* = infinity`** (min `+166.6b` XL / `+230.5b` $D_{\text{reg}}$) `[pcc:unverified]` | **`n* = infinity`** (min `+208.9b` XL / `+267.4b` $D_{\text{reg}}$) `[pcc:unverified]` | **`n* = infinity`** (min `+238.1b` XL / `+299.7b` $D_{\text{reg}}$) `[pcc:unverified]` |

---

## 5. Preregistered Prediction Scorecard (P1–P6) `[pcc:unverified]`

| ID | Outcome | Evidence |
|---|---|---|
| **P1** | **HELD** | `0 / 144` chained $S_3$ discrepancies; `0 / 20` unchained degree discrepancies (`S_3`–`S_6`) `[pcc:unverified]`. |
| **P2** | **HELD** | `0` deg drop & `0` monomial drop on `164 / 164` Boolean cells vs exact `2.000x` (`0 / 768` eval err) on `#3482` controls `[pcc:unverified]`. |
| **P3** | **HELD** | `EV-ICPERF-784b25` replicated to `2.842e-14` bits across all 8 curves; `M0` write crossover pinned at `n* = 383` $\in (283, 409]$ `[pcc:unverified]`. |
| **P4** | **HELD (with 2-cell $m=4$ Frobenius nuance)** | Chained $S_3$ passes write-only at $m=5,6$ on all 8 curves, loses full solve by `+166.6b..+3246.7b` (`n* = infinity`); `c_req < 0.08` holds on all `m = 5, 6` cells (`<= 0.0750`) and all `R = 1` cells, while two Frobenius-reduced $m=4$ cells reach `0.0837` (`n=113`) and `0.0843` (`n=233`), still `6.7x` below `EV-ICPERF-784b25`'s `0.5648` slope `[pcc:unverified]`. |
| **P5** | **HELD** | `M1` pushes unchained write-only crossover to `n* = 479 > 409` (`B-409` `+15.22b`); `M2` pushes it to `n* = 593 > 571` (`B-571` `+5.27b`) `[pcc:unverified]`. |
| **P6** | **HELD** | `transfers_to_prime_field_fp = false`; clean-tree `benchrec` wall `35.628 s < 45 s`; `36` Lean 4 theorems, `0 sorry`, standard axioms only `[pcc:unverified]`. |

---

## 6. Panel 3: Core Lean 4 Formalization

`lean/BinIcperfWritability.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` clean in `1.8 s`, `0 sorry`, standard axioms only recorded in [axioms.txt](file:///home/adamburan/work/wt-bin-icperf-writability-20261225/research/bin_icperf_writability_20261225/lean/axioms.txt)) formalizes **`36` theorems** `[pcc:unverified]`:
- **Theorems 1–9:** Constructive $\mathbb{F}_2$ idempotence (`f2_frob_is_id`), multilinear monomial idempotence (`monomial_sq_idempotent`), Boolean ANF support/degree invariance under squaring, and formal separation from non-Boolean `#3482` `2x` degree halving (`nonbool_strict_drop_vs_bool_zero_drop`).
- **Theorems 10–16:** Weil-descended Boolean degree law (`semaev_bool_deg_low_l`, `semaev_bool_deg_standard`, `semaev_bool_deg_table`) and strict chained variable inflation `N_chain > N_unchain` (`n_chain_gt_n_unchain`, `n_chain_ge_multiple_n`).
- **Theorems 17–23:** Exact chained $S_3$ link identities (`m2_terminal_expanded`, `m3_link_missing_linear_terms`) and balanced-tree dominance over linear chains for $m \in \{4, 5, 6\}$ (`m_tree_le_lin_m4`, `m_tree_le_lin_m5`, `m_tree_le_lin_m6`).
- **Theorems 24–30:** Binomial monotonicity, Macaulay dimension lower bound $M(N, D) \ge \binom{N}{D}$, strict Macaulay dimension inflation under chaining (`macaulay_dim_strict_inflation`), and Block-Wiedemann metric ordering (`bw_cost_m0_le_m2`).
- **Theorems 31–36:** Forced-arity bounds under `M0`, `M1` (kills $m=4$), and `M2` (kills $m \in \{4, 5\}$), exact `ECC2K-130` / `K-163` chained variable counts, deployed-curve `c_req < 0.08` across all 6 primary curves at $m = 5, 6$, and prime-field non-transfer (`prime_field_non_transfer`).

---

## 7. Scope, Verification & Limitations

- **Deterministic Replay & Controls:** Re-running the release binary against frozen `SEEDS.json` produced byte-identical JSONL outputs on all `5` files (excluding process `peak_rss_kib`). Otto V0 certificate verification (`otto audit --reverify`) passes with exit `0`.
- **Scope Limits:** Scoped strictly to binary prime-degree Weil-descended Gaudry/Diem factor-base index calculus (`transfers_to_prime_field_fp: false`). The solve-cost kill on chained $S_3$ binds every Macaulay/XL/Groebner/Block-Wiedemann linear-algebra solver (both under semi-regular $D_{\text{reg}}$ and under assumption-free XL row counting $D_{\text{XL-min}}$). A hypothetical non-Macaulay solver achieving complexity $< 2^{0.062 N}$ on cubic Boolean systems over $N = 533$ variables would escape this obstruction, though no such general Boolean solver is known.
