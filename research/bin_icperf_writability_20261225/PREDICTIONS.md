# Preregistered Predictions (`EXP-ICPERF-WRITABILITY-001`)

Frozen in Commit 1 prior to implementation and execution. Never modified after Commit 1.
Every quantitative expectation and reference value is tagged `[pcc:unverified]`.

- **P1 (Exact Chained $S_3$ Combinatorial Match & Unchained Degree Law):**
  Across all 24 $(n, m)$ cells ($n \in \{13, 17, 23, 29, 37, 43\}$, $m \in \{3, 4, 5, 6\}$), both topologies (`linear_chain`, `balanced_tree`), and 3 seeds per cell (`144` live builds total), the live Rust ANF generator matches the closed-form combinatorial formula $M_{\text{chain}}(m, n, l; c_{\text{hit}})$ with **exact `0` discrepancy (`0 / 144` mismatches)** `[pcc:unverified]`. Furthermore, live unchained $S_{m+1}$ builds ($m \in \{2, 3, 4, 5\}$) reproduce the Boolean degree law $m \cdot \min(m - 1, l)$ with `0` discrepancy on 100% of measured cells `[pcc:unverified]`.

- **P2 (Frobenius-Even Invariance over $\mathbb{F}_2$ vs `#3482` Positive Control):**
  On 100% of live prime-degree Boolean ANF cells (both chained $S_3$ and unchained $S_{m+1}$), Frobenius squaring preserves both Boolean degree (ratio `1.000`, drop `0`) and distinct monomial count (ratio `1.000`, drop `0`) `[pcc:unverified]`. On the non-Boolean $\mathbb{F}_{2^4}[e_1, e_2]$ positive control, $u_i = e_i^2$ reduces algebraic degree by exact factor `2.000` (`4 -> 2`, `8 -> 4`, `16 -> 8`) `[pcc:unverified]`.

- **P3 (`EV-ICPERF-784b25` Baseline Replication & Unchained `M0` Write-Only Crossover):**
  Our Rust cost model reproduces `EV-ICPERF-784b25`'s unchained `M0` write-only ANF-minus-rho deficits across all 8 target degrees $n \in \{113, 127, 131, 163, 233, 283, 409, 571\}$ within `< 0.01` bits (`+24.15b` at `113` $m=4$, `+25.58b` at `127` $m=4$ / `+24.46b` $m=3$, `+40.81b` at `131`, `+37.44b` at `163`, `+6.26b` at `233`, `+18.79b` at `283`, `-4.92b` at `409`, `-38.54b` $m=4$ / `-49.66b` $m=5$ at `571`), and pins the exact prime unchained `M0` write-only crossover $n^*_{M0, \text{write}}$ strictly inside `(283, 409]` `[pcc:unverified]`.

- **P4 (Chained $S_3$ Write-Only Win vs Full Macaulay/Block-Wiedemann Solve Kill):**
  At $m \in \{5, 6\}$, chained $S_3$ slashes distinct ANF monomials by `> 20` bits relative to unchained $S_{m+1}$ and passes the `M0` write-only per-decomposition rho budget on all 8 standardized curves $n \in \{113..571\}$ `[pcc:unverified]`. However, because chaining inflates Boolean variables by $(m - 2) n$ ($N_{\text{chain}} = m l + (m - 2) n$), once Macaulay / Block-Wiedemann solving is charged (under BOTH exact semi-regular $D_{\text{reg}}$ AND assumption-free XL row-count floor $D_{\text{XL-min}}$), chained $S_3$ exceeds the rho budget by `> 100` bits on EVERY curve $n \in \{113..571\}$ under all three metrics `M0`, `M1`, `M2`, yields no finite crossover ($n^* = \infty$), and forces required solver exponents $c_{\text{req}} = \log_2(\text{budget}) / N_{\text{chain}} < 0.08$ everywhere `[pcc:unverified]`.

- **P5 (Memory-Charging Shift Under `M1` Mesh AT and `M2` `TxM`):**
  Charging outer linear-algebra memory under `M1` ($m D_{\text{FB}}^{2.5}$) eliminates $m = 4$ (forcing $m \ge 5$) and pushes even the unchained write-only crossover strictly above $n = 409$ (`> 409`) `[pcc:unverified]`. Charging `M2` ($m D_{\text{FB}}^3$) eliminates $m \in \{4, 5\}$ (forcing $m \ge 6$) and pushes even the unchained write-only crossover strictly above $n = 571$ (`> 571`), leaving zero standardized binary curves $n \le 571$ below rho even before any solver runs `[pcc:unverified]`.

- **P6 (Prime-Field Non-Transfer, Runtime Hygiene, & Lean 4 Formalization):**
  `transfers_to_prime_field_fp = false`; total `benchrec` wall time stays `< 45 s` (target `< 20 s`); and `lean/BinIcperfWritability.lean` compiles cleanly under Lean `v4.34.1` with `>= 32` theorems, `0 sorry`, and standard axioms only `[pcc:unverified]`.
