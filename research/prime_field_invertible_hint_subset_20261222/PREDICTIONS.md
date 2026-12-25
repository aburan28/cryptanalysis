# Predictions: INVERTIBLE-HINT-MAX-AGREEMENT-20261222

Frozen prior to implementation and measurement (`2026-12-22`). All predictions bind against `PROTOCOL.md`.

## P1 — Primary Falsifier Verdict (`FALSIFIER-INVERTIBLE-HINT-EXCESS`)

- **Prediction (`confidence: 0.99`):** **`FALSE` (NOT triggered).** Across all `5` primes $p \in \{101, 257, 509, 1009, 2053\}$ and both independent streams (`Stream A`, `Stream A'`), $\Gamma_E$ sits inside the matched generic-group permutation null band $\Gamma_{\text{perm}}$ (`|z| <= 3.5` across the $p = 257..2053$ falsifier ladder, with zero replicated $> 3.5\sigma$ exceedances).
- **Scaling Exponent (`log A / log n`):** By the random-incidence Poisson first-moment heuristic (`H1` of `H-ECDLP-f6a43a`), $p^{k_{\text{param}}}$ candidate algebraic relations each have Binomial$(n - 1, 1/p) \approx \operatorname{Poisson}(1)$ random incidences, yielding maximal agreement $A \sim \Theta(k_{\text{param}} \ln p / \ln \ln p)$ — logarithmic rather than power-law! Across $p = 257..2053$:
  - Exact $A(1)$ ($3$ parameters) grows only slowly from $\sim 7\text{--}9$ at $p = 101$ to $\sim 9\text{--}13$ at $p = 2053$, giving pointwise $\log A(1) / \log n \approx 0.28\text{--}0.35 < 0.50$ at $p = 2053$ and OLS slope $d \log A(1) / d \log n \approx 0.08\text{--}0.22 \ll 0.50$.
  - Exact / GS-certified $A_x(d)$ ($d \in \{1, 2, 3, 4\}$) and implicit curve agreements $A_{\text{alg}}(d_x, d_k)$ ($\deg_x \le 2, \deg_k \le 2$) match $\Gamma_{\text{perm}}$ within sampling noise, with **zero** curves or polynomials exceeding $\sqrt{n}$ at $p \in \{509, 1009, 2053\}$ and **zero** Guruswami–Sudan list-decoded candidates on $\Gamma_E$ above $T_{\text{GS}}(n - 1, d)$ at $p \ge 257$.

## P2 — Planted `alpha = 0.65` Algebraic-Hint Positive Control

- **Prediction (`confidence: 0.995`):**
  1. **100% Blind List-Decoding Recovery:** Guruswami–Sudan $(1, d)$-weighted bivariate interpolation + Roth–Ruckenstein root-finding recovers the secret planted hint polynomial $f_{\text{plant}}(X)$ in **`30 / 30` (`100.0%`)** planted cells ($p \in \{101, 257, 509, 1009, 2053\} \times \{A, A'\} \times d \in \{1, 2, 3\}$), with recovered agreement $\ge \lceil n^{0.65} \rceil \gg \mu_{\text{null}}$ ($z_{\text{plant}} > 15\sigma$ at $p \ge 509$).
  2. **Sub-`sqrt(n)` Synthetic DLP Speedup:** Random self-reduction $[r_i]G_{\text{plant}} + Q \in D_{\text{plant}}$ recovers exact verified discrete logarithms $[k_{\text{rec}}]G_{\text{plant}} == Q$ in **`320 / 320` (`100.0%`)** blind trials with mean group steps $\approx n / \lceil n^{0.65} \rceil \approx n^{0.35} < \sqrt{n}$ at every prime $p \in \{257..2053\}$ (reaching $\sim 2.5\times\text{--}3.3\times$ fewer group ops than $\sqrt{n}$ at $p = 2053$) and empirical OLS step exponent $\approx 0.33\text{--}0.40 < 0.50$.

## P3 — Windowed Small-`x` Subset Test (`D_alpha`, `alpha in {0.60, 0.75}`)

- **Prediction (`confidence: 0.98`):** **`FALSIFIER-SMALLX-WINDOW-BIAS` NOT triggered.** Restricted to the coordinate-recognizable small-$x$ subsets $D_{0.60}$ and $D_{0.75}$ (and single-branch $D_\alpha^+$), piecewise polynomial agreements $A_{D_\alpha}(1), A_{D_\alpha, x}(2)$, Walsh–Hadamard linear-bit correlation $B_{\text{bit}}(D_\alpha^+)$, Weyl exponential-sum peak $W(D_\alpha^+)$, and `mod n` affine agreement $A_{D_\alpha, \bmod n}(1)$ are statistically indistinguishable from matched pairing-preserving $\Gamma_{\text{perm}}$ draws (zero replicated $z > 3.5$ anomalies).

## P4 — Lean 4 Formal Obstructions (`lean/InvertibleHintSubset.lean`)

- **Prediction (`confidence: 1.00`):** Core zero-dependency Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) formally proves:
  1. Exact random self-reduction threshold $(n / |D|)^2 < n \iff |D|^2 > n$ ($n / |D| < \sqrt{n} \iff |D| > \sqrt{n}$), exponent duality $2(N - A) < N \iff N < 2A$, and Bernstein–Lange $P \cdot T \ge n \implies (T^2 < n \implies P^2 > n)$;
  2. Polynomial Remainder Theorem over an arbitrary field $F$, root bound $\le d$, distinct degree-$\le d$ pairwise agreement $\le d$, Welch–Berlekamp unique decoding ($2B > m + d \implies L \le 1$), and exact Cassels–Johnson list-size bound $L \cdot B^2 + m \cdot d \le L \cdot d \cdot m + m \cdot B$ ($B^2 > d m$);
  3. $2$-to-$1$ $x$-fiber disagreement impossibility ($A_x(d) \le m_{\text{fibers}}$ regardless of degree $d$) and Lange–Winterhof-style subset shift/interpolation degree lower bound $\deg f \ge |D| - 1$.
