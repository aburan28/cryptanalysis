# Predictions: SEMAEV-SOLVING-DEGREE-LB-20261222

All predictions are frozen in Commit 1 prior to implementing the benchmark suite or collecting measurements.

- **P1 (Falsifier NOT triggered — zero sub-semi-regular syzygy drop and strictly linear growth `slope >= 1.00 >> 0.80` in `d`):**
  Neither `unsym_semaev` nor `sym_semaev` will achieve sub-linear slope `< 0.80` vs $d$ across $d \in \{3, 4, 5, 6, 7, 8\}$ at $m = 3$ or $m = 4$. Instead:
  1. For **`sym_semaev`**, both exact Macaulay first-fall degree $d_{\mathrm{FF}}(m, d)$ and `msolve` F4 solving degree $d_{\mathrm{solv}}(m, d)$ will match **`semi_regular_random_ctrl`** (`(2^{m-1}, d, ..., d)`) **identically (`0` degree drop)** across every $(m, d) \in \{2, 3, 4\} \times \{2..8\}$:
     - $m = 2$ ($d = 2..8$): $d_{\mathrm{solv}} = [3, 4, 5, 6, 7, 8, 9]$ (`OLS slope = 1.000` across $d = 3..8$),
     - $m = 3$ ($d = 2..8$): $d_{\mathrm{solv}} = [4, 6, 7, 9, 10, 12, 13]$ (`OLS slope = 1.400 >= 0.80` across $d = 3..8$),
     - $m = 4$ ($d = 2..8$): $d_{\mathrm{solv}} = [8, 9, 11, 13, 15, 17, 19]$ (`OLS slope = 2.000 >= 0.80` across $d = 3..8$).
  2. For **`unsym_semaev`** (quotient-reduced $S_{m+1} \bmod \langle M_B\rangle$ so raw degree $m \cdot 2^{m-1}$ does not mask small-$d$ scaling), F4 solving degree $d_{\mathrm{solv}}(m, d)$ is strictly **higher** than `sym_semaev` and grows linearly with slope $\ge 1.00 \gg 0.80$:
     - $m = 2$ ($d = 2..8$): $d_{\mathrm{solv}} = [3, 5, 6, 7, 8, 9, 10] = d + 2$ for $d \ge 3$ (`OLS slope = 1.000` across $d = 3..8$), while quotient-ring XL degree is $2d$ (`raw` affine Macaulay $2d + 1 \dots 2d + 2$),
     - $m = 3$ ($d = 2..8$): $d_{\mathrm{solv}} = [4, 7, 10, 13, 14, 15, 16]$ ($3d - 2$ for $d \le 4$ transitioning to $d + 8$ for $d \ge 5$, `OLS slope = 1.743 >= 0.80` across $d = 3..8$; local $d = 5..8$ slope `1.000`),
     - $m = 4$ ($d = 2..8$): $d_{\mathrm{solv}} \approx [5, 9, 12, 17, 21, 25, 29]$ (`OLS slope >= 3.90 >> 0.80` across $d = 3..8$, transitioning to $d + 24$ with slope `1.000` for $d > 8$).
- **P2 (Exact explanation of the symmetrization degree drop — input-degree collapse $m \cdot 2^{m-1} \to 2^{m-1}$, NOT a sub-semi-regular syzygy):**
  Elementary-symmetric reparameterization $(x_1, \dots, x_m) \mapsto (e_1, \dots, e_m)$ lowers the summation polynomial's unweighted total degree by factor $m$ (from $m \cdot 2^{m-1} \in \{4, 12, 32\}$ to $2^{m-1} \in \{2, 4, 8\}$) while keeping the $m$ symmetric factor-base equations $E_B^{(1)}(e), \dots, E_B^{(m)}(e)$ at total degree $d$. Once in $(e_1, \dots, e_m)$, `sym_semaev` behaves as a **generic semi-regular sequence** of degrees $(2^{m-1}, d, \dots, d)$ with **zero** non-trivial syzygies below $d_{\mathrm{SR}}$.
- **P3 (`100%` invariance across prime $p$, curve $j$-invariant `{ord, j=0, j=1728}`, `SAT` vs `UNSAT`, and `Stream A` vs `Stream A'`):**
  Because the homogeneous top-degree components of $S_{m+1}$, $M_B(x_i)$, $\operatorname{Sym}_m$, and $E_B^{(k)}$ are independent of $(a, b)$ and lower-order target terms ($x_R \ne 0$), $d_{\mathrm{FF}}(m, d)$ and $d_{\mathrm{solv}}(m, d)$ for `sym_semaev` (and `d >= 5` `unsym_semaev`) will exhibit zero drop on CM curves $j = 0$ ($\mu_6$) and $j = 1728$ ($\mu_4$) and across `SAT` vs `UNSAT` targets on all `6` primes.
- **P4 (Immediate detection of planted curve-derived quadratic syzygy control):**
  On `planted_syzygy_ctrl`, adding the two degree-2 Riemann–Roch curve divisor equations causes the Rust Macaulay profiler to detect a genuine non-trivial syzygy immediately at $d_{\mathrm{FF}} \in \{2, 3\} \ll d_{\mathrm{SR}}$ and lowers `msolve` F4 $d_{\mathrm{solv}}$ strictly below `sym_semaev` and `semi_regular_random_ctrl` across every $d \in \{4..8\}$ and $m \in \{2, 3, 4\}$ while preserving `100%` `SAT`/`UNSAT` exactness.
- **P5 (Macaulay matrix width strictly dominates MITM $d^{\lceil m/2\rceil}$):**
  Both theoretical Macaulay width $\binom{m + d_{\mathrm{Mac}}(m, d)}{m} > d^m > d^{\lceil m/2\rceil}$ (formally proved in Lean 4) and empirical peak F4 Macaulay column width (`3,580` cols for `sym_semaev` and `6,555` cols for raw `unsym_semaev` at $m = 4, d = 8$, vs MITM $8^2 = 64$) strictly exceed MITM across the scaling ladder, closing `LEAD-ICE-semaev-solver-degree-lower-bound`.
