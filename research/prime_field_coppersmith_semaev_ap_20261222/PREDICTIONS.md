# PREDICTIONS — COPPERSMITH-SEMAEV-AP-20261222

Frozen at Commit 1 before any benchmark implementation or measurement.

- **P1 (Planted small-root control, $\beta = 0.25$):** On planted quadratic instances $S_3(x_1, x_2, x_0 + t_0 d) \equiv 0 \pmod p$ with $|t_0| < p^{0.25}$, the Howgrave-Graham LLL solver with $(m=2, t_{\mathrm{shift}}=1, n=5)$ recovers the exact planted root $t_0$ in $\ge 98\%$ of trials at $p \in \{16, 18, 20\}$ bits, with zero unverified false roots returned.
- **P2 (Finite-dimension recovery cliff):** As $\beta$ increases through $\{0.25, 0.35, 0.40, 0.45, 0.50\}$, root recovery rate drops sharply once $\beta$ crosses the finite-$(m, t_{\mathrm{shift}})$ determinant threshold ($\beta_{\max} = 1/3$ for $m=1, t=1$; $\beta_{\max} = 2/5$ for $m=2, t=1$). At $\beta = 0.50$, the recovery rate of $(m=1, t=1)$ and $(m=2, t=1)$ will be substantially below $100\%$.
- **P3 (Per-call overhead vs direct $S_3$ lookup):** Each Howgrave-Graham LLL call on a $5 \times 5$ shift lattice is orders of magnitude slower in both `ops30` and wall-clock `ns/call` than a direct EC subtraction / $S_3$ hash lookup, because LLL reduction over multi-word integers dominates a single field inversion + hash lookup.
- **P4 (Falsifier outcome):** `coppersmith_hg_s3` will **not** beat `s3_direct_lookup` or `cyclefree_pollard_rho` in cold `ops30` or wall-clock `ns/solve` at $p = 20$ bits, because (a) Coppersmith's $\beta < 1/d_f = 1/2$ exponent ceiling matches rather than beats the birthday $S_3$ factor-base exponent, and (b) exact shift-lattice LLL carries large constant-factor overhead over direct $S_3$ root extraction.
- **P5 (Exact verification):** Every blind ECDLP solve across Stream A and Stream A' for all three arms satisfies `[x]G == Q` (`100%`).
