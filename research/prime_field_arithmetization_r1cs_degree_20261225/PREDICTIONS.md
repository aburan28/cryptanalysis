# Pre-Registered Predictions (`PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225`)

All quantitative thresholds below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Low-Round MiMC Algebraic Attack):** Across all `60/60` MiMC instances (`20` primes across `16..24b`, rounds $r \in \{2, 3, 4\}$), both exact univariate polynomial root-finding and live `msolve` F4 recover the exact key $k$ (`100%` recovery) at exact algebraic degree $3^r \in \{9, 27, 81\} \ll \sqrt{p}$, beating $\sqrt{p}$ generic search by `> 10x` at `20..24b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed key recovery (`< 60/60`) or wrong polynomial degree (`!= 3^r`) `[pcc:unverified]`.

- **P2 (Controls 1B & 1C — Cuspidal Degree `1` & Linear `O(b)` R1CS Verification):**
  - On all `28/28` primes (`7..13b`), exact univariate interpolation of the cuspidal cubic $y^2 = x^3$ rational map $\psi(x, y) = x/y$ produces exact degree `1` (`100%` point recovery, ratio $1/(p-2) \to 0$) (`[pcc:unverified]`).
  - On all `52/52` known-witness double-and-add R1CS instances (`b = 4..16`), `100%` of the `7b` degree-2 constraints hold with zero exceptions and exact OLS scaling exponent $\alpha_{\text{verify}} = 1.00$ (`[pcc:unverified]`).

- **P3 (Panel 2 — Lange–Winterhof $\Omega(N)$ Interpolation Degree & Bivariate Symmetry Collapse):**
  - Across all `28` strictly prime-order curves $E(\mathbb{F}_p)$ (`7..13b`, $h = 1$), exact univariate interpolants $f(x([k]P)) = \min(k, N-k) \bmod p$ and $g(x([k]P)) = (k^2 \bmod N) \bmod p$ achieve mean degree ratio $\deg / (M - 1) \ge 0.98$ (with `100%` exceeding the Lange–Winterhof $(N-1)/8$ lower bound) and nonzero monomial density matching $1 - 1/p$ within `2%` (`[pcc:unverified]`).
  - For bivariate $h(x, y) = h_0(x) + y h_1(x) = k \bmod p$, the even part collapses identically to degree `0` ($h_0(x) \equiv N \cdot 2^{-1} \bmod p$ on `28/28` curves), while $\deg(h_1)/(M - 1) \ge 0.98$; for non-symmetric $h_{\text{sq}}(x, y) = k^2 \bmod p$, BOTH $\deg(h_{\text{sq},0})/(M-1) \ge 0.98$ and $\deg(h_{\text{sq},1})/(M-1) \ge 0.98$ (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any prime-order curve achieves univariate or odd-part interpolation degree `< 0.5 * (M - 1)` or sparsity `< 0.5` (`[pcc:unverified]`).

- **P4 (Panel 3A — Exact MLE / Sumcheck Maximally Dense Degree-$b$ Barrier):**
  - Across all `20` prime-order curves (`b = 6..15`), the linear positive control $T_{\text{lin}}(k) = (ak + c) \bmod p$ yields exact $\mathbb{F}_p$-MLE degree `1` (`20/20`), whereas $T_p(k) = x([k+1]P) \bmod p$ achieves exact $\mathbb{F}_p$-MLE degree $d_{\text{MLE},p} = b$ on `>= 90%` of curves (and `>= b - 1` on `100%`), with nonzero density matching $1 - 1/p$ and high-degree ($\ge \lceil b/2 \rceil$) density matching the `5`-replicate random permutation null (`|mean Z| < 2.0`) (`[pcc:unverified]`).
  - Over $\mathbb{F}_2$, both $T_{\text{lsb}}$ and $T_{\text{msb}}$ achieve ANF degree $\ge b - 1$ on `>= 90%` of curves and overall monomial density within `[0.45, 0.55]` (consistent with `0.50` uniform Boolean null) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If $d_{\text{MLE},p} \le 0.75 b$ or high-degree monomial density drops below `0.5` over $\mathbb{F}_p$ (`[pcc:unverified]`).

- **P5 (Panel 3B — Live `msolve` F4 R1CS Inversion Exponential Blowup vs Pollard $\rho$ / BSGS):**
  - Every solved `msolve` F4 R1CS instance (`b = 3..8`, `6` curves per bit-size) recovers the exact discrete logarithm `[k_rec]P == Q` (`100%` verified), while wall time and Macaulay matrix size grow super-exponentially faster than generic `O(2^{b/2})` search: OLS exponent $\alpha_{\text{R1CS}} > 1.0 > 0.50$, hitting the `1000 ms` per-call censor ceiling by `b = 6..8` while matched BSGS and Pollard $\rho$ solve `96/96` instances (`b = 3..18`) in `< 1 ms` per instance with $\alpha_{\text{BSGS}}, \alpha_{\rho} \in [0.45, 0.58]$ (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If `msolve` F4 solves all `b = 3..8` instances with fitted exponent $\alpha_{\text{R1CS}} < 0.45$ (`[pcc:unverified]`).

- **P6 (Panel 4 — Constructive Lean 4 Formalization):**
  - `lean/PrimeArithmetizationR1CS.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies in `< 15 s`, proving `>= 55` constructive theorems with `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms only (`[pcc:unverified]`).
