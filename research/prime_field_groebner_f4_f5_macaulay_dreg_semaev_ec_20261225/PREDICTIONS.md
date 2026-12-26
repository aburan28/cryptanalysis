# Pre-Registered Predictions (`PRIME-GROEBNER-F4-F5-MACAULAY-DEGREE-OF-REGULARITY-SEMAEV-EC-20261225`)

All numeric thresholds, counts, ratios, and scaling intervals below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Live `F4`/Macaulay Linearization on Low-Degree $\mathbb{F}_p$ Systems):** Across all `48` planted multivariate polynomial systems over `16` primes (`12..20b`: `24` 2-variable quadratic/cubic + `24` 3-variable quadratic/bilinear), the zero-dep Rust `grevlex` Macaulay matrix engine recovers the exact unique planted root in **`48/48` (`100.0%`)** systems at $D = d_{\text{reg}} \in \{3, 4\}$ with zero evaluation residuals. Because $n$ and $d_{\text{reg}}$ are constant independent of $p$, the OLS log-log slope of `sparse_fmuls` vs $\log_2(p)$ falls in `[-0.05, +0.05]` (`~ 0.00 << 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed root recovery (`< 48/48`) or OLS `sparse_fmuls` slope `>= 0.10` `[pcc:unverified]`.

- **P2 (Positive Control B — Live $\mathbb{F}_2$ Field-Equation $x_i^2 - x_i = 0$ Multilinear Cap & $d_{\text{reg}}$ Collapse):** Across all `32` planted quadratic systems over $\mathbb{F}_2$ ($n \in \{3, 4, 5, 6\}$, `8` systems per $n$) augmented with $x_i^2 - x_i = 0$, the Macaulay engine recovers **`32/32` (`100.0%`)** exact roots at $D \le 3$ in BOTH explicit unquotiented $M_D$ and multilinear-quotient $M_D^{\text{ml}}$, with `100.0%` exact solution parity and multilinear column count strictly capped at $\le 2^n$ (`8, 15, 26, 42 <= 8, 16, 32, 64` for $n = 3, 4, 5, 6$) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed root recovery (`< 32/32`), any solving degree `> 3`, or any multilinear column count `> 2^n` `[pcc:unverified]`.

- **P3A (Live Prime-Field Semaev $S_3 + \Phi_B(x_i) = 0$ Macaulay $d_{\text{reg}}$ & Column/Op Explosion Wall):** Across all `16` small prime-order curves ($p \in [41, 251]$, $B \in \{3, 4, 5, 6, 7\}$):
  - **`16/16` (`100.0%`)** have ZERO factor-base entries and ZERO degree drops in $M_D$ for all $D < B$;
  - **`16/16` (`100.0%`)** exhibit their first degree drop below $\min(4, B)$ only at $D = 2B - 1$ and recover the exact univariate quadratic eliminant $(x_2 - b_0)(x_2 - b_1) = 0$ (nullity `2`) at exact solving degree **$D_{\text{sol}} = 2B + 1 > 2B$** (`0` curves solve at $D \le 2B$, where nullity remains `3` for both planted and empty targets!);
  - Exact Macaulay column count at $D_{\text{sol}}$ equals $\binom{2 + 2B + 1}{2} = (2B + 3)(B + 1) > 2B^2$ (`36, 55, 78, 105, 136` for $B = 3, 4, 5, 6, 7$);
  - Live `sparse_fmuls` scales in $\log_2(B)$ with OLS slope in `[3.70, 4.40]` (`Omega(B^4)`), live `dense_fmuls` in `[4.10, 4.90]`, and full dense Gaussian elimination (`Rows * Cols^2 / 3`) in `[4.40, 5.20]` (climbing asymptotically toward `6.00` as $B \to \infty$, i.e. $\Omega(B^6)$) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If any curve solves at $D_{\text{sol}} < 2B$ or exhibits a degree drop at $D < B$ `[pcc:unverified]`.

- **P3B (Cold Prime-Order $E(\mathbb{F}_p)$ Non-Degenerate $S_3$ & Universal $m \ge 3$ Macaulay Exponent Wall):** Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`) and `28,000` cold targets $Q = [k]G$:
  - **`28,000/28,000` (`100.0%`)** have exact leading term $x_1^2 x_2^2$ ($\deg_{x_1} = \deg_{x_2} = 2$), $c_1(x_Q) = -4 y_Q^2 \ne 0$, and exact squarefree cubic discriminant $\Delta_{x_1}(x_2) \equiv 16 y_Q^2(x_2^3 + A x_2 + b_E)$ (`0` degenerate factorizations);
  - **`28/28` (`100.0%`)** curves have exact minimal factor-base defining degree $\deg(\Phi_B) = B$ at $B = \lceil N^{1/3} \rceil$ (`0` degree drops);
  - At $d_{\text{reg}}(m, B) = (m - 1)(B - 1) + 2^{m-2}$ and $B = \lceil N^{1/m} \rceil$ across `12..18b`:
    - $m = 3$: finite-$N$ OLS `cols` slope in `[0.62, 0.70]` (asymptotic `2/3 = 0.6667`), `sparse_la` (`Cols^2`) in `[1.24, 1.40]` (asymptotic `4/3 = 1.3333`), `dense_la` (`Cols^3`) in `[1.86, 2.10]` (asymptotic `2.0000`);
    - $m = 4$: finite-$N$ OLS `cols` slope in `[0.65, 0.78]` (asymptotic `3/4 = 0.7500`), `sparse_la` in `[1.30, 1.56]` (asymptotic `3/2 = 1.5000`);
    - $m = 5$: finite-$N$ OLS `cols` slope in `[0.58, 0.82]` (asymptotic `4/5 = 0.8000`), `sparse_la` in `[1.16, 1.64]` (asymptotic `8/5 = 1.6000`);
  - **`0/28`** cold curves have Macaulay `sparse_la` or `dense_la` faster than matched `W = 16` Pollard rho (`[pcc:unverified]`).

- **P4 (E2E Head-to-Head Benchmarks — `W = 16` Negation Pollard Rho vs `F4`/Macaulay):** Across all `28` cold curves (`12..18b`), `W = 16` cycle-free negation Pollard rho verifies **`112/112` (`100.0%`)** exact `[k_rec]G == Q` solves with OLS `ops30` slope in `[0.44, 0.56]` and $O(1)$ working memory (`< 2 KiB`), strictly beating `F4`/Macaulay `S_3 + Phi_B` (`m = 3, 4, 5`) on **`28/28` (`100.0%`)** cold curves and outperforming `m = 3` sparse `F4` by `> 1,000x` (and `m = 4` by `> 50,000x`) at `18b` (`[pcc:unverified]`).

- **P5 (Zero-Dependency Core Lean 4 Formalization):** `lean/GroebnerF4F5MacaulayDregSemaevEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 150`** public constructive theorems, `0 sorry`, `0` custom axioms (`[propext, Quot.sound]` only), formally certifying Macaulay binomial column lower bounds, $\deg(\Phi_B) \ge B$ minimality, the universal $m \ge 3$ exponent wall, $S_3$ discriminant non-squareness, the $\mathbb{F}_2$ multilinear cap contrast, and concrete `secp256k1` (`m = 3, 4, 5`) security walls (`Cols >= 2^{173}`, sparse `F4 >= 2^{346}`, `+218` bits worse than `2^{128}` rho) (`[pcc:unverified]`).
