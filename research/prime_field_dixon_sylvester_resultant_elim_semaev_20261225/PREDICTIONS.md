# Pre-Registered Predictions (`PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225`)

All quantitative predictions and falsification thresholds below are frozen before implementation and measurement `[pcc:unverified]`.

- **P1 (Panel 1 — Positive Control A: Exact Sylvester & Bézout Elimination):**
  - Across all `48/48` random bivariate systems of bidegrees `(2,2)`, `(3,3)`, `(4,4)` over `16` primes (`12..18b`), exact Sylvester and Bézout resultant elimination recover `48/48` (`100.0%`) planted common roots with `48/48` (`100.0%`) Sylvester–Bézout agreement up to nonzero scalar and OLS $\log_2(\text{ops})$ vs $\log_2(p)$ slope $\alpha \in [-0.10, +0.15] \ll 0.50$ `[pcc:unverified]`.
  - Across all `24/24` prime-order curves (`12..18b`), exact $S_3$ Sylvester elimination recovers `24/24` (`100.0%`) `[2]P = Q` and `24/24` (`100.0%`) `[3]P = Q` exact $x$-coordinates `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed root recovery or Sylvester–Bézout disagreement `[pcc:unverified]`.

- **P2 (Panel 2 — Positive Control B: Exact Dixon Resultant & Semaev $S_4$ Construction):**
  - Across all `24/24` structured 3-polynomial bivariate systems, the exact 2-variable Dixon resultant $\det(\Delta(z))$ recovers `24/24` (`100.0%`) planted parameter roots $z^*$ (and common $(x^*, y^*)$) with OLS slope $\alpha \in [-0.10, +0.15] \ll 0.50$ `[pcc:unverified]`.
  - Exact `4x4` Sylvester elimination $S_4 = \operatorname{Res}_t(S_3, S_3)$ vanishes on `1,600/1,600` (`100.0%`) true 4-tuples $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$ across `16` prime-order curves (`12..18b`), matches closed-form expansion `100.0%`, has exact partial degree `4` on `16/16` curves, and vanishes at random-null rate `< 0.5%` on `1,600` false 4-tuples `[pcc:unverified]`.

- **P3 (Panel 3A — Prime-Field Factor-Base Defining-Polynomial & Resultant Degree Blowup Wall):**
  - On all `16/16` small prime-order curves ($p \in [101, 509]$, $B \in [\lceil p^{1/3} \rceil, \lceil p^{1/2} \rceil]$), the factor-base Vandermonde matrix has full rank $B$ (`0` degree-$< B$ annihilators), Sylvester dimension equals `2 + B`, Bézout dimension equals `B`, exact $S_3$ univariate eliminant degree equals `2*B` (`16/16`, `0` degree drops), Sylvester == Bézout holds `16/16`, and exact $S_4$ two-step resultant degree equals `4*B^2` ($\ge 4 p^{2/3}$ at $B = \lceil p^{1/3} \rceil$, `16/16`, `0` degree drops) `[pcc:unverified]`.
  - For all $m \ge 3$ at $B = N^{1/m}$, the universal resultant degree $2^{m-2} B^{m-1} = 2^{m-2} N^{(m-1)/m}$ strictly exceeds $N^{1/2}$ (minimum exponent $2/3$ at $m = 3$, rising toward $1$; on `secp256k1`, $\ge 2^{171.6}$ at $m = 3$, $\ge 2^{194}$ at $m = 4$, $\ge 2^{207.8}$ at $m = 5$) `[pcc:unverified]`.
  - *Falsification of null / positive lead:* If any prime-field factor base admits a nonzero defining polynomial of degree $< B$, or any generic $S_3$/$S_4$ resultant experiences systematic degree collapse below $2B$ / $4B^2$ `[pcc:unverified]`.

- **P4 (Panel 3B — Cold Prime-Order Smoothness & Resultant Work Wall):**
  - Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`), pooled `obs/exp` relation yields lie in `[0.90, 1.10]` for both $S_3$ ($B = \lceil p^{1/3} \rceil$) and $S_4$ ($B = \lceil p^{1/4} \rceil$), with `0/28` curves exhibiting anomalous smoothness ($|Z| \ge 3.5$) or resultant degree drop, while single-relation resultant-degree work scales with OLS slope $\alpha \in [0.60, 0.85] \gg 0.50$ and full-$B$ relation-collection resultant work scales with $\alpha \ge 0.90 \gg 0.50$ `[pcc:unverified]`.
  - *Falsification of null / positive lead:* If pooled `obs/exp > 1.5` or resultant-elimination work achieves OLS slope $\alpha < 0.45$ `[pcc:unverified]`.

- **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
  - Cycle-free $W = 16$ negation Pollard $\rho$ verifies `112/112` (`100.0%`) cold solves across `28` curves (`12..18b`) with $O(1)$ RAM and OLS slope $\alpha_{\rho} \in [0.43, 0.58]$, while live verified `S_3` E2E (`28/28` verified) and `S_4` resultant engines scale with OLS slope $\ge 0.67\text{--}1.00+$ (exact Sylvester ops $\alpha > 1.50$), losing to Pollard $\rho$ on `28/28` cold curves and by `> 100x` in resultant ops at `18b` `[pcc:unverified]`.

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/DixonSylvesterResultantSemaevEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies in `< 15 s`, proving `>= 140` public constructive theorems with `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
