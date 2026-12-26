# Predictions — Prime-Field Volcano O-Ideal Norm & Elliptic AG Code Study

Frozen before code or execution: 2026-12-25. Study `PRIME-VOLCANO-NORM-AG-CODE-20261225`.
All predictions and falsification thresholds carry `[pcc:unverified]`.

## Arm A — Small-`|D|` Isogeny-Volcano `O`-Ideal Norm Decomposition

- **P1 (Exact `O`-Ideal Norm Floor & `sqrt(N)` Scaling `[pcc:unverified]`):**
  Across all small CM discriminants `|D| in {3, 4, 7, 8, 11, 19, 20}` and `14..22b` prime-order curves, exact 2D Gauss-Lagrange reduction on `L_N` achieves exact algebraic norm `min Q_D(v) = N` on maximal principal ideals (`100%` of maximal crater cells) and OLS log-log scaling slope of Euclidean shortest-vector norm `||v_1||_2` and 2D Babai CVP residual norm `||e_k||_2` vs `N` inside `[0.45, 0.55]` (theoretical `0.50`).
  *Falsifier:* Any maximal crater cell with `0 < Q_D(v) < N` or OLS slope `< 0.45` would falsify the rank-2 `sqrt(N)` lower bound `[pcc:unverified]`.

- **P2 (`100%` Higher-Rank Collapse for `r in {3, 4}` Commuting Endomorphisms `[pcc:unverified]`):**
  For every curve and `r in {3, 4}` commuting endomorphisms `phi_1, ..., phi_r in End(E)`, exact LLL reduction on `L_N^{(r)}` yields exactly `r - 2` basis vectors in `ker(Phi)` (exact `0`-relations in `End(E)` whose norms are `O(1)` and independent of `N`), while the first non-kernel vector and Babai CVP norm remain `Theta(sqrt(N))` with OLS log-log slope in `[0.45, 0.55]`.
  *Falsifier:* Any `r >= 3` lift achieving fewer than `r - 2` kernel vectors or non-kernel scaling slope `< 0.45` (approaching `1/r`) would falsify rank-2 collapse `[pcc:unverified]`.

- **P3 (Volcano Floor Vélu `3`-Isogeny & `O^*`-Orbit Constant-Factor Only `[pcc:unverified]`):**
  Explicit Vélu `3`-isogenies from crater `E_0` (`D_K in {-3, -4}`) to floor `E_1` (`D in {-27, -36}`) preserve prime order `N` and satisfy `phi_hat(phi(P)) = [3] P` (`100%` exact), while `O^*`-orbit-reduced Pollard rho reduces `ops30` only by constant factor `sqrt(|O^*|)` (`~2.45x` at `D = -3`, `~2.0x` at `D = -4`, `~1.41x` at `|D| >= 7` / generic) with OLS scaling exponent vs `N` remaining in `[0.45, 0.55]` (matched to generic cycle-free Pollard rho, zero sub-rho exponent shift).
  *Falsifier:* Any volcano or small-`|D|` family whose `ops30` scaling exponent vs `N` drops below `0.45` `[pcc:unverified]`.

- **P4 (`O`-Ideal Norm-`<= B` Factor Base `F_O(B)` Scaling `[pcc:unverified]`):**
  The `O`-norm ball size satisfies `|F_O(B)| = Theta(B / sqrt(|D|))`, and meet-in-the-middle search over `F_O(B)` at optimal `B ~ sqrt(N)` exhibits `ops30` scaling exponent in `[0.45, 0.55]` (no sub-rho gain over matched cycle-free Pollard rho).
  *Falsifier:* `F_O(B)` search achieving `ops30` scaling exponent `< 0.45` `[pcc:unverified]`.

## Arm B — Riemann-Roch `L(mO)` & Elliptic AG Goppa Code `C_L(D, mO)` Decoding

- **P5 (Positive Control — `100%` Exact Polynomial-Time AG Syndrome Recovery `[pcc:unverified]`):**
  On planted weight-`t` error syndromes `s = H e` in `C_Omega(D, mO)` with `t = floor((m - 2)/2)` across `b in {12, 14, 16, 18, 20}` and `m in {4, 6, 8, 12}`, the exact `F_p` error-locator decoder achieves `100%` (`30/30` per cell) exact support and error-value recovery with `O(m^3 + n m)` cost independent of `N`.
  *Falsifier:* Any recovery rate `< 100%` on planted non-degenerate syndromes indicates an instrument bug `[pcc:unverified]`.

- **P6 (Zero Survival Below Distance Threshold `t <= m - 2` on Real ECDLP Targets `[pcc:unverified]`):**
  For real ECDLP targets `Q = [k] G not in D`, feeding `s(Q)` or `s(-Q)` into the AG syndrome decoder yields `0%` (`0` recovered relations) across all `(b, m)` cells, and exact rank testing over subsets of size `t <= m - 2` yields `0%` existence of weight-`t` solutions `H e = s(-Q)` (exact `d_perp >= m` obstruction).
  *Falsifier:* Any target `Q not in D` admitting a weight-`t <= m - 2` solution to `H e = s(-Q)` or recovered by the AG syndrome decoder `[pcc:unverified]`.

- **P7 (Exact Abel-Jacobi Equivalence at `t = m - 1` & Non-Homomorphism Collapse at `t = m` `[pcc:unverified]`):**
  At `t = m - 1`, `rank(H_{S union {-Q}}) < m` holds for `100%` of planted weight-`(m-1)` group relations `sum_{P in S} P = Q` and `0%` of non-relation subsets, while the error-locator key equation has `m - (t + 1) = 0` constraints (zero polynomial-time syndrome decodability). At `t = m`, `H_S e_S = s(-Q)` succeeds with rate `>= 99%` on random `m`-subsets, yet the resulting `F_p` coefficients satisfy `sum [e_i] P_i = Q` at chance rate `<= O(1/N)` (`< 1%` across `12..20b`).
  *Falsifier:* Any `t = m` interpolation solution achieving group-law hit rate significantly above `1/N`, or any `t = m - 1` relation recovered without subset search `[pcc:unverified]`.

- **P8 (End-to-End AG Relation Discovery vs Matched Cycle-Free Pollard Rho `[pcc:unverified]`):**
  Across `b in {14, 16, 18, 20}`, AG-rank subset search for `t = m - 1` relations exhibits `ops30` scaling exponent `>= 0.50` (specifically `>= 0.85` for direct rank-check subset search and `>= 0.45` even with birthday pairing) and higher `ops30` and wall time than matched cycle-free Pollard rho (ratio `> 1.0x`), offering zero sub-rho advantage.
  *Falsifier:* Any AG relation-discovery variant achieving both `ops30` scaling slope `< 0.45` and ratio `< 1.0` against matched cycle-free Pollard rho `[pcc:unverified]`.
