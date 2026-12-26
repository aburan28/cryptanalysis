# Pre-Registered Predictions (`PRIME-COMPLEX-ANALYTIC-WEIERSTRASS-P-FUNCTION-ELLIPTIC-LOG-WALL-20261225`)

All thresholds, expected ranges, and falsification gates below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: Live `O(1)` Real Elliptic Logarithm via `AGM` + Carlson `R_F` on `E(R)`):**
  - Across `24` real elliptic curves $y^2 = (x - e_1)(x - e_2)(x - e_3)$ ($e_1 > e_2 > e_3$, $e_1 + e_2 + e_3 = 0$), Gauss's `AGM` and Carlson's `R_F` converge in `< 12` iterations to `< 1e-13`, matching $\omega_1 = \pi / \operatorname{AGM}(\sqrt{e_1 - e_3}, \sqrt{e_1 - e_2}) = 2 R_F(0, e_1 - e_2, e_1 - e_3)$ on `24/24` (`100.0%`) curves (`[pcc:unverified]`).
  - Exact addition homomorphism $z(P_1 + P_2) \equiv z(P_1) + z(P_2) \pmod{\omega_1}$ holds on `2,400/2,400` (`100.0%`) random pairs with `max_err < 1e-10` (`[pcc:unverified]`).
  - Direct `O(1)` no-wraparound `E(R)` ECDLP $k = \operatorname{round}(z(Q)/z(G))$ solves `96/96` (`100.0%`) instances across $k \in [2^{11}, 2^{24}]$ (`12..24b`) with iteration OLS slope in `[-0.05, +0.05]` (`~ 0.00`), AND generic wraparound instances verify `96/96` (`100.0%`) exact $z(Q) \equiv k z(G) \pmod{\omega_1}$ (`max_err < 1e-10`) plus `100.0%` 2D Gauss-Lagrange lattice wraparound recovery (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed period check, any addition homomorphism error `>= 1e-10`, `< 96/96` exact `E(R)` solves, or iteration count `>= 12` (`[pcc:unverified]`).

- **P2 (Panel 2 — Positive Control B: Live `O(log p)` `p`-adic Formal Elliptic Logarithm on Anomalous `E(F_p)`, `#E = p`):**
  - Across `16` anomalous prime curves (`#E(F_p) = p`, `12..20b`), lifting $E, G, Q$ to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ and computing $\log_{\hat{E}}(-X/Y)$ on $[p]\tilde{G}, [p]\tilde{Q} \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ solves `64/64` (`100.0%`) exact anomalous ECDLP instances (`[k_rec]G == Q`) with `ops` OLS slope `<< 0.50` (`<= 0.15`), beating matched `W = 16` negation Pollard $\rho$ (`64/64` verified) by `> 10x` at `20b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `64/64` exact Smart solves, OLS slope `>= 0.25`, or `< 10x` ops speedup vs Pollard $\rho$ at `20b` (`[pcc:unverified]`).

- **P3 (Panel 3A — Cold `E(F_p)` Naive `R`-Lift Carlson `R_F` / Archimedean Wraparound Wall):**
  - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `N != p`, `gcd(N, p) = 1`) and `28,000` cold targets (`1,000` per curve), lifting affine $(x(Q), y(Q)) \in [0, p)^2$ to $\mathbb{R}$ yields `0/28` curves (`0/112` targets) recovering $k$, `mean |r| < 0.05` (pooled $|r| < 0.02$), `mean AUC in [0.48, 0.52]`, `mean MI_bc < 0.015` bits, and `> 99.5%` homomorphism failures across `28,000` pairs (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any cold curve recovering $k$ via $\mathbb{R}$-lift Carlson `R_F`, pooled $|r| > 0.05$, `|AUC - 0.50| > 0.03`, or `MI_bc > 0.05` bits (`[pcc:unverified]`).

- **P4 (Panel 3B — Cold `E(F_p)` Non-Anomalous Formal Elliptic Logarithm & `Z/p^2 Z` Kernel Orthogonality Wall):**
  - On the same `28` cold prime-order curves (`28,000` targets): `28,000/28,000` (`100.0%`) lifts satisfy $[N]\tilde{Q} \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ (`v_p(-X/Y) >= 1`), `28,000/28,000` (`100.0%`) fiber shifts $\tilde{Q} \mapsto \tilde{Q} + U$ ($U \in E_1$) preserve $Q \bmod p$ while shifting $\psi([N]\tilde{Q})$ by exact $+N \psi(U) \bmod p$ (arbitrary one-time pad), and the $\mathbb{Z}/p\mathbb{Z}$ formal-log ratio yields `0/28` curves (`0/112` targets) recovering $k$, `mean MI_bc < 0.015` bits, and `mean AUC in [0.48, 0.52]` (`[pcc:unverified]`).
  - Truncated degree-$15$ $\mathbb{F}_p$ formal elliptic logarithm $\log_{\hat{E}}^{(15)}(-x/y)$ fails the homomorphism identity on `> 99.9%` of `28,000` affine pairs (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any non-anomalous cold curve leaking `MI_bc > 0.05` bits or recovering $k$ from $[N]\tilde{Q}$ or $\log_{\hat{E}}^{(15)}$ (`[pcc:unverified]`).

- **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
  - `W = 16` negation Pollard $\rho$ verifies `112/112` (`100.0%`) exact cold solves across `28` curves (`12..18b`) with `OLS` slope in `[0.42, 0.58]` (`~ 0.50`) and `O(1)` RAM, while both `O(1)` `E(R)` `AGM`/Carlson and `O(log p)` Smart `p`-adic formal-log collapse to `0/112` (`0/28` curves) on cold `E(F_p)` despite `100.0%` success on their respective controls (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/WeierstrassPFunctionEllipticLogWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 140` public constructive theorems, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only (`[pcc:unverified]`).
