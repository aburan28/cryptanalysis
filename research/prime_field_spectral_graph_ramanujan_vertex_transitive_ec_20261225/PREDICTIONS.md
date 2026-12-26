# Pre-Registered Predictions (`PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement `[pcc:unverified]`.

- **P1 (Positive Control A — Exact Abelian Cayley Spectrum & Planted Community Fiedler Recovery):**
  1. Across all `16` prime orders `N in [101, 509]`, fixed-`k` (`d = 4`) `Cay(Z/NZ, {+-1, +-floor(sqrt(N))})` exhibits exact `O(1/N)` spectral-gap decay (`gap = 1 - lambda_2 / 4`, OLS slope in `log2(N)` in `[-1.25, -0.75]`, expected `~ -1.00`), while Alon–Roichman random symmetric generators (`k_pairs = ceil(2 * log2(N))`, `d = 2 * k_pairs`) keep the normalized second eigenvalue bounded away from `1` (`mean |lambda_2| / d <= 0.65`, gap `>= 0.35`, `O(log N)` rapid mixing) `[pcc:unverified]`.
  2. Across `24` planted 2-community SBM / barbell graphs (`n in [64, 256]`), exact Fiedler-vector spectral bisection achieves `24/24` (`100.0%`) exact community recovery (`accuracy = 100.0%`, `ARI = 1.0000`) with convergence-iteration OLS slope in `log2(n)` strictly `<< 0.50` (`<= 0.25`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Fixed-`k` gap OLS outside `[-1.35, -0.65]`, Alon–Roichman `mean |lambda_2|/d > 0.65`, or `< 24/24` exact Fiedler community recovery `[pcc:unverified]`.

- **P2 (Positive Control B — Live Exact Supersingular `2`-Isogeny Ramanujan Graph `X(p, 2)` Verification):**
  Across all `12` primes `p in [101, 509]` (`101, 109, 131, 157, 193, 229, 277, 313, 359, 409, 457, 509`), exact `Phi_2(X, Y) == 0` over `F_{p^2}` constructs the complete supersingular `2`-isogeny graph `X(p, 2)` satisfying exact vertex count, `3`-out-regularity, and Eichler mass formula on `12/12` primes, and its exact second eigenvalue satisfies Pizer's Ramanujan bound `|lambda_2| <= 2*sqrt(2) = 2.828427` on `12/12` (`100.0%`) primes `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed Eichler mass / vertex-count check or any prime violating `|lambda_2| <= 2*sqrt(2) + 1e-9` `[pcc:unverified]`.

- **P3 (Panel 3A — Exact Coordinate-Blindness & Vertex-Transitivity Wall on `Cay(E(F_p), S)`):**
  Across all `16` small prime-order curves `E(F_p)` (`p in [101, 509]`) with `S = {+-G, +-[m]G}` (`m = floor(sqrt(N))`):
  1. `16/16` (`100.0%`) curves exhibit exact graph isomorphism `Cay(E(F_p), S) ~= Cay(Z/NZ, {+-1, +-m})` (`0` edge mismatches) `[pcc:unverified]`.
  2. `16/16` (`100.0%`) curves exhibit exact vertex-transitivity across `100.0%` of vertices `Q in E(F_p)`: identical degree `4`, identical `t`-step return probability `max |p_t(Q, Q) - p_t(G, G)| < 1e-14` for `t = 1..8`, and identical local `r`-ball cardinalities `|B_r(Q)| == |B_r(G)|` for `r = 1..4` `[pcc:unverified]`.
  3. Global Fiedler eigenvector `v_2(Q)`, global Personalized PageRank `pi_alpha(G -> Q)`, and global effective resistance `R_eff(G, Q)` each require visiting/indexing `>= N` vertices (`OLS >= 1.00 >> 0.50` in `log2(N)`), strictly worse than `O(sqrt(N))` Pollard rho `[pcc:unverified]`.
  - *Falsification of obstruction:* Any non-constant local graph invariant (`|p_t(Q,Q) - p_t(G,G)| >= 1e-12` or `|B_r(Q)| != |B_r(G)|`) or any global spectral solver visiting `< N` vertices with OLS `< 0.50` `[pcc:unverified]`.

- **P4 (Panel 3B — Cold `E(F_p)` Local `r`-Ball Coordinate-Decorated Graph Feature Wall):**
  Across `28` cold prime-order curves (`12..18b`, `28,000` cold targets `Q = [k]G`), none of the `4` local `r`-hop (`r = 1, 2`) coordinate-decorated Cayley features (ball-1 mean `x`, ball-2 `y`-parity balance, 2-step `x`-gradient local PageRank, ball-1 neighbor Legendre sum) leak `k`: `0/28` curves significant, `mean AUC` in `[0.48, 0.52]`, `mean MI_bc <= 0.02` bits, `max |Z| < 3.5`, and `0/28` cold solves `[pcc:unverified]`.

- **P5 (Panel 4 — E2E Head-to-Head Dominance of `W = 16` Negation Pollard $\rho$):**
  Across `28` cold prime-order curves (`12..18b`), `W = 16` negation Pollard $\rho$ achieves `112/112` (`100.0%`) exact `[k_rec]G == Q` solves with OLS `ops` slope in `[0.44, 0.56]` and `O(1)` working memory (`< 2 KiB`), strictly beating the global spectral / PageRank / resistance-distance Cayley solver (`Omega(N)` ops & RAM, OLS `>= 1.00`) on `28/28` cold curves (by `> 100x` in EC ops at `18b`) and local coordinate-graph probes (`0/28` solves) `[pcc:unverified]`.

- **P6 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):**
  `lean/SpectralGraphRamanujanVertexTransitiveEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only, certifying exact Cayley vertex-transitivity automorphisms, `t`-step closed-walk & `r`-ball invariance, `d`-regular row-sum eigenvalues, `2D`-torus polynomial ball growth / diameter lower bound, global spectral `Omega(N)` floor, and `secp256k1` `>= 2^{255}` (`+128`-bit gap vs `2^{128}` Pollard $\rho$) `[pcc:unverified]`.
