# Protocol: Spectral Graph Algorithms, Ramanujan Expanders & Vertex-Transitivity Wall on Prime-Order `E(F_p)`

**Campaign Slug:** `PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225`  
**Experiment ID:** `EXP-PRAM-001`  
**Wave:** `103D`  
**Branch:** `research/prime-spectral-graph-ramanujan-vertex-transitive-ec-20261225`

## 1. Scientific Question
Graph-theoretic and spectral algorithms achieve rapid mixing, optimal expansion, and exact global structure recovery across several classes of structured graphs:
1. **Alon–Roichman Cayley Expanders:** Adding `O(log N)` random symmetric generators to any finite group `G` of order `N` produces an expander graph with constant spectral gap `1 - |lambda_2|/d = Omega(1)` and `O(log N)` mixing time.
2. **Supersingular `2`-Isogeny Ramanujan Graphs `X(p, 2)`:** By Pizer's Theorem, the `3`-regular supersingular `2`-isogeny graph over `F_{p^2}` satisfies the optimal Ramanujan spectral bound `|lambda_2| <= 2*sqrt(2) = 2.828427`.
3. **Spectral Clustering / Fiedler Bisection:** On graphs with planted community bottlenecks (stochastic block models, barbell graphs), the Fiedler eigenvector `v_2` of the graph Laplacian `L = D - A` recovers the hidden partition in polynomial time.

By contrast, on a cold prime-order elliptic curve `E(F_p)` of order `N`, any Cayley graph `Cay(E(F_p), S)` built from known group multiples `S = {[s]G}` is **vertex-transitive** (every group translation `P |-> P + Q` is an exact graph automorphism), and for fixed-`k` generator sets such as `S = {+-G, +-[m]G}` (`m = floor(sqrt(N))`) it is isomorphic to the `2D` discrete torus `Cay(Z/NZ, {+-1, +-m})`, a **non-expander** whose normalized spectral gap decays as `O(1/N)`.

This study methodically tests and formally proves **why** neither spectral clustering (Fiedler vector `v_2`), Personalized PageRank, heat-kernel diffusion, effective resistance `R_eff`, nor local `r`-ball coordinate-decorated graph features on `Cay(E(F_p), S)` yield any sub-rho (`< O(sqrt(N))`) shortcut on cold prime-order `E(F_p)`.

## 2. Five-Panel Experimental Architecture

### Panel 1: Positive Control A — Exact Abelian Cayley Spectrum & Planted Community Fiedler Recovery
- **Abelian Cayley Spectrum (`16` prime orders `N in [101, 509]`):**
  - Exact zero-dependency Rust DFT evaluator `lambda_r = sum_{s in S} cos(2*pi*r*s / N)` (`r = 0..N-1`), cross-checked against live sparse Lanczos/power iteration on explicit adjacency lists (`max err < 1e-9`).
  - **Fixed-`k` (`d = 4`) `S = {+-1, +-floor(sqrt(N))}`:** Measure exact `lambda_2`, spectral gap `1 - lambda_2/4`, and OLS slope of `log2(gap)` vs `log2(N)` (verifying `O(1/N)` non-expander decay, slope `~ -1.00`).
  - **Alon–Roichman (`k_pairs = ceil(2*log2(N))`, `d = 2*k_pairs`):** Measure exact `max_{r!=0} |lambda_r| / d`, verifying bounded expansion (`mean <= 0.65`) and `O(log N)` mixing time.
- **Planted 2-Community Fiedler Bisection (`24` instances, `n in [64, 256]`):**
  - `12` deterministic 2-community SBM graphs + `12` 2-community barbell/bridge graphs.
  - Extract the exact Fiedler eigenvector `v_2` of `L = D - A` via deflated shifted power iteration on `1^perp` (`||L v_2 - lambda_2 v_2||_2 < 1e-9`), bisect by `sign(v_2)`, and compute exact accuracy, ARI, and convergence-iteration OLS slope vs `log2(n)`.

### Panel 2: Positive Control B — Live Exact Supersingular `2`-Isogeny Ramanujan Graph `X(p, 2)`
- Across `12` primes `p in [101, 509]` (`101, 109, 131, 157, 193, 229, 277, 313, 359, 409, 457, 509`):
  - Exact `F_{p^2}` field arithmetic (`F_p[i]/(i^2 - nonresidue)`).
  - Locate an exact supersingular seed `j_0 in F_{p^2}` (`j = 1728` when `p == 3 mod 4`, `j = 0` when `p == 2 mod 3`, or exact root of Hasse polynomial `H_p(t)` via Cantor–Zassenhaus over `F_{p^2}` when `p == 1 mod 12`).
  - Expand the entire connected component of `X(p, 2)` via exact roots (with multiplicity) of the classical modular polynomial `Phi_2(j, Y) == 0` over `F_{p^2}`.
  - Verify exact vertex count `|V| = floor(p/12) + [p%4==3] + [p%3==2]`, exact `3`-out-regularity, exact Eichler mass `sum_u (1/|Aut(E_u)|) = (p-1)/24`, and exact symmetrization `S = W^{1/2} A W^{-1/2}` (`S == S^T`).
  - Compute exact eigenvalues of `S` (orthogonalized Lanczos/power iteration on `w^{1/2, perp}` cross-checked against exact Jacobi symmetric eigendecomposition) and verify Pizer's Ramanujan bound `|lambda_2| <= 2*sqrt(2) = 2.828427124746`.

### Panel 3A: Exact Coordinate-Blindness & Vertex-Transitivity Wall on `Cay(E(F_p), S)`
- Across `16` small prime-order curves `E(F_p)` (`p in [101, 509]`, prime order `N = #E(F_p)`), with `m = floor(sqrt(N))` and `S = {+-G, +-[m]G}`:
  - Build `Cay(E(F_p), S)` directly via elliptic curve point addition and verify `100.0%` exact adjacency isomorphism to `Cay(Z/NZ, {+-1, +-m})`.
  - Verify exact vertex-transitivity across all `N` vertices `Q in E(F_p)`:
    - Degree `deg(Q) == 4` for all `N` vertices.
    - Exact `t`-step return probability `p_t(Q, Q)` (`t = 1..8`) via matrix powers `P^t` (`P = A/4`): verify `max_{Q, t} |p_t(Q, Q) - p_t(G, G)| < 1e-14`.
    - Exact local `r`-ball sizes `|B_r(Q)|` (`r = 1..4`): verify `|B_r(Q)| == |B_r(G)|` for all `N` vertices.
  - Measure exact global Fiedler eigenvector `v_2(Q)`, global Personalized PageRank `pi_alpha(G -> Q)` (`alpha = 0.15`), and global effective resistance `R_eff(G, Q)` (via exact Laplacian pseudoinverse `L^+`), recording vertex visits, group ops, linear-algebra flops, and memory vs `N` (`OLS >= 1.00 >> 0.50`).

### Panel 3B: Cold `E(F_p)` Local `r`-Ball Coordinate-Decorated Graph Feature Wall
- Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` curves per bit-length), `1,000` cold random targets `Q = [k]G` per curve (`28,000` cold targets total):
  - Evaluate `4` local `r`-hop (`r = 1, 2`) coordinate-decorated graph features on `Cay(E(F_p), S)` around `Q`:
    1. `f1_ball1_mean_x`: mean normalized `x`-coordinate over `B_1(Q)`.
    2. `f2_ball2_y_parity`: mean `y mod 2` balance over `B_2(Q)`.
    3. `f3_local_x_grad_pr`: 2-step `x`-gradient-weighted local PageRank expectation starting at `Q`.
    4. `f4_ball1_legendre`: sum of quadratic-character Legendre symbols `((x(R) mod p)/p)` over the `4` neighbors `R` of `Q`.
  - Evaluate exact ROC AUC (against `k_lsb` and `k_msb`), standardized Mann–Whitney `Z`, Miller–Madow bias-corrected mutual information `MI_bc` (4x4 quantile contingency table), and cold solve rate (`0/28`).

### Panel 4: E2E Head-to-Head Benchmarks (`28` Cold Curves `12..18b`)
- Compare on the same `28` cold curves (`12..18b`):
  1. **`W = 16` Negation Pollard $\rho$:** `4` cold targets per curve (`112` solves total), verified `[k_rec]G == Q`, measuring EC ops, wall time, OLS slope in `log2(N)`, and working RAM (`< 2 KiB`).
  2. **Global Spectral / PageRank / Resistance Cayley Solver:** Live full-graph `Cay(E(F_p), S)` construction (`N` vertices, `4N` directed edges) + Personalized PageRank / Fiedler sweep on all `28` cold curves (`12..18b`), measuring exact EC ops (`>= N`), spectral flops, RAM (`Omega(N)`), OLS slope (`>= 1.00`), and curve-by-curve ratio vs `W = 16` Pollard $\rho$.
  3. **Local `r`-Ball Coordinate-Decorated Graph Probes:** `0/28` cold solves.

### Panel 5: Zero-Dependency Core Lean 4 Formalization
- `lean/SpectralGraphRamanujanVertexTransitiveEcWall.lean` targeting `leanprover/lean4:v4.34.1`, zero external dependencies (no Mathlib), `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.

## 3. Reproducibility, Verification & Invalidation Rules
- All PRNG draws are strictly derived from `SEEDS.json` (`splitmix64-v1`).
- Native Rust implementation uses `#![forbid(unsafe_code)]`, zero external crate dependencies, `cargo clippy --all-targets -- -D warnings` (`0` warnings), and completes `benchrec` in `< 20 s` on a clean git working tree (`commit_dirty: false`).
- All outputs are verified via `otto_lab/check_wave103d.py` (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md`) and `tools/prepush_research_gate.py --base origin/main`.
- Any failure of a positive control, any `Cay(E(F_p), S)` isomorphism mismatch, any failed `[k_rec]G == Q` verification, or any Lean `sorry` / custom axiom invalidates the run.
