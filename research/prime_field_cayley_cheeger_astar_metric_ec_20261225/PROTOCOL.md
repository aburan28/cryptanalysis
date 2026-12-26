# Protocol: Wave 97A — Cayley-Graph Cheeger Conductance, Min-Cut Bisection, `A*` Heuristic Search, & `ALT` Metric Distortion vs Prime-Order `E(F_p)` (`PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225`)

- **Study ID:** `PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225`
- **Experiment ID:** `EXP-PCAY-001`
- **Date Frozen:** `2026-12-25`
- **Branch:** `research/prime-cayley-cheeger-astar-metric-ec-20261225`
- **Seed Manifest:** `research/prime_field_cayley_cheeger_astar_metric_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Question

Can classical graph algorithms — `A*` heuristic shortest-path search, `16`-landmark triangulation (`ALT`), Cheeger spectral Fiedler bisection / min-cut community detection, or low-diameter Cayley-graph traversal on `Cay(E(F_p), S)` with `S = {+/- [2^j]G}` (`diam <= ceil(log2 N) / 2 + 1`) — locate a short path from `O` (or `G`) to `Q = [k]G` in sub-rho (`< O(sqrt(N))`) node expansions on cold prime-order `E(F_p)` `[pcc:unverified]`?

## 2. Five Experimental & Formal Panels

### 2.1 Panel 1 — Positive Control A: `2D` Torus Grid `(Z/mZ)^2` `A*` Heuristic & Cheeger Bottleneck
- **Ensemble:** `16` `4`-regular `2D` torus grids `(Z/mZ)^2` for `m in {16, 20, 24, 30, 36, 44, 52, 64, 80, 96, 112, 128, 160, 192, 224, 256}` (`N = m^2 in [256, 65536]`).
- **Shortest-Path `A*` vs Unidirectional BFS:** Run `4` deterministic non-trivial queries per torus (`64` queries total). Verify exact toroidal Manhattan `A*` (`h(u) = d_1(u, t)` with `(f, h)` tie-breaking) recovers `64/64` (`100.0%`) exact shortest paths, scaling at `O(m) = O(sqrt(N))` (`OLS ~ 0.50`) vs `O(N)` unidirectional BFS (`OLS ~ 1.00`), yielding `> 100x` speedup at `N = 65,536` `[pcc:unverified]`.
- **Spectral Fiedler Bisection & Cheeger Sweep Cut:** Verify exact Fiedler eigenvalue `lambda_2 = 2 + 2 cos(2 pi / m)`, exact normalized spectral gap `(4 - lambda_2) / 4`, and exact Fiedler sweep-cut conductance `Phi_sweep = 1 / m -> 0` (`OLS = -0.5000` vs `log2 N`, `0` Cheeger inequality violations across `16/16` tori) `[pcc:unverified]`.

### 2.2 Panel 2 — Positive Control B: Exact Low-Diameter `Cay(E(F_p), {+/- [2^j]G})` Bidirectional-BFS `MITM`
- **Ensemble:** `16` prime-order curves across `8b..14b` (`[8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 12, 13, 13, 14, 14, 14]`), avoiding Fermat primes `2^a + 1` so `S = {+/- [2^j]G : 0 <= j < m}` (`m = bit_len(N)`) forms a simple `2m`-regular undirected Cayley graph.
- **Exact Diameter & Search Paradox:**
  1. Compute exact diameter `diam(Cay(E(F_p), S))` via full BFS from `O`, verifying `diam <= ceil(log2 N) / 2 + 1` (`<= 8` hops at `14b`) `[pcc:unverified]`.
  2. Across `4` targets per curve (`64` targets total), compare live **unidirectional BFS** (`OLS ~ 1.00`, visiting `Theta(N)` nodes) vs balanced **bidirectional BFS (`MITM`)** (`64/64` verified `[k_rec]G == Q` recovery at `OLS ~ 0.50`, visiting `Theta(sqrt(N))` nodes and storing `Theta(sqrt(N))` vertices in RAM) `[pcc:unverified]`.

### 2.3 Panel 3 — Core Prime-Field Cold `E(F_p)` High-Conductance Expander & Metric-Distortion Wall
- **3A. High Cheeger Conductance & Zero Community Bottlenecks (`16` Prime-Order Curves `8b..11b`, `4` per bit-size):**
  - Compute exact Cayley character eigenvalues `lambda_r = 2 * sum_{j=0}^{m-1} cos(2 pi r * 2^j / N)` for `r = 0..N-1` (checking exact eigenvector residual `||A v - lambda_2 v||_inf < 1e-10`), exact normalized spectral gap `(d - lambda_2) / d`, exact Cheeger lower bound `Phi_lb = (d - lambda_2) / (2d)`, and exact Fiedler sweep-cut conductance `Phi_sweep` and edge-expansion `h_sweep = d * Phi_sweep` across `16/16` curves `[pcc:unverified]`.
  - Contrast both `S_pow2 = {+/- [2^j]G}` and matched `d = 2m` random-generator Cayley graphs `S_rand` against the `2D` torus `O(N^{-1/2})` bottleneck wall.
- **3B. Maximal Metric Distortion & Zero `A*` / `ALT` Landmark-Triangulation Correlation (`28` Cold Curves `12b..18b`, `28,000` Pairs):**
  - Across `28` cold prime-order curves (`4` per bit-size `12b..18b`, `1,000` random `(P, Q)` pairs per curve = `28,000` pairs), compute exact true Cayley graph distance `dist_{Cay}(P, Q)` (verified `<= wt_{NAF}` on all `28,000` pairs) and evaluate `4` candidate heuristics:
    1. `|x(P) - x(Q)| mod p` (circular distance `min(|x(P) - x(Q)|, p - |x(P) - x(Q)|) / p`),
    2. `popcount(x(P) xor x(Q))`,
    3. `|y(P) - y(Q)| mod p` (circular distance `min(|y(P) - y(Q)|, p - |y(P) - y(Q)|) / p`),
    4. `16`-landmark `ALT` triangulation `max_{0 <= j < 16} | d_x(P, L_j) - d_x(Q, L_j) |`.
  - Report pooled Pearson `r`, ROC `AUC` (short-distance discrimination `dist < median`), Miller–Madow bias-corrected `MI_bc` (bits), and metric distortion ratio against the `2D` torus control (`r = 1.0000`, `AUC = 1.0000`, distortion `1.000`) `[pcc:unverified]`.
- **3C. Live Greedy / `A*` Coordinate-Heuristic & `ALT` Landmark Probe Failure (`28` Cold Curves `12b..18b`):**
  - Run live best-first `A*` (`f = g + h`) on `Cay(E(F_p), S)` with Montgomery batch inversion across `4` cold targets per curve (`112` targets) using (i) `h_dx` and (ii) `16`-landmark `h_alt16`, capped at `4 * ceil(sqrt(N))` popped node expansions per target. Record curve-level sub-rho solve rate (`0/28` expected), per-target cap hits, and EC group ops vs `4 * ceil(sqrt(N))` `[pcc:unverified]`.

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Torus `A*` & Bidir-BFS Controls)
Compare five live benchmark arms with `100%` exact solution checking `[pcc:unverified]`:
1. `torus_2d_astar_control` (`16/16` grids, `64/64` exact shortest paths, `OLS ~ 0.50` vs `1.00` BFS),
2. `cayley_ec_bidir_bfs_mitm` (`16/16` curves, `64/64` verified `[k_rec]G == Q`, `OLS ~ 0.50`, `O(sqrt(N))` RAM),
3. `cold_ec_pollard_rho_w16_neg` (`28` cold curves x `4` seeds = `112/112` verified `[k_rec]G == Q`, `W = 16` cycle-free negation-map walk, `OLS ~ 0.50`, `O(1)` RAM),
4. `cold_ec_astar_coord_probe` (`0/28` cold sub-rho curve solves),
5. `cold_ec_landmark_alt_probe` (`0/28` cold sub-rho curve solves).

### 2.5 Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/CayleyGraphCheegerAstarMetricEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`.
- Core theorem blocks:
  1. Exact Cayley graph vertex-transitivity, translation invariance, and symmetric generator closure.
  2. Exact binary-power Cayley logarithmic diameter bound (`k < 2^m` as sum of `<= m` powers of `2`).
  3. Exact bidirectional ball-intersection / AM-GM lower bound (`|B_G| * |B_Q| >= N -> (|B_G| + |B_Q|)^2 >= 4 * N`) and unidirectional blind search pigeonhole floor.
  4. `2D` torus Manhattan metric axioms, `A*` admissibility / consistency, `ALT` landmark triangle inequality, and metric-distortion obstruction.
  5. Discrete Cheeger edge-boundary / conductance inequalities, `2D` torus `1/m` bottleneck theorem, and `2^{256}` `secp256k1` certification.

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen in Commit 1 and never modified.
- Any failed shortest-path verification in Panel 1, failed `[k_rec]G == Q` verification in Panel 2 or Panel 4, Cheeger inequality violation in Panel 1 or Panel 3A, or `dist_{Cay} > wt_{NAF}` violation in Panel 3B invalidates the study.
- Every empirical number, count, ratio, exponent, and finding carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.
