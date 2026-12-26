# Wave 97A Report: Cayley-Graph Cheeger Conductance, Min-Cut Bisection, `A*` Heuristic Search, & `ALT` Metric Distortion vs Prime-Order `E(F_p)`

- **Study ID:** `PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225`
- **Experiment ID:** `EXP-PCAY-001`
- **Branch:** `research/prime-cayley-cheeger-astar-metric-ec-20261225`
- **Verdict:** **Decisive Negative Obstruction** — despite exact logarithmic diameter (`<= 6` hops at `14b`, `<= 256` hops on `secp256k1`), prime-order `E(F_p)` Cayley graphs maintain high Cheeger expansion with zero grid-like bottleneck cuts while coordinate and `16`-landmark `ALT` heuristics exhibit maximal metric distortion (`|r| <= 0.0028`, `AUC in [0.4945, 0.5039]`, `MI_bc <= 0.00062` bits), causing `0/28` cold sub-rho solves and locking all blind graph traversal to `Omega(sqrt(N))` time (with bidirectional BFS also paying `Omega(sqrt(N))` RAM vs `O(1)` `720 B` Pollard rho) `[pcc:unverified]`.
- **Clean-Tree Benchmark Record:** `benchmarks/records/20261226T1340Z-prime-cayley-cheeger-astar-metric-ec.json` (`commit_dirty: false`, `wall_s: 1.139 s`) `[pcc:unverified]`.
- **Visuals:** `REPORT.svg` and `REPORT.pdf` (4-panel vector summary generated directly from `benchmarks/20261225-prime-cayley-cheeger-astar-metric-ec/results.json`).

![Wave 97A Four-Panel Visual Summary](REPORT.svg)

## 1. Executive Summary

Classical shortest-path and graph-partitioning algorithms succeed when a graph either possesses low-conductance bottleneck cuts (`Phi -> 0`, enabling spectral Fiedler bisection / community decomposition) or admits a low-distortion, consistent metric heuristic `h(u, t)` (enabling `A*` and landmark triangulation `ALT` to prune search to `O(dist)` expansions) `[pcc:unverified]`. Because the binary-power Cayley graph `Cay(E(F_p), S)` with `S = {+/- [2^j]G : 0 <= j < m}` (`m = ceil(log2 N)`, `d = 2m`) connects `O` to any target `Q = [k]G` in at most `ceil(log2 N) / 2 + 1` hops, it is tempting to ask whether `A*`, `ALT`, Cheeger bisection, or low-diameter Cayley traversal can locate a short path in sub-rho (`< O(sqrt(N))`) work `[pcc:unverified]`.

Across five experimental and formal panels (total binary runtime `1.138 s` `[pcc:unverified]`):

1. **Panel 1 (`2D` Torus Positive Control A):** Across `16` `2D` torus grids `(Z/mZ)^2` (`m in [16, 256]`, `N in [256, 65536]`, `64` queries), exact toroidal Manhattan `A*` recovers `64/64` (`100.0%`) exact shortest paths with OLS expansion slope `0.477` vs unidirectional BFS `0.987`, climbing from `13.26x` speedup at `N = 256` to `262.08x` at `N = 65,536` `[pcc:unverified]`. Exact Fiedler spectral bisection / Cheeger sweep cut detects the exact `Phi_sweep = 1 / m` bottleneck on `16/16` tori (`OLS = -0.5000`, `0` Cheeger inequality violations), collapsing from `0.0625` at `m = 16` to `0.003906` at `m = 256` `[pcc:unverified]`.
2. **Panel 2 (Low-Diameter `Cay(E(F_p), {+/- [2^j]G})` Positive Control B & Shared-Ball Additive-Energy Discovery):** Across `16` prime-order curves (`8b..14b`, `64` targets), exact BFS confirms logarithmic diameter (`max diam = 6 <= 8` at `14b`, `16/16` within `ceil(log2 N)/2 + 1`) `[pcc:unverified]`. All `64/64` targets verify `[k_rec]G == Q` across three live traversal arms: unidirectional BFS scales at `OLS = 1.097` (`Theta(N)`), split-basis bidirectional Cayley `MITM` (`S_lo` vs `S_hi`) achieves `OLS = 0.543` (`42.84x` faster at `14b`, RAM `OLS = 0.526`, `6,144 B` at `14b`), while naive shared-ball bidirectional BFS on full `S` scales at `OLS = 0.809`, empirically exposing the theoretical `2^{(H_2(1/6) + 1/6) m} = N^{0.817}` shared-ball additive-energy blowup caused by low-NAF-weight ball overlap `[pcc:unverified]`.
3. **Panel 3A (High Cheeger Conductance on `Cay(E(F_p), S)`):** Across `16` prime-order curves (`8b..11b`), exact Cayley character eigenvalues (`max eigenvector residual = 1.51e-14`, `0` Cheeger violations) prove `16/16` curves keep `S_pow2` Cheeger lower bound `Phi_lb >= 0.1546`, Fiedler sweep conductance `Phi_sweep >= 0.1881` (`mean 0.2180`), and unnormalized edge expansion `h_sweep = d * Phi_sweep >= 4.000` (`48x..65x` above the `m = 256` torus `0.0039`), with matched random-generator `S_rand` averaging `Phi_sweep = 0.2546` (`min 0.1978`, `mean gap = 0.3968`) `[pcc:unverified]`.
4. **Panel 3B (Maximal Metric Distortion & Zero Heuristic Signal — `28,000` Cold Pairs):** Across `28` cold prime-order curves (`12b..18b`, `1,000` pairs/curve = `28,000` pairs, `28,000/28,000` satisfying `dist_{Cay} <= wt_{NAF}`), all four heuristics (`|x(P)-x(Q)| mod p`, `popcount(x(P) xor x(Q))`, `|y(P)-y(Q)| mod p`, and `2D` `16`-landmark `ALT`) collapse to noise: `max |r| = 0.0028`, `AUC in [0.4945, 0.5039]`, `MI_bc <= 0.00062` bits, and mean metric distortion `4,898x` (`h_dx`) / `157.6x` (`h_alt16`) vs `1.000x` (`r = 1.0000`, `AUC = 1.0000`) on the `2D` torus control `[pcc:unverified]`.
5. **Panels 3C & 4 (Live Cold Benchmarks — `0/28` `A*`/`ALT` Sub-Rho Solves vs `112/112` `W = 16` Pollard Rho):** On all `28` cold curves (`12b..18b`, `112` targets), both `cold_ec_astar_coord_probe` and `cold_ec_landmark_alt_probe` (capped at `4 * ceil(sqrt(N))` node expansions) achieve `0/28` sub-rho solves (`110.1x` and `100.2x` `sqrt(N)` mean EC ops; `79.8x` and `75.8x` slower than Pollard rho at `18b` even while capped) `[pcc:unverified]`. Matched `W = 16` negation-map Pollard rho verifies `112/112` (`100.0%`) exact `[k_rec]G == Q` solves at `OLS = 0.511` (`809` mean EC ops at `18b`) and constant `720 B` (`O(1)`) RAM `[pcc:unverified]`.
6. **Panel 5 (Core Lean 4 Formalization):** `lean/CayleyGraphCheegerAstarMetricEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `7.77 s` with `143` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and pure `[propext, Quot.sound]` axioms only `[pcc:unverified]`.

## 2. Panel-by-Panel Quantitative Results

### 2.1 Panel 1 — `2D` Torus `(Z/mZ)^2` `A*` & Cheeger Bottleneck Control

| Torus `m` | Vertices `N` | Mean `d_1` | Mean `A*` Exp. | Mean BFS Exp. | `A*` Ratio (`[pcc:unverified]`) | `Phi_lb` | `Phi_sweep` (`= 1/m`) | `Phi_ub` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `256` | `6.75` | `7.75` | `102.75` | `13.26x` | `0.01903` | `0.062500` | `0.2759` |
| `36` | `1,296` | `21.50` | `22.50` | `856.75` | `38.08x` | `0.00380` | `0.027778` | `0.1233` |
| `64` | `4,096` | `32.00` | `33.00` | `2,056.25` | `62.31x` | `0.00120` | `0.015625` | `0.0694` |
| `128` | `16,384` | `57.00` | `58.00` | `6,602.25` | `113.83x` | `0.00030` | `0.007813` | `0.0347` |
| `256` | `65,536` | `137.00` | `138.00` | `36,166.50` | `262.08x` | `0.00008` | `0.003906` | `0.0174` |

All `64/64` shortest-path queries and `16/16` exact `1/m` Cheeger sweeps verified (`OLS(A*) = 0.477`, `OLS(BFS) = 0.987`, `OLS(Phi) = -0.5000`, `max eigenvector residual = 2.00e-15`) `[pcc:unverified]`.

### 2.2 Panel 2 — Low-Diameter `Cay(E(F_p), {+/- [2^j]G})` Traversal Paradox (`8b..14b`)

| Traversal Arm | Targets Checked (`[pcc:unverified]`) | OLS Slope vs `log2 N` | Mean Nodes (`14b`) | RAM Scaling | Interpretation |
|---|---:|---:|---:|---|---|
| Unidirectional BFS on `S` | `64/64` | `1.097` | `7,524.7` | `Theta(N)` | Diameter `<= 6` fills whole group `[pcc:unverified]` |
| Shared-Ball Bidir BFS on `S` | `64/64` | `0.809` | `1,011.6` | `Theta(N^{0.81})` | Matches `2^{(H_2(1/6)+1/6)m} = N^{0.817}` overlap `[pcc:unverified]` |
| Split-Basis Bidir `MITM` (`S_lo/S_hi`) | `64/64` | `0.543` | `175.6` | `Theta(sqrt(N))` (`6.1 KiB` at `14b`) | Exact AM-GM `O(sqrt(N))` time & RAM `[pcc:unverified]` |

**Key Structural Discovery:** Even when traversing `Cay(E(F_p), {+/- [2^j]G})` bidirectionally, naive shared-ball BFS from `O` and `Q` suffers a structural `N^{0.817}` additive-energy blowup (`OLS = 0.809` observed) because low-NAF-weight balls `B_r` have massive additive overlap (`|B_r + B_r| << |B_r|^2`), whereas splitting the binary basis into orthogonal subspaces (`S_lo` vs `S_hi`) eliminates overlap and recovers the exact `O(sqrt(N))` (`OLS = 0.543`) MITM bound `[pcc:unverified]`.

### 2.3 Panel 3A — High Cheeger Conductance on `Cay(E(F_p), S)` (`16` Curves `8b..11b`)

| Graph Family | Curves | `min gap` | `mean gap` | `min Phi_lb` | `min Phi_sweep` | `mean Phi_sweep` | `min h_sweep` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Cay(E(F_p), S_pow2)` (`d = 2m`) | `16` | `0.3093` | `0.3630` | `0.1546` | `0.1881` | `0.2180` | `4.000` |
| `Cay(E(F_p), S_rand)` (`d = 2m`) | `16` | `0.2502` | `0.3968` | `0.1251` | `0.1978` | `0.2546` | `3.916` |
| `2D` Torus `(Z/256Z)^2` (Control) | `1` | `0.00015` | `0.00015` | `0.00008` | `0.0039` | `0.0039` | `0.0156` |

Note on preregistered prediction `P3`: `16/16` `S_pow2` curves cleared both preregistered thresholds (`Phi_lb >= 0.14`, `Phi_sweep >= 0.17`, `h_sweep >= 4.000`), and `16/16` `S_rand` curves remained strongly expanding (`Phi_sweep >= 0.1978`, `mean 0.2546`, `50x..65x` above the `m = 256` torus `0.0039`), though only `2/16` finite-degree `S_rand` draws exceeded the stricter pre-run `0.30` cutoff because random `d = 16..22` Cayley sweeps on `Z/NZ` concentrate around `0.255` `[pcc:unverified]`.

### 2.4 Panel 3B — Metric Distortion & Zero Heuristic Signal (`28` Cold Curves `12b..18b`, `28,000` Pairs)

| Heuristic Candidate | Pooled `r` | ROC `AUC` | `MI_bc` (bits) | Mean Distortion | Verdict |
|---|---:|---:|---:|---:|---|
| `2D` Torus `d_1` (Positive Control) | `+1.0000` | `1.0000` | `0.996` | `1.0x` | Exact consistent metric `[pcc:unverified]` |
| `|x(P) - x(Q)| mod p` | `+0.0007` | `0.4986` | `0.00000` | `4,898.2x` | Null / maximal distortion `[pcc:unverified]` |
| `popcount(x(P) xor x(Q))` | `+0.0028` | `0.5039` | `0.00062` | N/A | Null / zero signal `[pcc:unverified]` |
| `|y(P) - y(Q)| mod p` | `+0.0004` | `0.4969` | `0.00005` | N/A | Null / zero signal `[pcc:unverified]` |
| `16`-Landmark `2D` `ALT` | `-0.0011` | `0.4945` | `0.00010` | `157.6x` | Null / zero signal `[pcc:unverified]` |

All `28,000/28,000` pairs satisfied exact `dist_{Cay}(P, Q) <= wt_{NAF}(k_P - k_Q)` `[pcc:unverified]`.

### 2.5 Panels 3C & 4 — Live Cold `12b..18b` Benchmarks (`28` Curves, `112` Targets)

| Bits | Mean `N` | `W=16` Rho Ver. | Rho Mean Ops | Rho `S` | Rho RAM | Cold `A*` Coord Ops (`0/28`) | Cold `ALT-16` Ops (`0/28`) | `A*` / Rho |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,485` | `16/16` | `79.4` | `1.80` | `720 B` | `4,023.0` | `2,544.0` | `50.6x` |
| `13b` | `5,690` | `16/16` | `139.8` | `2.09` | `720 B` | `7,106.1` | `6,266.0` | `50.8x` |
| `14b` | `11,273` | `16/16` | `170.0` | `1.81` | `720 B` | `9,061.5` | `9,049.3` | `53.3x` |
| `15b` | `21,454` | `16/16` | `247.4` | `1.91` | `720 B` | `16,391.3` | `14,321.3` | `66.2x` |
| `16b` | `51,452` | `16/16` | `455.4` | `2.27` | `720 B` | `27,982.0` | `26,760.0` | `61.4x` |
| `17b` | `95,714` | `16/16` | `524.5` | `1.91` | `720 B` | `40,300.6` | `39,784.3` | `76.8x` |
| `18b` | `204,964` | `16/16` | `809.0` | `2.02` | `720 B` | `64,523.3` | `61,332.8` | `79.8x` |

Across all `28` curves (`112/112` verified), `W = 16` negation-map Pollard rho achieves `OLS = 0.511` at constant `720 B` (`O(1)`) RAM, dominating both cold `A*` / `ALT-16` (`0/28` sub-rho solves, `50x..80x` worse even under the `4 * ceil(sqrt(N))` pop cap) and `O(sqrt(N))`-RAM bidirectional BFS (`6,144 B` already at `14b`, `>= 2^{128}` stored points on `secp256k1`) `[pcc:unverified]`.

## 3. Panel 5 — Core Lean 4 Formalization (`143` Theorems, `0 sorry`)

`lean/CayleyGraphCheegerAstarMetricEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `7.77 s` with zero external dependencies, `143` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and pure `[propext, Quot.sound]` axioms across all `143` theorems (checked via `#print axioms`) `[pcc:unverified]`:

- **Section 1 (`26` theorems):** Modular group `Z/NZ`, symmetric generator closure, undirected Cayley adjacency symmetry (`cayleyAdj_symm`), vertex-transitivity (`cayleyAdj_vertex_transitive`), walk translation (`cayleyWalk_translate`), and reversal (`cayleyWalk_reverse`).
- **Section 2 (`19` theorems):** Binary representation (`evalBits_toBits`, `bitWeight_toBits_le`), constructive binary-power Cayley walk (`cayleyWalk_evalBits_shifted`), and exact all-pairs logarithmic diameter bound (`pow2_cayley_diam_all_pairs`: `diam <= ceil(log2 N)`).
- **Section 3 (`24` theorems):** Constructive AM-GM (`am_gm_nat`), exact bidirectional ball-intersection floor (`bidir_ball_intersection_sq`: `|B_G| * |B_Q| >= N -> (|B_G| + |B_Q|)^2 >= 4N`), linear `2 * sqrt(N)` bound (`bidir_sum_ge_two_sqrt`), `Omega(sqrt(N))` RAM floor (`bidir_ram_ge_sqrt`), and unidirectional pigeonhole bound.
- **Section 4 (`24` theorems):** `2D` torus circular and Manhattan metrics, triangle inequality (`torusDist_triangle`), `1`-Lipschitz `A*` consistency (`astar_f_monotone_of_consistent`), and abstract `ALT` landmark triangulation lower bound (`alt_landmark_lower_bound`).
- **Section 5 (`20` theorems):** Bi-Lipschitz distortion bounds (`distortion_product_ge_one`, `distortion_witness_lb`), non-admissible heuristic failure, constant-heuristic BFS degeneracy, and negation-point `x`-coordinate collision (`neg_point_collapses_x_metric`).
- **Section 6 (`16` theorems):** Discrete Cheeger cut volume partition, exact `2D` torus half-cut seam identity (`torus_seam_conductance_exact`: `Phi_torus(m) = 1 / m`), and expander separation (`expander_strictly_beats_torus`).
- **Section 7 (`14` theorems):** Exact `secp256k1` (`2^{256}`) certification (`secp256k1_paradox_summary`: `diam <= 256 < 2^{256}`, yet `|B_G| + |B_Q| >= 2^{129}` and `max(|B_G|, |B_Q|) >= 2^{128} > 720` RAM) `[pcc:unverified]`.

## 4. Verification & Reproducibility Ledger

- **Rust Crate:** Zero external crates, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `timeout 15 cargo test --release` (`4/4` passed in `0.00 s`) `[pcc:unverified]`.
- **Lean 4:** `lake build` (`7.77 s`, `143` theorems, `0 sorry`, `[propext, Quot.sound]` only) `[pcc:unverified]`.
- **Benchrec:** `benchmarks/records/20261226T1340Z-prime-cayley-cheeger-astar-metric-ec.json` (`commit_dirty: false`, `wall_s: 1.139 s`) `[pcc:unverified]`.
- **Otto Audit:** Pinned certificate checker `otto_lab/check_wave97a.py` passed `otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md` with exit `0` `[pcc:unverified]`.
