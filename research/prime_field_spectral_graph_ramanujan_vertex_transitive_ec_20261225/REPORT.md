# Spectral Graph Algorithms, Ramanujan Expanders & Cayley Vertex-Transitivity Wall on Prime-Order `E(F_p)`

**Campaign Slug:** `PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225`  
**Experiment ID:** `EXP-PRAM-001`  
**Wave:** `103D`  
**Verdict:** `CLOSED_OBSTRUCTION` (`falsifier_triggered = false`; zero sub-rho spectral, PageRank, effective-resistance, or local `r`-ball graph shortcut on cold prime-order `E(F_p)`) `[pcc:unverified]`  
**Benchrec Record:** `benchmarks/records/20261226T1610Z-prime-spectral-graph-ramanujan-ec.json` (`wall_s = 2.497 s`, `commit_dirty = false`) `[pcc:unverified]`  
**Visual Artifacts:** `REPORT.svg`, `REPORT.pdf`

## 1. Executive Summary

Spectral graph algorithms solve clustering, community recovery, and rapid-mixing problems on structured graphs, and supersingular `2`-isogeny graphs `X(p, 2)` are optimal **Ramanujan expanders** (`|lambda_2| <= 2*sqrt(2)`). On cold prime-order elliptic curves `E(F_p)` of order `N`, however, any Cayley graph `Cay(E(F_p), S)` built from known group multiples `S = {[s]G}` faces a sharp **local-versus-global dichotomy**:

1. **Exact Local Blindness (Vertex-Transitivity Wall):** Every translation `tau_Q(P) = P + Q` is an exact graph automorphism of `Cay(E(F_p), S)`. Consequently, EVERY purely graph-theoretic local invariant — vertex degree, `t`-step return probability `p_t(Q, Q)`, local `r`-ball cardinality `|B_r(Q)|`, and local spectrum — is **identically constant** across all `N` vertices (`0` bits of `k`) `[pcc:unverified]`.
2. **Global Enumeration Floor (`Omega(N)` vs `O(sqrt(N))`):** Extracting any global spectral signal that distinguishes `Q` from `G` (Fiedler eigenvector `v_2`, Personalized PageRank `pi_alpha(G -> Q)`, heat kernel, or effective resistance `R_eff(G, Q)`) requires indexing all `N` vertices (`Omega(N)` EC ops and `Omega(N)` RAM, `OLS >= 1.00`), strictly worse than `O(sqrt(N))`-time, `O(1)`-RAM Pollard $\rho$ by a factor of `Theta(sqrt(N))` (`+128` bits on `secp256k1`) `[pcc:unverified]`.
3. **Cold Coordinate-Decorated Local Feature Independence:** Decorating `r`-balls around `Q` (`r = 1, 2`) with affine `(x, y)` coordinates breaks abstract graph symmetry yet leaks `0` bits of `k` across `28` cold curves (`12..18b`, `28,000` cold targets: `0/28` significant, `mean AUC = 0.5018`, `mean MI_bc = 0.0019` bits, `max |Z| = 2.84 < 3.5`, `0/28` solves) `[pcc:unverified]`.

All `6` preregistered predictions (`P1`–`P6`) are confirmed with zero invalidations `[pcc:unverified]`.

## 2. Panel 1: Positive Control A — Exact Abelian Cayley Spectrum & Planted Community Fiedler Recovery

Using our zero-dependency `#![forbid(unsafe_code)]` Rust exact DFT evaluator (`lambda_r = sum_{s in S} cos(2*pi*r*s/N)`) cross-checked against sparse Lanczos (`max DFT vs Lanczos error = 5.418e-14`) across `16` prime orders `N in [101, 509]` `[pcc:unverified]`:

| Graph Family | Instances | Key Spectral / Recovery Metric | Scaling / Mixing | Status |
|---|---:|---|---|---|
| Fixed-`k` (`d = 4`) `Cay(Z/NZ, {+-1, +-floor(sqrt(N))})` | `16` | Gap `0.0946` (`N=101`) -> `0.0184` (`N=509`) `[pcc:unverified]` | Gap OLS **`-1.0095`** `[-1.046, -0.973]` (`R^2 = 0.9952`) `[pcc:unverified]` | `O(1/N)` non-expander confirmed |
| Alon–Roichman (`k_pairs = ceil(2*log2(N))`) | `16` | `mean |lambda_2|/d = 0.4638` (`max = 0.5435 <= 0.65`) `[pcc:unverified]` | `mean gap = 0.5362`, `t_mix = 4.79..9.52` (`O(log N)`) `[pcc:unverified]` | Rapid expander confirmed |
| Planted 2-community SBM & Barbell (Fiedler) | `24` | **`24/24` (`100.0%`)** exact recovery (`ARI = 1.0000`) `[pcc:unverified]` | Lanczos iter OLS **`-0.1867`** (`<< 0.50`) `[pcc:unverified]` | Spectral clustering confirmed |

## 3. Panel 2: Positive Control B — Live Exact Supersingular `2`-Isogeny Ramanujan Graph `X(p, 2)`

Across `12` primes `p in [101, 509]` spanning all residue classes mod `12`, our exact `F_{p^2}` arithmetic and modular polynomial `Phi_2(X, Y) == 0` cubic solver constructs the complete connected supersingular `2`-isogeny graph `X(p, 2)` `[pcc:unverified]`:

| Prime `p` | `|V|` (Exact) | `24 * Mass` (`= p - 1`) | `lambda_1` | `|lambda_2|` (Jacobi) | Margin vs `2*sqrt(2)` | Jacobi vs Power Err | Ramanujan |
|---:|---:|---:|---:|---:|---:|---:|---|
| `101` | `9` | `100` | `3.0000` | `2.762633` | `+0.065794` | `4.44e-16` | PASS `[pcc:unverified]` |
| `109` | `9` | `108` | `3.0000` | `2.246980` | `+0.581448` | `8.88e-16` | PASS `[pcc:unverified]` |
| `131` | `12` | `130` | `3.0000` | `2.775948` | `+0.052479` | `8.88e-16` | PASS `[pcc:unverified]` |
| `157` | `13` | `156` | `3.0000` | `2.765433` | `+0.062994` | `4.44e-16` | PASS `[pcc:unverified]` |
| `193` | `16` | `192` | `3.0000` | `2.618034` | `+0.210393` | `4.44e-16` | PASS `[pcc:unverified]` |
| `229` | `19` | `228` | `3.0000` | `2.646703` | `+0.181724` | `4.44e-16` | PASS `[pcc:unverified]` |
| `277` | `23` | `276` | `3.0000` | `2.667941` | `+0.160486` | `8.88e-16` | PASS `[pcc:unverified]` |
| `313` | `26` | `312` | `3.0000` | `2.778596` | `+0.049831` | `5.57e-08` | PASS `[pcc:unverified]` |
| `359` | `31` | `358` | `3.0000` | `2.739211` | `+0.089216` | `8.88e-07` | PASS `[pcc:unverified]` |
| `409` | `34` | `408` | `3.0000` | `2.758747` | `+0.069680` | `1.33e-15` | PASS `[pcc:unverified]` |
| `457` | `38` | `456` | `3.0000` | `2.785854` | `+0.042573` | `4.44e-16` | PASS `[pcc:unverified]` |
| `509` | `43` | `508` | `3.0000` | `2.788378` | `+0.040049` | `1.33e-15` | PASS `[pcc:unverified]` |

All **`12/12` (`100.0%`)** supersingular `2`-isogeny graphs satisfy exact vertex count, `3`-out-regularity, exact Eichler mass (`sum 24/|Aut(E_u)| = p - 1`), exact symmetrization `S = W^{1/2} A W^{-1/2}`, and Pizer's optimal Ramanujan bound `|lambda_2| <= 2*sqrt(2) = 2.828427` (`max |lambda_2| = 2.788378`, `min margin = +0.040049`) `[pcc:unverified]`.

## 4. Panel 3A: Exact Coordinate-Blindness & Vertex-Transitivity Wall on `Cay(E(F_p), S)`

Across `16` small prime-order elliptic curves `E(F_p)` (`p in [101, 509]`, prime orders `N in [107, 523]`) with `S = {+-G, +-[m]G}` (`m = floor(sqrt(N))`) constructed directly by elliptic curve additions in affine-sorted vertex order `[pcc:unverified]`:

- **Exact Graph Isomorphism:** **`16/16` (`100.0%`)** curves match `Cay(Z/NZ, {+-1, +-m})` with **`0` edge mismatches** `[pcc:unverified]`.
- **Exact Vertex-Transitivity Across 100% of Vertices:**
  - **`16/16`** curves have uniform degree `4` on every vertex `Q in E(F_p)` `[pcc:unverified]`.
  - **`16/16`** curves have **identically zero** return-probability variation across all `N` vertices and walk lengths `t = 1..8`: `max_{Q, t} |p_t(Q, Q) - p_t(G, G)| = 0.00e+00 < 1e-14` `[pcc:unverified]`.
  - **`16/16`** curves have identical local `r`-ball sizes across all `N` vertices (`|B_r(Q)| = [5, 13, 25, 41]` for `r = 1, 2, 3, 4`, matching the exact `2D` `L_1` diamond formula `2r^2 + 2r + 1`) `[pcc:unverified]`.
- **Global Spectral Enumeration Wall:** Computing global Fiedler `v_2`, global Personalized PageRank (`alpha = 0.15`), or global effective resistance `R_eff(G, Q)` (`max CG cross-check error = 9.015e-14`) requires visiting all `N` vertices with OLS scaling in `log2(N)` of **`1.5017`** (Fiedler), **`1.0664`** (PageRank), and **`1.5187`** (effective resistance) — all strictly `>= 1.00 >> 0.50` `[pcc:unverified]`.

## 5. Panel 3B: Cold `E(F_p)` Local `r`-Ball Coordinate-Decorated Graph Feature Wall

Across `28` cold prime-order curves (`12..18b`, `4` curves per bit-length, `1,000` cold random targets per curve = `28,000` targets total), we evaluated `4` local `r`-hop (`r = 1, 2`) coordinate-decorated Cayley features around `Q = [k]G`:
1. `f1_ball1_mean_x`: normalized mean `x`-coordinate over `B_1(Q)`;
2. `f2_ball2_y_parity`: neighborhood `y`-parity balance `|2 * mean(y mod 2) - 1|` over `B_2(Q)`;
3. `f3_local_x_grad_pr`: 2-step `x`-gradient-weighted local PageRank expectation starting at `Q`;
4. `f4_ball1_legendre`: sum of quadratic-character Legendre symbols `(x(R)/p)` over the `4` neighbors of `Q`.

Result: **`0/28`** cold curves exceed the `|Z| >= 3.5` significance threshold across all `224` curve-feature-bit tests (`mean AUC = 0.5018`, `mean MI_bc = 0.0019` bits, `max |Z| = 2.8370 < 3.5`), and **`0/28` cold solves** `[pcc:unverified]`.

## 6. Panel 4: E2E Head-to-Head Benchmarks (`28` Cold Curves, `12..18b`)

| Bits | Mean `N` | `W=16` Pollard $\rho$ EC Ops (`112/112`) | $\rho$ RAM | Global Spectral EC Ops | Global Spectral Total Ops | Global Spectral RAM | Spectral / $\rho$ (EC) | Spectral / $\rho$ (Total) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,212` | `98.8` | `864 B` | `3,212` | `324,362` | `125.4 KiB` | `33.0x` | `3,337x` `[pcc:unverified]` |
| `13b` | `6,278` | `111.6` | `864 B` | `6,278` | `634,078` | `245.2 KiB` | `57.2x` | `5,778x` `[pcc:unverified]` |
| `14b` | `13,444` | `261.8` | `864 B` | `13,444` | `1,357,794` | `525.1 KiB` | `54.1x` | `5,467x` `[pcc:unverified]` |
| `15b` | `21,356` | `358.8` | `864 B` | `21,356` | `2,156,906` | `834.2 KiB` | `60.7x` | `6,134x` `[pcc:unverified]` |
| `16b` | `48,728` | `285.9` | `864 B` | `48,728` | `4,921,478` | `1,903.4 KiB` | `183.8x` | `18,559x` `[pcc:unverified]` |
| `17b` | `93,982` | `677.4` | `864 B` | `93,982` | `9,492,132` | `3,671.2 KiB` | `139.7x` | `14,107x` `[pcc:unverified]` |
| `18b` | `228,218` | `931.9` | `864 B` | `228,218` | `23,050,068` | `8,914.8 KiB` | `260.3x` | `26,288x` `[pcc:unverified]` |

- **`W = 16` Negation Pollard $\rho$:** **`112/112` (`100.0%`)** exact `[k_rec]G == Q` verified solves, OLS slope **`0.5211` `[0.4377, 0.6045]`**, **`864 B`** working RAM (`< 2 KiB`), strictly beating the live global spectral/PageRank solver on **`28/28` (`100.0%`)** cold curves (`260.3x` fewer EC ops and `26,288x` fewer total ops at `18b`, while using `11,620x` less peak RAM than the `10.04 MiB` spectral solver at `18b`) `[pcc:unverified]`.
- **Global Spectral / PageRank Cayley Solver:** OLS slope **`1.0000`** in both EC ops and total ops (`Omega(N)` time and `Omega(N)` RAM) `[pcc:unverified]`.
- **Local `r`-Ball Coordinate-Decorated Probes:** **`0/28`** cold solves `[pcc:unverified]`.

## 7. Panel 5: Zero-Dependency Core Lean 4 Formalization

`lean/SpectralGraphRamanujanVertexTransitiveEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `3.46 s` with **`212` public constructive theorems**, **`0 sorry`**, **`0 native_decide`**, and strictly standard axioms **`[propext, Quot.sound]`** only (zero `Classical.choice`) `[pcc:unverified]`. Key certified theorems include:

- `cayley_translation_is_automorphism` and `cayley_vertex_transitive`: translation `tau N q` is an exact graph automorphism of `Cay(Z/NZ, S)`, making the Cayley graph vertex-transitive for every symmetric generator set `S`.
- `closedWalkCount_const`, `rBallCard_const`, and `local_graph_invariant_constant`: every `t`-step closed walk count, every `r`-ball cardinality, and every automorphism-invariant local function is identically constant across all `N` vertices (`0` bits of `k`).
- `regular_row_sum_eigenvalue`, `regular_laplacian_const_zero`, `ramanujan_sq_lt_deg_sq`, and `ramanujan_2sqrt2_lower_cert` / `ramanujan_2sqrt2_upper_cert`: constructive `d`-regular row-sum eigenvalue, Laplacian nullspace, and exact 7-digit integer certification of `2*sqrt(2)` for `X(p, 2)`.
- `diamondLattice_length` and `torus_rball_incomplete_of_lt`: exact `2r^2 + 2r + 1` `2D`-torus ball growth (`1, 5, 13, 25, 41`) and constructive diameter lower bound.
- `secp256k1_torus_incomplete_at_r126`, `secp256k1_global_spectral_gap_127_bits`, and `wave103d_master_spectral_wall`: concrete certification for `secp256k1` (`diam > 2^126`, global spectral wall `>= secp256k1_n > 2^255 = 2^127 * 2^128`, i.e., `~+128` bits worse than Pollard $\rho$).

## 8. Reproducibility & Verification Checklist

- Native Rust crate (`#![forbid(unsafe_code)]`, zero external deps): `cargo clippy --all-targets -- -D warnings` (`0` warnings), `timeout 15 cargo test --release` (`5/5` passed in `0.10 s`) `[pcc:unverified]`.
- Clean-tree `benchrec`: `20261226T1610Z-prime-spectral-graph-ramanujan-ec` (`commit_dirty = false`, `wall_s = 2.497 s`) `[pcc:unverified]`.
- Otto certificate verification: `otto_lab/check_wave103d.py` (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md` all exit `0`) `[pcc:unverified]`.
