# Protocol: Sum-of-Squares (`SoS`) / Lasserre Moment Relaxations, Goemans–Williamson Spectral Rounding, & QUBO / Ising Energy-Landscape Audit on Prime-Order `E(F_p)` (`PRIME-SOS-QUBO-LANDSCAPE-20261225`)

- **Study ID:** `PRIME-SOS-QUBO-LANDSCAPE-20261225`
- **Expspec ID:** `EXP-PSQL-001`
- **Branch:** `research/prime-sos-qubo-landscape-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We test whether continuous/convex optimization relaxations — Lasserre/Sum-of-Squares (`SoS`) degree-2 and degree-4 moment matrices, Goemans–Williamson random-hyperplane spectral rounding, and QUBO/Ising energy-landscape metaheuristics (steepest-descent hill climbing, Simulated Annealing `SA`, and `8`-replica Parallel Tempering `PT`) — can exploit any hidden coordinate-distance geometry on prime-order elliptic curves $E(\mathbb{F}_p)$ (`Q = [k*]P`):

- **Q1 (Hypercube Energy-Landscape Ruggedness & Local-Minima Explosion):** Across `32` strictly prime-order curves $E(\mathbb{F}_p)$ (`b in {10, 12, 14, 16}`), do four natural coordinate-only energy potentials (`l1_torus_x`, `hamming_x`, `l2_xy`, `residue_s3`) on the `b`-bit hypercube `{0, 1}^b` exhibit nonzero 1-bit-flip neighbor autocorrelation $\rho_1$, low-degree Walsh–Hadamard spectral concentration, sub-exponential local minima $M_{\text{loc}}$, or a non-vanishing steepest-descent basin of attraction around `k*` — in contrast to anomalous `#E(F_p) = p` curves (`anomalous_lift_energy`) and `convex_qubo_ctrl` `[pcc:unverified]`?
- **Q2 (Lasserre / SoS Degree-2 & Degree-4 Moment Relaxations & Goemans–Williamson Rounding):** On prime-order $E(\mathbb{F}_p)$ (`b in {6, 8, 10, 12}`), do exact degree-2 (`Q_2`) and degree-4 (`Q_4`) Lasserre PSD moment-matrix relaxations and Goemans–Williamson spectral rounding exhibit any eigenvector alignment `|<v_1, s*>|/sqrt(b)` or above-random ground-state `s*` recovery probability vs `1 / 2^b`, in contrast to `planted_ising_ferromagnet`, `planted_maxcut_ctrl`, and `anomalous_psi_hamming` positive controls `[pcc:unverified]`?
- **Q3 (Live SA, Parallel Tempering, & Hill-Climbing Scaling vs Matched `W = 16` Pollard $\rho$):** Across `12..18b` prime-order curves, do live steepest-descent restarts, geometric-schedule Simulated Annealing (`SA`), and `8`-replica Parallel Tempering (`PT`) achieve any sub-linear scaling exponent below `~1.00` ($\Theta(N)$ blind search) or compete with matched `W = 16` cycle-free Pollard $\rho$ (`~0.50`, $\Theta(\sqrt{N})$), while solving anomalous and convex-QUBO positive controls in polynomial $O(b)$ evaluations `[pcc:unverified]`?
- **Q4 (Machine-Checked Lean 4 Obstruction Theorems):** Can we formalize the hypercube degree-$b$ local-minimum symmetry identity (`(b + 1) * E[M_loc] = 2^b`), exact unimodality of the Hamming / anomalous formal-group potential (`M_loc = 1`), exact PSD admissibility and sign-flip invariance of the uniform Lasserre moment matrix `M_2 = I`, Goemans–Williamson inner-product sign-flip invariance, and the $\Omega(2^b)$ local-search vs $O(2^{b/2})$ Pollard-$\rho$ separation in zero-dependency Lean 4 (`v4.34.1`, `>= 35` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1: QUBO / Ising Hypercube Energy-Landscape Autocorrelation & Local-Minima Explosion (`32` Curves, `b in {10, 12, 14, 16}`)

### 2.1 Curve Corpus & Injective Hypercube Embedding
- **Prime-Order Curves (`32` total):** Deterministic selection from `SEEDS.json` (`8` curves at each `b in {10, 12, 14, 16}`: `6` generic Weierstrass $y^2 = x^3 + Ax + B$ and `2` $j = 0$ curves $y^2 = x^3 + B$).
- **Exact Hypercube Fit (`k in {0, 1}^b`, `k < N`):** Each prime `p` is strictly `b`-bit (`2^{b-1} < p < 2^b`, so every field coordinate `x([k]P) in [0, 2^b - 1]` fits in `b` bits) while Hasse's bound gives strictly prime group order `N = #E(F_p) > 2^b`. Therefore all `2^b` hypercube vertices `k in {0, 1}^b` satisfy `0 <= k < N` with zero modular wrap-around, every vertex has exact degree `b`, and `[0]P = O` receives sentinel penalty `E(0) = 1.0`. Target `Q = [k*]P` uses deterministic `k* in {1, ..., 2^b - 1}`.

### 2.2 Four Coordinate-Only Energy Potentials
1. **`l1_torus_x`:** $E_1(k) = \min(|x([k]P) - x(Q)|, p - |x([k]P) - x(Q)|) / p \in [0, 0.5]$ (`1.0` at $k = 0$).
2. **`hamming_x`:** $E_2(k) = \operatorname{popcount}(x([k]P) \oplus x(Q)) / b \in [0, 1]$ (`1.0` at $k = 0$).
3. **`l2_xy`:** $E_3(k) = (d_{\text{torus}}(x([k]P), x(Q))^2 + d_{\text{torus}}(y([k]P), y(Q))^2) / p^2 \in [0, 0.5]$ (`1.0` at $k = 0$).
4. **`residue_s3`:** On the `m = 2` pair-search hypercube $z = (i, j) \in \{0, 1\}^{b/2} \times \{0, 1\}^{b/2}$ indexing the first $2^{b/2}$ canonical affine points $\{R_0, \dots, R_{2^{b/2}-1}\}$ (ascending $x$, $y \le (p-1)/2$) with target $Q_{s3} = R_{i^*} + R_{j^*}$ ($i^* \ne j^*$), evaluate Semaev's exact 3rd summation polynomial modulo $p$:
   $$S_3(x_1, x_2, x_3) = (x_1 - x_2)^2 x_3^2 - 2\big((x_1 + x_2)(x_1 x_2 + A) + 2B\big) x_3 + \big((x_1 x_2 - A)^2 - 4B(x_1 + x_2)\big) \pmod{p},$$
   and set $E_4(i, j) = \min(r, p - r) / p$ where $r = S_3(x(R_i), x(R_j), x(Q_{s3})) \bmod p$, which vanishes identically at $(i^*, j^*)$ and $(j^*, i^*)$.

### 2.3 Exact Landscape Invariants
- **Exhaustive (`b in {10, 12, 14}`):** Over all `2^b` hypercube vertices:
  1. **1-Bit-Flip Neighbor Autocorrelation:** $\rho_1 = \operatorname{Corr}(E(k), E(k \oplus 2^j))$ across all `b * 2^b` directed hypercube edges, plus exact Fast Walsh–Hadamard Transform (`FWHT`) spectrum reporting degree-`<= 2` energy fraction $\eta_2$ and mean Walsh degree $\bar{d}_W = (\sum_{S \ne \emptyset} |S| \hat{E}(S)^2) / (\sum_{S \ne \emptyset} \hat{E}(S)^2)$ (which equals `b / 2` for white-noise landscapes and `1.0` for linear landscapes).
  2. **Strict Local Minima Count `M_loc`:** Number of vertices $k$ with $E(k) < E(k \oplus 2^j)$ for all $j \in \{0, \dots, b-1\}$ (plus non-strict count $M_{\text{loc}}^{\le}$ for discrete-valued `hamming_x`), compared to the uniform-random distinct-value expectation $E_{\text{null}}[M_{\text{loc}}] = 2^b / (b + 1)$.
  3. **Exact Steepest-Descent Basin of Attraction `|Basin(k*)| / 2^b`:** Deterministic steepest-descent flow (moving to the strictly lowest-energy 1-bit-flip neighbor, breaking ties by smallest bit index $j$) evaluated from all `2^b` starting vertices via exact memoized DAG traversal, counting the exact fraction terminating at a zero-energy solution (`[k]P = ±Q` for `x`-only, `[k]P = Q` for `l2_xy`, `S_3 = 0` for `residue_s3`).
- **Certified Sample (`b = 16`):** Across `16,384` deterministic sampled states per `(curve, potential)`, measure $\rho_1$ across all `16,384 * 16 = 262,144` neighbor edges, estimated local-minima density $\hat{M}_{\text{loc}} / (2^{16}/17)$, steepest-descent recovery rate from `16,384` random starts, plus exact `65,536`-point FWHT spectral ruggedness $\bar{d}_W$.

### 2.4 Panel 1 Positive Controls (`b in {10, 12, 14, 16}`)
- **`anomalous_lift_energy` (`anomalous_psi_hamming` & `anomalous_psi_l1`):** True anomalous prime curves `#E(F_p) = p` (`p > 2^b`) with exact Smart Hensel lift to $E(\mathbb{Z}/p^2\mathbb{Z})$ using complete projective arithmetic to compute the $p$-adic formal-group logarithm $\psi([k]P) = k \bmod p$. On `anomalous_psi_hamming` ($E(k) = \operatorname{popcount}(\psi([k]P) \oplus \psi(Q)) / b$), verify exact `M_loc = 1`, `rho_1 = 1 - 2/b >= 0.80` (`0.800..0.875`), and **`100.0%` single-start steepest-descent recovery in `<= b` steps**. Also record `anomalous_psi_l1` ($|\psi([k]P) - \psi(Q)| / p$) as a diagnostic showing high autocorrelation (`rho_1 > 0.78`) with only $O(b)$ binary-carry local minima vs exponential $2^b / (b + 1)$.
- **`convex_qubo_ctrl`:** Synthetic ferromagnetic rank-1 + aligned-field QUBO $E_{\text{qubo}}(s) = -\frac{1}{b}(s^T s^*)^2 - 4(s^T s^*) + 5b$ on $s \in \{-1, +1\}^b$, verifying exact `M_loc = 1`, `rho_1 >= 0.79` (`> 0.82` at `b >= 12`), and **`100.0%` single-start steepest-descent recovery in `<= b` steps**.

## 3. Panel 2: Lasserre / `SoS` Degree-2 & Degree-4 Moment Relaxations & Goemans–Williamson Spectral Rounding (`b in {6, 8, 10, 12}`)

### 3.1 Exact Moment-Matrix Formulations
Represent $k \in \{0, 1\}^b$ as spin vector $s \in \{-1, +1\}^b$ ($s_j = 2 k_j - 1$, encoding the Boolean / Montgomery-ladder constraints $s_j^2 = 1$). Using exact FWHT on $E(s)$, construct:
- **Degree-2 Lasserre / SoS Relaxation (`Q_2`):** Minimize $\operatorname{Tr}(W_2 M_2)$ over `(b+1) x (b+1)` moment matrices $M_2 \succeq 0$ with $\operatorname{diag}(M_2) = \mathbf{1}$, where $W_2$ encodes the exact best-fit QUBO/Ising Hamiltonian $H_2(s) = c_0 + h^T s + s^T J s$.
- **Degree-4 Lasserre / SoS Relaxation (`Q_4`):** Minimize $\operatorname{Tr}(W_4 M_4)$ over `d_4 x d_4` moment matrices ($d_4 = 1 + b + \binom{b}{2} \in \{22, 37, 56, 79\}$ for $b \in \{6, 8, 10, 12\}$) subject to $M_4 \succeq 0$, exact Lasserre Hankel moment-consistency $(M_4)_{S, T} = y_{S \triangle T}$, and $y_{\emptyset} = 1$, where $W_4$ encodes the exact degree-`<= 4` polynomial truncation $H_4(s)$ of $E(s)$.

### 3.2 Zero-Dependency SDP Solver & Rounding Protocol
- Solve both `Q_2` and `Q_4` via exact two-block ADMM alternating between closed-form moment-consistency projection $\Pi_{\mathcal{A}}$ and exact spectral PSD cone projection $\Pi_{\succeq 0}$ (via symmetric eigendecomposition: Householder tridiagonalization + implicit QL with Wilkinson shifts, cross-checked against cyclic Jacobi to `< 1e-9`), followed by exact PSD feasibility certification ($\lambda_{\min}(M) \ge 0$, $\operatorname{diag}(M) = \mathbf{1}$).
- From the solved moment matrix $M$ (top-left `(b+1)x(b+1)` block for `Q_4`), compute:
  1. SDP relaxation gap $E(s^*) - \operatorname{Tr}(W M)$ and Walsh degree-`<= 2` / `<= 4` variance fractions $\eta_2, \eta_4$,
  2. Top-eigenvector overlap $|\langle v_1, s^* \rangle| / \sqrt{b}$ (comparing spin block $v_1[1..b]$ with $s^*$),
  3. **Goemans–Williamson Random-Hyperplane Rounding:** Draw `256` deterministic Gaussian hyperplanes $g \sim \mathcal{N}(0, I_{b+1})$, round $\hat{s}_i = \operatorname{sign}(v_0^T g)\operatorname{sign}(v_i^T g)$ where $M = V V^T$, and measure exact `s*` (or `±Q`) recovery rate vs uniform random guess `p_0 = 1 / 2^b` (`Z`-score against binomial null).

### 3.3 Panel 2 Controls & Corpus
- **Positive Controls (`b in {6, 8, 10, 12}`, `4` trials per `b`):**
  1. `planted_ising_ferromagnet`: rank-1 Mattis ferromagnet + aligned field around $s^*$.
  2. `planted_maxcut_ctrl`: dense planted bipartite Max-Cut graph with vertex-0 symmetry pin.
  3. `anomalous_psi_hamming`: exact anomalous `#E(F_p) = p` formal-group Hamming landscape.
- **Prime-Order `E(F_p)` (`32` curves: `8` per `b in {6, 8, 10, 12}`, `l1_torus_x` & `hamming_x`):** Run both Degree-2 and Degree-4 Lasserre SDPs and Goemans–Williamson rounding on all `64` `(curve, potential)` instances.

## 4. Panel 3: Live Simulated Annealing (`SA`) & Parallel Tempering (`PT`) vs Matched `W = 16` Cycle-Free Pollard $\rho$ (`12..18b`)

### 4.1 Corpus & Solvers
- **Prime-Order Curves (`24` curves, `48` targets):** `4` prime-order curves at each `b in {12, 13, 14, 15, 16}` and `2` curves at each `b in {17, 18}`, `2` deterministic scalar-blind targets $Q = [k^*]P$ per curve (`48` targets total).
- **Exact Incremental Bit-Flip Oracle:** Precompute $T_j = [2^j]P$ ($0 \le j < b$), so each 1-bit-flip proposal $k \mapsto k \oplus 2^j$ costs exactly `1` elliptic-curve point addition ($R \pm T_j$). Every single group operation is counted identically across all solvers.
- **Solvers Benchmarked (Budget Cap `6 * N` group operations per instance):**
  1. **Steepest-Descent Restarts (`SD`):** Multi-start steepest descent on `l1_torus_x` and `hamming_x` until `[k]P = ±Q` (exact point-equality check `[pcc:unverified]`).
  2. **Simulated Annealing (`SA`):** Multi-cycle geometric cooling ($T_0 = 0.5 \to T_{\min} = 0.005$, cycle length $16b$, Metropolis acceptance $\exp(-\Delta E / T)$) on `l1_torus_x` and `hamming_x`.
  3. **`8`-Replica Parallel Tempering (`PT`):** `8` replicas on geometric temperature ladder $T_r \in [0.01, 1.0]$ with Metropolis-Hastings replica exchange every `4` sweeps on `l1_torus_x` and `hamming_x`.
  4. **Matched `W = 16` Cycle-Free Pollard $\rho$:** Teske $W = 16$-adding walk with Brent cycle detection and deterministic restart on degenerate collisions on the exact same `48` targets (`100%` `[k_rec]P == Q` checked `[pcc:unverified]`).
- **Positive Controls (`12..18b`):** Run the exact same `SD`, `SA`, and `PT` solvers on `anomalous_psi_hamming` (`#E(F_p) = p`) and `convex_qubo_ctrl`, verifying `100%` recovery in $O(b)$ / $O(b \log b)$ evaluations.
- **Scaling Law Metric:** Compute exact OLS log-log slope $\alpha$ of `log2(mean_evals)` vs `log2(N)` across `12..18b` for `SD`, `SA`, `PT`, and `W = 16` Pollard $\rho$.

## 5. Panel 4: Zero-Dependency Lean 4 Formalization

File: `lean/SosQuboLandscapeObstruction.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only (`#print axioms` checked `[pcc:unverified]`). Proves `>= 35` theorems formalizing hypercube geometry & `(b + 1) * E[M_loc] = 2^b`, exact unimodality of the Hamming / formal-group distance (`M_loc = 1`), Lasserre PSD admissibility & sign-flip invariance of `M_2 = I`, Walsh orthogonality of the uniform Boolean distribution, Goemans–Williamson inner-product invariance, and the $\Omega(2^b)$ local-search vs $O(2^{b/2})$ Pollard-$\rho$ separation (`[pcc:unverified]`).

## 6. Invalidating & Censoring Conditions
- Any curve where `S_3(x(P_1), x(P_2), x(P_1 + P_2)) mod p != 0` invalidates `residue_s3`.
- Any anomalous curve where Smart's lift fails $\psi([k]P) = k \bmod p$ or fails `M_loc = 1` / `100%` steepest-descent recovery on `anomalous_psi_hamming` invalidates the Panel 1 positive control.
- Any failure of `planted_ising_ferromagnet`, `planted_maxcut_ctrl`, or `anomalous_psi_hamming` to reach `> 95%` Goemans–Williamson recovery invalidates Panel 2.
- Any symmetric eigendecomposition residual $> 10^{-8}$ or PSD feasibility violation $\lambda_{\min} < -10^{-8}$ invalidates Panel 2.
- Any unverified Pollard $\rho$ / SA / PT solve (`[k_rec]P != ±Q`) invalidates Panel 3. Censored instances hitting the `6 * N` cap are reported explicitly and never silently dropped.
- Any `sorry`, custom axiom, or build failure invalidates Panel 4.
