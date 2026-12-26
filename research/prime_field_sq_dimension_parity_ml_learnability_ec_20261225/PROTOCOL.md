# Protocol: Prime-Field `E(F_p)` Statistical Query Dimension, Parity Orthogonality, & ML Learnability Wall (`PRIME-STATISTICAL-QUERY-DIMENSION-PARITY-ML-LEARNABILITY-EC-WALL-20261225`)

- **Study ID:** `PRIME-STATISTICAL-QUERY-DIMENSION-PARITY-ML-LEARNABILITY-EC-WALL-20261225`
- **Expspec ID:** `EXP-PSQN-001`
- **Branch:** `research/prime-sq-dimension-parity-ml-learnability-ec-20261225`
- **Base Commit:** `0a34d8fd1d`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, accuracy, AUC, ratio, exponent, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `cargo clippy --all-targets -- -D warnings` `0` warnings, `cargo test --release < 2 s`, full benchmark `< 5 s`) and pure core Lean 4 (`lean/StatisticalQueryParityMlLearnabilityEcWall.lean`, `leanprover/lean4:v4.34.1`, `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only, `lake build < 15 s`).

## 1. Research Questions

We test rigorously whether **statistical-query / gradient-based machine learning models** — specifically a live zero-dependency **2-layer `tanh` MLP** (trained by momentum SGD), exact Cholesky **RBF Kernel Ridge Regression**, and coordinate **`k = 7` $k$-NN** — can learn the inverse coordinate-to-scalar-bit map `(x(Q), y(Q)) -> LSB(k), MSB(k)` on cold prime-order elliptic curves $E(\mathbb{F}_p)$, or whether cold $E(\mathbb{F}_p)$ hits the **Kearns–Blum Statistical Query (`SQ`) Dimension & Walsh–Fourier Flatness Wall** forcing $\Omega(N / \log N)$ to $\Omega(N)$ samples/queries (losing exponentially by $\Omega(\sqrt{N} / \log N)$ to $O(1)$-RAM Pollard $\rho$):

- **Q1 (Panel 1 — Positive Control A: Structured `F_p` Decision Boundaries, `24` Primes `12..18b`):** On smooth/structured non-linear modular decision boundaries over `24` primes (`12..18b`, `700` train / `300` held-out test, using the identical `(x/p, y/p, low/high bits of x)` feature vector as Panel 3B), do all three live zero-dep learners (2-layer MLP, RBF Kernel Ridge, `k = 7` $k$-NN) achieve `24/24` (`100.0%`) held-out accuracy `>= 92%` and `ROC-AUC >= 0.96` `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B: Kearns–Blum Parity Orthogonality / `SQ-Dim = 2^n` Control on `GF(2)^n`, `16` High-Weight Parities `n in {8, 10, 12}`):** On `16` random high-weight parity functions `f_s(x) = <s, x> mod 2` (`|s| >= n/2`), do exact `FWHT` checks verify `100%` Walsh–Hadamard orthogonality `<chi_s, chi_t> = 0` (`s != t`) and does exact `GF(2)` Gaussian elimination achieve `16/16` (`100.0%`) recovery in `O(n^3)`, while ALL THREE live ML learners collapse to random guessing (`0/16` learned, `mean AUC ~ 0.50`) on strictly disjoint held-out splits `[pcc:unverified]`?
- **Q3 (Panel 3A — Exhaustive Cold `E(F_p)` Walsh–Fourier / SQ-Dimension Flatness Wall, `16` Curves `p in [101, 509]`):** Across `16` cold prime-order $E(\mathbb{F}_p)$ curves (`p in [101, 509]`), does the exact full-group DFT/Fourier spectrum of `f_LSB(x) = (-1)^{LSB(k(P))}` and `f_MSB(x) = (-1)^{MSB(k(P))}` ordered by affine `x`-coordinate satisfy exact Parseval energy conservation (`sum |hat{f}(w)|^2 == 1.000000` on `16/16` curves) with peak spectral correlation `tau_max = max_w |hat{f}(w)| = O(sqrt(log N / N))` and implied SQ sample complexity `M_SQ = 1 / tau_max^2` scaling linearly with `N` (`OLS ~ 1.0`, matching random-permutation null `|Z| < 2.5`, `0/16` curves with heavy Fourier characters) `[pcc:unverified]`?
- **Q4 (Panel 3B & Panel 4 — Live ML Non-Learnability on Cold `12..18b` `E(F_p)` & E2E Shootout vs `W = 16` Pollard $\rho$, `28` Curves / `28,000` Targets):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4`/bitwidth `12..18b`, `1,000` distinct-`x` points/curve: `700` train / `300` held-out test), do ALL THREE live learners fail to learn BOTH `LSB(k)` and `MSB(k)` on `0/28` curves (`mean acc ~ 50.0%`, `mean ROC-AUC ~ 0.50`, `MI_bc ~ 0`, `max |Z| < 3.5`), do ML-guided halving solvers solve `0/28` cold curves, and does live `W = 16` negation-quotiented Pollard $\rho$ achieve `112/112` (`100.0%`) verified `[k_rec]G == Q` solves in `O(1)` RAM (`< 1 KiB`, `OLS ~ 0.50`) while the SQ sample lower bound `M_SQ = 1 / tau_max^2` scales as `Omega(N / log N)` beating rho on `0/28` curves `[pcc:unverified]`?
- **Q5 (Panel 5 — Pure Core Lean 4 Formalization):** Can Walsh–Hadamard parity orthogonality, constructive integer Bessel/Parseval energy conservation, the Kearns–Blum SQ-dimension query/sample lower bound (`q * (1 / tau^2) >= d - 1`), asymptotic `Omega(N / log N)` vs `O(sqrt(N))` Pollard $\rho$ separation, and concrete `secp256k1` (`N > 2^255`, `tau <= 2^{-127}` -> `> 2^{254}` samples = `+126` bits worse than `2^{128}` rho) be proved in pure zero-dependency core Lean 4 (`v4.34.1`, `>= 165` public theorems, `0 sorry`, `[propext, Quot.sound]` only) `[pcc:unverified]`?

## 2. Shared Zero-Dependency ML Pipeline & Feature Representation

All ML experiments (Panels 1, 2, 3B) use the exact same zero-dependency `#![forbid(unsafe_code)]` Rust implementations:
1. **Shared Coordinate + Bit Feature Map (Panels 1 & 3B, `d = 6`):**
   - `f_0 = 2 * (x / p) - 1`, `f_1 = 2 * (y / p) - 1` (continuous normalized affine coordinates in `[-1, 1]`),
   - `f_2 = 0.35 * (2 * (x & 1) - 1)`, `f_3 = 0.35 * (2 * ((x >> 1) & 1) - 1)` (low bits of `x`),
   - `f_4 = 0.35 * (2 * ((x >> (b - 2)) & 1) - 1)`, `f_5 = 0.35 * (2 * ((x >> (b - 1)) & 1) - 1)` (high bits of `x`).
   *(Scaling binary bit features to `+-0.35` preserves full bit information for MLP/RBF while preventing binary Hamming jumps from drowning continuous `(x/p, y/p)` neighborhoods in `k`-NN and RBF kernels.)*
2. **Learner 1 — 2-Layer `tanh` MLP:** Architecture `d -> H -> 1` (`H = 24` hidden units, `tanh` hidden activation, sigmoid output, binary cross-entropy loss, L2 weight decay `1e-4`, mini-batch SGD with momentum `0.9`, `160` epochs, deterministic Xavier initialization from `SEEDS.json`).
3. **Learner 2 — Exact RBF Kernel Ridge Regression:** Gram matrix `K_{ij} = exp(-gamma * ||x_i - x_j||^2)` (`gamma = 1.0 / d` on Panel 2 parities, `gamma = 1.5` on `d = 6` coordinate maps), exact Cholesky factorization `L L^T = K + lambda * I` (`lambda = 0.05`) on `+-1` targets, predicting continuous real-valued scores `s(x_test) = sum_i alpha_i K(x_test, x_i)`.
4. **Learner 3 — Coordinate `k = 7` $k$-NN Classifier:** Exact Euclidean distance search over the training set returning the continuous fraction of positive labels among the `7` nearest training points (threshold `0.5` for binary classification, continuous score for exact Mann–Whitney `ROC-AUC`).
5. **Evaluation Metrics:** Held-out classification accuracy, exact Mann–Whitney `ROC-AUC`, binomial `Z = (correct - n_test/2) / sqrt(n_test/4)`, and Miller–Madow bias-corrected mutual information `MI_bc = max(0, I_hat(Y_hat; Y) - 1 / (2 * n_test * ln 2))` in bits. A curve/target is counted "learned" if held-out accuracy `>= 60.0%` AND `ROC-AUC >= 0.60` (far below the `92% / 0.96` positive-control bar, ensuring any genuine weak signal is caught).

## 3. Panel Specifications

### 3.1 Panel 1 (Positive Control A — Structured `F_p` Maps, `24` Primes `12..18b`)
- `24` deterministically generated primes spanning `12..18b` (`[12]*4, [13]*4, [14]*4, [15]*3, [16]*3, [17]*3, [18]*3`).
- `1,000` distinct `(x, y)` points per prime (`700` train / `300` strictly disjoint held-out test).
- Two balanced non-linear / modular structured tasks per prime:
  - **Task 1A (Non-Linear Radial Disk):** `y = 1` iff `(x/p - 0.5)^2 + (y/p - 0.5)^2 < r^2` (`r = 0.39894`, `~50%` positive).
  - **Task 1B (Modular Linear + `LSB(x)` Half-Space):** `y = 1` iff `(x/p) + 0.65*(y/p) + 0.25*(x & 1) > 0.95` (`~50%` positive, directly combining continuous coordinates and `LSB(x)`).
- Verification: `24/24` (`100.0%`) primes achieve held-out accuracy `>= 92.0%` and `ROC-AUC >= 0.96` across ALL THREE learners (`MLP`, `RBF Kernel Ridge`, `k = 7` $k$-NN) on BOTH structured tasks (`144/144` learner-task evaluations passing).

### 3.2 Panel 2 (Positive Control B — Kearns–Blum Parity Orthogonality / `SQ-Dim = 2^n`, `16` Parities `n in {8, 10, 12}`)
- `16` random secret parity vectors `s in {0, 1}^n` (`5` at `n = 8`, `5` at `n = 10`, `6` at `n = 12`) with balanced high Hamming weight `|s| = n / 2` (satisfying `|s| >= n/2` while avoiding trivial distance-1 full-weight anti-correlation).
- **Exact `FWHT` Orthogonality Check:** Over all `2^n` inputs `x in {0, 1}^n`, compute exact integer Walsh–Hadamard inner products `<chi_s, chi_t>` for all `t in {0, 1}^n`, verifying `100.0%` exact orthogonality (`<chi_s, chi_t> = 0` for all `2^n - 1` `t != s`, `<chi_s, chi_s> = 2^n`, `0` leakage).
- **Exact `GF(2)` Gaussian Elimination:** Solve `A s = y (mod 2)` from the noiseless training set in `O(n^3)` operations; verify `16/16` (`100.0%`) exact `s_rec == s` recovery and `100.0%` held-out test accuracy.
- **Live ML Learners Collapse:** Train `MLP`, `RBF Kernel Ridge`, and `k = 7` `k`-NN on strictly disjoint held-out splits (`180` train / `76` test for `n = 8` since `|GF(2)^8| = 256 < 1,000`; `700` train / `300` test for `n in {10, 12}` where `2^n >= 1,024`) with inputs in `{-1, +1}^n`. Verify `0/16` parities learned by ANY of the three ML learners (`mean AUC ~ 0.50`, `mean acc ~ 50.0%`).

### 3.3 Panel 3A (Exhaustive Cold `E(F_p)` Walsh–Fourier / SQ-Dimension Flatness Wall, `16` Curves `p in [101, 509]`)
- `16` cold prime-order $E(\mathbb{F}_p)$ curves (`p in [101, 509]`, prime `N = #E(F_p) != p`, `j not in {0, 1728}`).
- Enumerate every affine point `P_k = [k]G = (x_k, y_k)` (`k = 1..N-1`) and define exact `50/50` balanced bits `LSB(k) = k & 1` and `MSB(k) = (k > (N - 1) / 2)`.
- Compute exact full-group DFT spectra:
  - **Primary (Canonical `x`-Coordinate Order, `M_x = (N - 1)/2` distinct `x`-coordinates, `y < p/2`):** Eliminates trivial `(P, -P)` negation-pairing aliasing so `f_LSB(x)` and `f_MSB(x)` are pure `+-1` functions of affine `x`.
  - **Secondary (Full `M = N - 1` `(x, y)`-Ordered Sequence):** Exact DFT over all `N - 1` affine points compared against a matched negation-paired permutation null (`f[2j+1] = -f[2j]`).
- On every curve, verify exact Parseval energy conservation (`|sum_w |hat{f}(w)|^2 - 1.0| < 1e-12` on `16/16` curves), measure `tau_max = max_w |hat{f}(w)|` and implied SQ sample complexity `M_SQ = 1 / tau_max^2`, compare against `64` matched uniform random permutations per curve (`|Z| < 2.5`), and fit OLS `log_2(M_SQ)` vs `log_2(N)` (expected slope `~0.85..1.05`, confirming `M_SQ = Omega(N / log N)` and `0/16` heavy Fourier characters).

### 3.4 Panel 3B (Live ML Non-Learnability on Cold `12..18b` `E(F_p)`, `28` Curves / `28,000` Targets)
- `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4`/bitwidth across `12, 13, 14, 15, 16, 17, 18` bits, `p, N in [0.75 * 2^b, 2^b - 1]`, `N != p`, `j not in {0, 1728}`).
- Per curve, sample `1,000` random scalars `k_i in [1, N-1]` with **pairwise disjoint `x`-coordinates** (ensuring neither `Q` nor `-Q` ever overlaps between the `700` train and `300` held-out test sets; `28,000` total targets).
- Train ALL THREE live learners (`MLP`, `RBF Kernel Ridge`, `k = 7` $k$-NN) on the exact shared `d = 6` feature map `(x/p, y/p, low/high bits of x)` to predict BOTH `LSB(k)` and `MSB(k)` (`168` total learner-curve-bit evaluations).
- Verify `0/28` curves learned by ANY learner on EITHER bit (`mean acc ~ 50.0%`, `mean ROC-AUC ~ 0.50`, `MI_bc ~ 0`, `max |Z| < 3.5`).
- **Live ML-Guided Halving Solver:** Run iterative scalar-halving recovery (`[2^{-1} mod N](R - b_j G)` for `j = 0..b-1`, plus top-`16` margin-confidence candidate search) using the trained MLP and RBF Kernel `LSB(k)` models on fresh cold targets (`28` curves), paired with an exact noiseless-oracle sanity check (`28/28` verified `[k_rec]G == Q*`) proving the halving decoder works `100%` whenever `LSB(k)` is learnable while live MLP/Kernel halving solves `0/28` cold curves.

### 3.5 Panel 4 (E2E Head-to-Head Benchmark: Cold `W = 16` Pollard $\rho$ vs ML/SQ Wall)
- Across all `28` cold prime-order curves (`12..18b`, `4` targets/curve = `112` targets), execute live `W = 16` negation-quotiented (`<-1>`) Pollard $\rho$ with Brent cycle detection and counted `ops30 = fmul + 30 * finv`:
  - Verify `112/112` (`100.0%`) exact `[k_rec]G == Q` solves, `O(1)` working RAM (`< 1 KiB`), and OLS `log_2(ops30)` & `log_2(steps)` vs `log_2(N)` slopes `~0.50` (`[0.44, 0.56]`).
- Compare directly against the ML/SQ sample-complexity wall: `0/28` cold ML solves, and empirical SQ sample lower bound `M_SQ = 1 / tau_max^2` (evaluated on Panel 3A `p in [101, 509]` plus curve-matched `N / (2 ln N)` SQ floor across `12..18b`, cross-checked against exact full-curve DFT on `12b`) scaling as `Omega(N / log N)` and beating Pollard $\rho$ on `0/28` curves.

### 3.6 Panel 5 (Pure Core Lean 4 Formalization)
- File: `lean/StatisticalQueryParityMlLearnabilityEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `#print axioms` strictly `[propext, Quot.sound]`, `lake build < 15 s`).
- Formalizes: (1) bitwise/hypercube parity algebra, (2) exact constructive Walsh–Hadamard orthogonality (`<chi_s, chi_t> = 0` for `s != t`, `= 2^n` for `s = t`) and `SQ-Dim = 2^n`, (3) constructive integer Bessel / Parseval energy inequality, (4) Kearns–Blum tolerance-`tau` SQ elimination cap (`<= 1 / tau^2` per query) and universal total-sample lower bound (`q * M >= d - 1`), and (5) asymptotic `Omega(N / log N)` vs `O(sqrt(N))` Pollard $\rho$ separation + concrete `secp256k1` (`N > 2^255`, `tau <= 2^{-127}` -> `> 2^{254}` samples = `+126` bits worse than `2^{128}` rho) certification.

## 4. Invalidating & Censoring Conditions
- Any Panel 1 prime failing `>= 92%` accuracy or `>= 0.96` ROC-AUC on any of the 3 learners invalidates Panel 1.
- Any Panel 2 `FWHT` orthogonality mismatch or `GF(2)` Gaussian elimination failure (`< 16/16`) invalidates Panel 2.
- Any Panel 3A Parseval conservation error (`>= 1e-10`) invalidates Panel 3A.
- Any Panel 4 Pollard $\rho$ solve failing `[k_rec]G == Q` verification invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
