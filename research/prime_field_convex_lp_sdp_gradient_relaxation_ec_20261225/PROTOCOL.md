# Protocol: Wave 105D — Prime-Field `E(F_p)` Continuous Optimization, Convex `L_1`/LP/SDP Relaxation, Gradient Descent, & Local-Minima Proliferation Wall (`PRIME-CONVEX-LP-SDP-GRADIENT-DESCENT-RELAXATION-EC-WALL-20261225`)

- **Study ID:** `PRIME-CONVEX-LP-SDP-GRADIENT-DESCENT-RELAXATION-EC-WALL-20261225`
- **Experiment ID:** `EXP-PCON-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_convex_lp_sdp_gradient_relaxation_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

Continuous optimization (**gradient descent, Newton/bisection, `[0, 1]^n` convex/`L_1` relaxation via `ISTA`, coordinate descent, and simulated annealing**) solves smooth unimodal or convex inverse problems in `O(log N)` steps and recovers sparse integer vectors from continuous relaxations. This study methodically tests and formally proves **why** continuous gradient descent, `b`-bit Hamming hypercube coordinate descent, Metropolis simulated annealing, and `[0, 1]^b` convex relaxations collapse completely on cold prime-order elliptic curves `E(F_p)` — quantifying the exact **proliferation of `~ N / 3` `1D` local minima and `~ N / (b + 1)` hypercube local minima** with zero landscape autocorrelation [pcc:unverified].

The experiment is structured into **5 rigorous panels**:

1. **Panel 1 (Positive Control A — Live Zero-Dep Rust Convex Gradient Descent / Bisection & `L_1`-ISTA Sparse Binary Recovery):**
   - **Panel 1A:** Discrete unimodal/convex gradient-sign bisection solver on `L(k) = (a*k - y)^2` across `24` scales (`12..24b`), verifying exact `k` recovery (`24/24`, `100.0%`) in `O(log N)` evaluations (`OLS ~ 0.08 << 0.50`), **`1` unique strict local minimum**, and lag-`1` autocorrelation `rho_1 > 0.99` [pcc:unverified].
   - **Panel 1B:** Projected `L_1`-regularized proximal gradient descent (`ISTA` on `[0, 1]^{32}`) recovering `24/24` (`100.0%`) planted sparse binary vectors `k in {0, 1}^{32}` (`wt = 4`) from `m = 20` linear measurements `y = A*k` with exact integer verification `A*k_hat == y` and `k_hat == k^*` [pcc:unverified].
2. **Panel 2 (Positive Control B — Live Unwrapped Binary-Expansion Coordinate Descent Solving `Q = sum k_j 2^j` in `O(log N)`):**
   - Across `24` scales (`12..24b`), execute unwrapped binary-expansion coordinate descent on `L(k) = (sum_{j=0}^{b-1} k_j 2^j - target)^2` (feasible top-down bit selection `val + 2^j <= target` ensuring strictly monotone `L(k)` descent to `0`), verifying `24/24` (`100.0%`) exact `k` recovery in `<= b` bit flips (`OLS ~ 0.08 << 0.50`, `0` spurious traps) [pcc:unverified].
3. **Panel 3A (Exact Exhaustive Cold `E(F_p)` Landscape-Roughness, Local-Minima Proliferation `~ N/3` & `~ N/(b+1)`, and White-Noise Autocorrelation Wall):**
   - Across `16` small prime-order `E(F_p)` curves (`p in [101, 509]`), exhaustively evaluate wrapped coordinate distance
     `L_Q(k) = min(|x([k]G) - x(Q)|, p - |x([k]G) - x(Q)|)` over ALL `k in 1..N-1`:
     - **`1D` cyclic landscape (`k +- 1`):** count exact strict local minima `L_Q(k) < L_Q(k-1)` and `L_Q(k) < L_Q(k+1)` (cyclic over `1..N-1`); compare `local_min_1d / N` against uniform white-noise permutation theory (`1/3`) and fit OLS of `log2(local_min_1d)` vs `log2(N)` (`slope ~ 1.00`, `R^2 > 0.99`) against the `1`-minimum convex control [pcc:unverified].
     - **`b`-bit Hamming hypercube (`k ^ 2^j`):** count exact strict local minima (`L_Q(k) < L_Q(k ^ 2^j)` for all valid `j` with `1 <= (k ^ 2^j) < N`); verify `mean local_min_ham * (b_eff + 1) / N ~ 1.00` (and `mean local_min_ham * (b + 1) / N ~ 1.00`) matching random hypercube white noise `1 / (b + 1)` and exact finite-degree expectation `sum_k 1 / (deg(k) + 1)` [pcc:unverified].
     - **Exact lag-`1` & Hamming-`1` landscape autocorrelation:** compute exact `rho_1` and `rho_ham1` across all `16` curves against matched random-permutation nulls (`16` replicates per curve) and convex controls (`rho_1 > 0.99`) [pcc:unverified].
4. **Panel 3B (Cold `E(F_p)` Multi-Start Hill-Climbing, Simulated Annealing, & Discrete-Gradient Leakage Wall):**
   - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` curves per bit size, `4` targets per curve = `112` targets) at equal group-op budget to matched `W = 16` negation Pollard rho:
     - Run live multi-start `1D` gradient descent (`k +- 2^j` / `k +- 1`), `b`-bit Hamming coordinate descent (`k ^ 2^j`), and Metropolis simulated annealing on `L_Q(k)`: verify `0/28` cold curves solved (`4/4` target solves per curve) [pcc:unverified].
     - Across `28,000` cold probes (`1,000` per curve), measure ROC-AUC, Miller–Madow bias-corrected mutual information `MI_bc` (bits), and Pearson `Z`-score of `1D` discrete gradient `L_Q(k + 1) - L_Q(k)` and Hamming gradient `L_Q(k ^ 2^j) - L_Q(k)` against true scalar distance `|k - k^*|` and true descent direction [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head Benchmarks):**
   - Compare `W = 16` negation Pollard rho (`112/112` verified `[k_rec]G == Q` cold solves on `28` curves `12..18b`, `OLS ~ 0.50`, `O(1)` RAM) head-to-head against convex bisection (`24/24` monotone control, `0/28` cold `E(F_p)`), `L_1`-ISTA (`24/24` linear control, `0/28` cold `E(F_p)`), unwrapped binary coordinate descent (`24/24` control, `0/28` cold `E(F_p)`), and cold multi-start hill-climbing / Hamming coordinate descent / Metropolis simulated annealing (`0/28` cold curves) [pcc:unverified].
6. **Panel 5 (Core Lean 4 Formalization — `lean/ConvexLpSdpGradientRelaxationEcWall.lean`):**
   - Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`), NO Mathlib, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `>= 150` public constructive theorems proving:
     - `unimodal_at_most_one_local_min` (discrete unimodality unique local minimum & `O(log N)` bisection convergence);
     - `two_of_six_orderings_local_min` (`2/6 = 1/3` exact 1D permutation local-minimum combinatorics) and `1 / (d + 1)` `d`-regular hypercube neighborhood combinatorics;
     - Unwrapped binary coordinate descent exactness, box-projection & soft-thresholding properties, and basin-blindness `Omega(M)` trap-counting lower bound;
     - Concrete `secp256k1` certification: `N / 3 > 2^{254}` `1D` traps and `N / 257 > 2^{247}` hypercube traps (`+126` and `+119` bits worse than `2^{128}` Pollard rho) [pcc:unverified].

## 2. Exact Definitions & Invalidation Gates

- **Curve Generation:** Deterministic SplitMix64 (`SEEDS.json`) generating short-Weierstrass curves `E: y^2 = x^3 + A*x + B (mod p)` with exact prime order `N = #E(F_p)` (verified by exact point counting / Schoof-BSGS and generator order check `[N]G = O`, `G != O`).
- **Wrapped Coordinate Objective:** For target `Q = [k^*]G`, `L_Q(k) = min(|x([k]G) - x(Q)|, p - |x([k]G) - x(Q)|)` for `k in {1, ..., N - 1}`.
- **Invalidation Conditions:**
  1. Any failure of Positive Control A (`< 24/24` convex 1D bisection or `< 24/24` `L_1`-ISTA exact recovery) or Positive Control B (`< 24/24` unwrapped binary coordinate descent or `> 0` traps).
  2. Any reported `[k_rec]G == Q` verification failure in Pollard rho (`< 112/112` solves).
  3. Any Lean 4 `sorry`, custom `axiom`, `native_decide`, `Classical.choice`, or `< 150` public theorems.
  4. Any modification of `SEEDS.json` after Commit 1 or dirty-tree `benchrec` run.

## 3. Epistemic Hygiene

- Every empirical number, ratio, slope, count, or timing claim in `REPORT.md`, `PREDICTIONS.md`, `EXP-PCON-001.yaml`, `docs/ACTIVE.md`, and the PR body carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
