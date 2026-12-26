# Preregistered Predictions: `PRIME-CONVEX-LP-SDP-GRADIENT-DESCENT-RELAXATION-EC-WALL-20261225`

Frozen in Commit 1 prior to running any experiment or generating empirical outputs. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Convex Bisection & `L_1`-ISTA)

- **P1.1 (Convex 1D gradient-sign bisection):** On `24` monotone quadratic scales (`12..24b`), exact discrete gradient-sign bisection recovers `24/24` (`100.0%`) exact `k^*` with `OLS` slope of `log2(evals)` vs `log2(N)` in `[0.04, 0.14]` (`~ 0.08 << 0.50`), exactly `1` unique strict local minimum on `24/24` instances, and lag-`1` autocorrelation `rho_1 > 0.99` [pcc:unverified].
- **P1.2 (`L_1`-ISTA continuous `[0, 1]^{32}` relaxation):** Projected `L_1`-regularized proximal gradient descent (`ISTA`) recovers `24/24` (`100.0%`) exact planted sparse binary vectors `k^* in {0, 1}^{32}` (`wt = 4`) from `m = 20` linear measurements `y = A*k^*` with exact integer verification `k_hat == k^*` [pcc:unverified].

## Panel 2 — Positive Control B (Unwrapped Binary Coordinate Descent)

- **P2.1 (Unwrapped binary-expansion coordinate descent):** Across `24` scales (`12..24b`), coordinate descent on unwrapped `L(k) = (sum k_j 2^j - target)^2` recovers `24/24` (`100.0%`) exact `k^*` in `<= b` bit flips (`OLS` slope of `log2(flips)` vs `log2(N)` in `[0.04, 0.14]`, `~ 0.08 << 0.50`) with `0` spurious traps [pcc:unverified].

## Panel 3A — Exact Exhaustive Cold `E(F_p)` Landscape-Roughness & Local-Minima Wall

- **P3A.1 (`1D` local-minima proliferation `~ N / 3`):** Across all `16` prime-order `E(F_p)` curves (`p in [101, 509]`), exact exhaustive strict `1D` local minima satisfy `mean(local_min_1d / N) in [0.30, 0.36]` (matching white-noise permutation theory `1/3 = 0.3333`), with `OLS` slope of `log2(local_min_1d)` vs `log2(N)` in `[0.92, 1.08]` (`R^2 > 0.99`), compared to `1` minimum on convex controls [pcc:unverified].
- **P3A.2 (`b`-bit Hamming hypercube local-minima proliferation `~ N / (b + 1)`):** Exact strict hypercube local minima satisfy `mean(local_min_ham * (b_eff + 1) / N) in [0.85, 1.15]` (and `mean(local_min_ham / expected_wn_ham) in [0.85, 1.15]`, matching random hypercube white noise `1 / (b + 1)`) [pcc:unverified].
- **P3A.3 (Zero landscape autocorrelation):** Exact lag-`1` autocorrelation `mean |rho_1| < 0.12` and Hamming-`1` autocorrelation `mean |rho_ham1| < 0.08` (indistinguishable from matched random permutations, `mean |Z| < 1.5`), versus `rho_1 > 0.99` on convex controls [pcc:unverified].

## Panel 3B — Cold `E(F_p)` Multi-Start Hill-Climbing, Simulated Annealing, & Gradient-Leakage Wall

- **P3B.1 (Zero cold solves under equal Pollard-rho op budget):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `112` targets), multi-start `1D` hill-climbing (`k +- 2^j`), `b`-bit Hamming coordinate descent (`k ^ 2^j`), and Metropolis simulated annealing solve `0/28` cold curves (`4/4` target curve-solve criterion) [pcc:unverified].
- **P3B.2 (Zero discrete-gradient leakage):** Across `28,000` cold probes (`1,000` per curve), `1D` gradient `L_Q(k + 1) - L_Q(k)` and Hamming gradient `L_Q(k ^ 2^j) - L_Q(k)` exhibit zero predictive correlation with true scalar distance `|k - k^*|` and descent direction: `mean AUC in [0.48, 0.52]`, `mean MI_bc < 0.01` bits (`~ 0.000`), and `max |Z| < 3.5` [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmarks

- **P4.1 (Incumbent Pollard rho vs continuous/local optimizers):** `W = 16` negation Pollard rho achieves `112/112` (`100.0%`) verified `[k_rec]G == Q` cold solves across the `28` curves (`12..18b`) with `OLS` slope in `[0.42, 0.58]` (`~ 0.50`) and `O(1)` RAM, while convex bisection, `L_1`-ISTA, unwrapped binary coordinate descent, multi-start hill-climbing, Hamming coordinate descent, and simulated annealing all score `0/28` cold curves on `E(F_p)` [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 certification):** `lean/ConvexLpSdpGradientRelaxationEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only, certifying `unimodal_at_most_one_local_min`, `two_of_six_orderings_local_min`, `1/(d+1)` hypercube combinatorics, the basin-blindness `Omega(M)` wall, and concrete `secp256k1` lower bounds (`N/3 > 2^{254}`, `N/257 > 2^{247}`) [pcc:unverified].
