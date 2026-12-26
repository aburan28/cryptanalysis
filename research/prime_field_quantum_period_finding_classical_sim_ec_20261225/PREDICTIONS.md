# Preregistered Predictions: `PRIME-QUANTUM-PERIOD-FINDING-SHOR-SIMON-CLASSICAL-SIM-EC-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A: Live Exact State-Vector Simon `H^{\otimes n}` & 2D Shor `QFT_{N x N}`

- **P1.1 (Simon `H^{\otimes n}` exact recovery & exponential separation):** Across all `32` instances (`n in {4, 6, 8, 10}`, `8` per `n`), exact complex state-vector `H^{\otimes n}` simulation + `GF(2)` Gaussian elimination achieves `32/32` (`100.0%`) exact secret recovery `s_rec == s` with mean quantum queries in `[n - 0.5, n + 2.5]`, max off-orthogonal probability `< 1e-12`, and query-count log2 OLS slope in `n` strictly `< 0.30 << 0.50` (vs matched classical birthday collision search scaling at `OLS in [0.40, 0.60]`) [pcc:unverified].
- **P1.2 (2D Shor `QFT_{N x N}` exact constructive/destructive interference on real `E(F_p)`):** Across all `16` real prime-order curves (`p in [11, 67]`, `N <= 73`), exact collapsed-output 2D `QFT_{N x N}` achieves `max |P_ridge(u, v) - 1/N| < 1e-12` on all `N` ridge pairs `u + k*v == 0 mod N`, `max P_offridge(u, v) < 1e-12` on all `N^2 - N` off-ridge pairs, and `16/16` (`100.0%`) exact `k = (-u) * v^{-1} mod N` recovery in `1` quantum measurement (`100.0%` conditioned on `v != 0`) [pcc:unverified].

## Panel 2 — Positive Control B: Classical `O(N^2)` Full-Table 2D-DFT & `O(1)` Phase-Known Linear Signal

- **P2.1 (Classical full-table 2D-DFT recovers ridge at `Theta(N^2)` cost):** On all `16` small prime-order curves (`p in [11, 67]`), classical full-table 2D-DFT recovers `16/16` (`100.0%`) verified keys `[k_rec]G == Q` with oracle-evaluation OLS slope `= 2.000` (`[1.99, 2.01] >> 0.50`) and naive DFT arithmetic OLS slope `= 3.000` (`[2.99, 3.01]`) [pcc:unverified].
- **P2.2 (Classical `O(1)` linear phase control):** Across all `24` primes (`12..20b`), classical additive phase-known recovery (`exp(2 pi i k x / p)`) achieves `24/24` (`100.0%`) exact recovery in `2` evaluations (`OLS = 0.000`) [pcc:unverified].

## Panel 3A — Classical Collisionless Sub-Birthday Monte-Carlo Fourier Flatness Wall

- **P3A.1 (Exact collisionless flat spectrum):** Across all `28` cold prime-order `E(F_p)` curves (`12..18b`, `M = floor(N^{0.35})`), every collision-free fiber (`|S_P| = 1`) achieves exact constant Fourier power `1.000000` across all `256` on-ridge and off-ridge probe frequencies (`max |SNR - 1.0| < 1e-12`), yielding exact `0.000000` bits of ridge signal before a classical birthday collision occurs [pcc:unverified].
- **P3A.2 (Zero sub-birthday cold solves & null ROC/MI):** Classical sub-birthday Monte-Carlo Fourier sampling solves `0/28` cold curves (`0.0%`) on collision-free runs, with fiber-grouped `AUC = 0.500` & `MI_bc = 0.000` bits and coordinate-weighted coherent `AUC in [0.45, 0.55]` & `mean MI_bc <= 0.02` bits [pcc:unverified].

## Panel 3B — Maximal Bipartite Entanglement / Schmidt Rank `chi = N` Tensor-Network Wall

- **P3B.1 (Exact maximal Schmidt rank `N` & von Neumann entropy `log2(N)`):** Across all `16` small prime-order curves (`p in [11, 67]`, `N <= 73`), dense `G = M^T M` eigendecomposition certifies `16/16` (`100.0%`) exact Schmidt rank `rank = N`, `100.0%` singular values within `1e-12` of `1/sqrt(N)`, exact entropy saturation `S_vN / log2(N) = 1.000000` (`max |S_vN - log2(N)| < 1e-12`), and `0/16` curves achieving rank-`chi` MPS truncation fidelity `> chi / N + 1e-12` for any `chi < N` [pcc:unverified].
- **P3B.2 (Low-rank positive controls calibrate exact SVD):** Constant oracle control yields `rank = 1`, `S_vN = 0.000` bits, `F(1) = 1.000`; `d = 4` small-image control yields `rank = 4`, `S_vN = 2.000` bits, `F(4) = 1.000` [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmarks

- **P4.1 (`W = 16` negation Pollard rho dominates all classical QFT simulators):** Across all `28` cold curves (`12..18b`), `W = 16` negation Pollard rho achieves `112/112` (`100.0%`) verified `[k_rec]G == Q` solves at `O(1)` memory with ops OLS slope in `[0.42, 0.58]` (`~ 0.50`), beating classical full-table 2D-DFT (`OLS = 2.00`) by `> 10^6x` at `18b`, classical MPS bond-dimension floor `chi = N` (`OLS = 1.00 >> 0.50`), and classical sub-birthday Monte-Carlo QFT sampling (`0/28` solves) [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Core Lean 4 proof):** `lean/QuantumPeriodFindingClassicalSimEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, including exact Shor hidden-subgroup/ridge inversion, Simon phase cancellation, Exact Classical Collisionless Flatness, maximal Schmidt rank `N` + Eckart–Young `<= chi / N` fidelity bound, and `secp256k1` certification (`chi > 2^{255}`, `N^2 > 2^{510}`) [pcc:unverified].
