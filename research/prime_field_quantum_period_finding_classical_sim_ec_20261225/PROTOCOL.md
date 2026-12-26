# Protocol: Wave 100C — Prime-Field `E(F_p)` Quantum Period Finding (Shor `QFT_{N x N}` & Simon `H^{\otimes n}`) vs Classical Simulation Obstructions (`PRIME-QUANTUM-PERIOD-FINDING-SHOR-SIMON-CLASSICAL-SIM-EC-20261225`)

- **Study ID:** `PRIME-QUANTUM-PERIOD-FINDING-SHOR-SIMON-CLASSICAL-SIM-EC-20261225`
- **Experiment ID:** `EXP-PQPF-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_quantum_period_finding_classical_sim_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

Shor's 2D Quantum Fourier Transform (`QFT_{N x N}` on `f(a, b) = [a]G + [b]Q`) solves prime-order `E(F_p)` ECDLP in `O((log N)^3)` quantum gates, and Simon's `H^{\otimes n}` solves `f(x) = f(x ^ s)` in `O(n)` quantum queries. This study methodically tests and formally separates **why** every classical simulation of quantum period finding — exact state-vector `QFT` / full-table 2D-DFT, classical sub-birthday Monte-Carlo Fourier sampling, and low-rank MPS / tensor-network bipartite Schmidt compression — hits an exact classical `Omega(sqrt(N))` collision wall or `Omega(N)` entanglement-rank wall on cold prime-order `E(F_p)` [pcc:unverified].

The experiment is structured into **five preregistered panels**:

1. **Panel 1 (Positive Control A — Live Exact State-Vector Simon `H^{\otimes n}` & 2D Shor `QFT_{N x N}`):**
   - **Panel 1A (Simon's `H^{\otimes n}`):** Across `n in {4, 6, 8, 10}` (`8` instances per `n`, `32` instances total), run exact `2^n`-amplitude complex state-vector Hadamard simulation (`H^{\otimes n}` on collapsed coset `(|x_0> + |x_0 ^ s>)/sqrt(2)`) + exact `GF(2)` Gaussian elimination, certifying `32/32` (`100.0%`) exact secret recovery in `~ n + 2` quantum queries (`OLS` query exponent in `n` `<< 0.50`) against matched classical birthday collision search (`Omega(2^{n/2})`) [pcc:unverified].
   - **Panel 1B (2D Shor `QFT_{N x N}` on Real Prime-Order `E(F_p)`):** Across `16` real prime-order short-Weierstrass curves `E(F_p)` (`p in [11, 67]`, `N <= 73`), compute the exact collapsed-output 2D `QFT_{N x N}` (convention `QFT_N \otimes QFT_N^\dagger`, kernel `exp(2 pi i (v*a - u*b)/N)`, equivalently re-indexed `(u, v) = (-w_b mod N, w_a)` of `QFT_N \otimes QFT_N`) on `|psi_P> = (1/sqrt(N)) sum_{a + k*b == c mod N} |a, b>`, verifying exact constructive interference `P(u, v) = 1/N` on all `N` ridge pairs `u + k*v == 0 mod N`, exact destructive cancellation `P(u, v) < 1e-12` on all `N^2 - N` off-ridge pairs, and `16/16` (`100.0%`) exact `k = (-u) * v^{-1} mod N` recovery in **`1` quantum measurement** (`100.0%` conditioned on `v != 0`) [pcc:unverified].
2. **Panel 2 (Positive Control B — Classical `O(N^2)` Full-Table 2D-DFT & `O(1)` Classical Phase-Known Linear Signal):**
   - **Panel 2A:** Run classical full-table 2D-DFT on the same `16` small prime-order curves (`p in [11, 67]`), verifying `16/16` (`100.0%`) ridge recovery at classical oracle cost `Theta(N^2)` (`OLS = 2.00 >> 0.50`) [pcc:unverified].
   - **Panel 2B:** Across `24` primes (`12..20b`), recover secret `k` from a classical additive phase-known signal `s(x) = exp(2 pi i k x / p)` (`F_p^+` linear phase) in `O(1)` (`2` evaluations, `24/24` = `100.0%`, `OLS = 0.00`) [pcc:unverified].
3. **Panel 3A (Classical Collisionless Sub-Birthday Monte-Carlo Fourier Flatness Wall):**
   - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` curves per bit size `b in {12..18}`), sample `M = floor(N^{0.35})` classical random oracle queries `(a_i, b_i, P_i = [a_i]G + [b_i]Q)` strictly below the `Omega(sqrt(N))` birthday threshold.
   - Separate collision-free runs (`0` collisions) from any rare collision runs (`>= 1` collision).
   - On every collision-free fiber (`|S_P| = 1`), evaluate the exact per-fiber squared Fourier power `|sum_{i : P_i = P} exp(2 pi i (v*a_i - u*b_i)/N)|^2` across `128` on-ridge and `128` off-ridge frequency pairs, verifying **exact flat spectrum `== 1.000000`** (`max |SNR - 1.0| < 1e-12`, `0.000000` bits of ridge signal before a birthday collision) [pcc:unverified].
   - Also measure an incoherent fiber-grouped estimator and a coordinate-weighted coherent Monte-Carlo estimator (`w(P_i) = (-1)^{LSB(x(P_i))}`), recording ROC `AUC`, Miller–Madow bias-corrected mutual information `MI_bc` (in bits), and cold curve solve count (`0/28` solved by sub-birthday classical Fourier sampling) [pcc:unverified].
4. **Panel 3B (Maximal Bipartite Entanglement / Schmidt Rank `chi = N` Tensor-Network Wall):**
   - On the `16` small prime-order curves (`p in [11, 67]`, `N <= 73`), explicitly materialize the dense `N^2 x N` bipartite amplitude matrix `M_{(a, b), P}` of `|psi> = (1/N) sum_{a, b} |a, b> |f(a, b)>`, compute the exact `N x N` Gram matrix `G = M^T M`, and extract its exact eigenvalues via a zero-dep Jacobi symmetric eigensolver.
   - Verify `16/16` (`100.0%`) curves saturate exact maximal Schmidt rank `rank = N` (`100.0%` singular values equal to `1/sqrt(N)` within `1e-12`), exact maximal von Neumann entanglement entropy `S_vN == log2(N)` bits (`S_vN / log2(N) = 1.000000`), and exact Eckart–Young truncation fidelity `F(chi) = chi / N` (`0/16` curves exceed `chi / N` for any `chi < N`) [pcc:unverified].
   - Include low-rank positive controls (`chi = 1` constant oracle with `S_vN = 0.0` bits, and `chi = 4` small-image oracle with `S_vN = 2.0` bits) to calibrate the dense SVD/entropy harness [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head Benchmarks):**
   - Across the `28` cold prime-order curves (`12..18b`), run `W = 16` cycle-free negation Pollard rho (`4` independent targets per curve, `112/112` exact `[k_rec]G == Q` verified, `O(1)` RAM, `OLS ~ 0.50`) head-to-head against:
     - Classical full-table 2D-DFT (`Omega(N^2)` oracle ops & `Omega(N)`/`Omega(N^2)` RAM, `OLS = 2.00`),
     - Classical sub-birthday Monte-Carlo QFT sampling (`0/28` solves, exact flat spectrum `= 1.0`),
     - Classical MPS bond-dimension floor `chi = N` (`OLS = 1.00 >> 0.50`, and `secp256k1` `chi > 2^{255}` vs `2^{128}` rho) [pcc:unverified].
6. **Panel 5 (Core Lean 4 Formalization):**
   - File: `research/prime_field_quantum_period_finding_classical_sim_ec_20261225/lean/QuantumPeriodFindingClassicalSimEcWall.lean`
   - Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `0 sorry`, NO custom `axiom`, NO `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.
   - Target: `>= 150` public constructive theorems formalizing Shor hidden-subgroup equivalence & ridge inversion, Simon `GF(2)^n` phase cancellation, the Exact Classical Collisionless Flatness Theorem (zero Fourier interference without a birthday collision), maximal bipartite Schmidt rank `N` & Eckart–Young truncation fidelity bound `<= chi / N`, and concrete `secp256k1` certification (`chi > 2^{255}`, `N^2 > 2^{510}`, `+127` / `+382` bits worse than Pollard rho) [pcc:unverified].

## 2. Reproducibility, Verification & Invalidation Rules

- `SEEDS.json` is frozen in Commit 1 and never modified in subsequent commits.
- Every curve in Panels 1B, 2A, 3A, 3B, and 4 is verified prime-order (`#E(F_p) = N` prime, `[N]G = O`, `G != O`) via exact deterministic arithmetic.
- Every recovered discrete logarithm `k_rec` is independently verified by checking `[k_rec]G == Q` (or `f(0) == f(s_rec)` with `s_rec != 0` for Simon).
- **Invalidation triggers:**
  - Any state-vector unitarity/probability-sum error `> 1e-10` in Panel 1A or 1B.
  - Any off-ridge probability `>= 1e-12` in Panel 1B or any recovery failure in Panel 1A (`< 32/32`), Panel 1B (`< 16/16`), Panel 2A (`< 16/16`), or Panel 2B (`< 24/24`).
  - Any collision-free fiber in Panel 3A with `|SNR - 1.0| >= 1e-12`.
  - Any dense Gram matrix `G = M^T M` eigenvalue deviating from `1/N` by `>= 1e-12` on prime-order `E(F_p)` in Panel 3B, or failure of the low-rank (`chi = 1`, `chi = 4`) controls.
  - Any unverified Pollard rho solve in Panel 4 (`< 112/112`).
  - Any `sorry`, custom `axiom`, `native_decide`, or non-standard axiom in Lean 4, or `< 150` public theorems.
- Every empirical number, ratio, slope, count, or timing claim across `PROTOCOL.md`, `PREDICTIONS.md`, `EXP-PQPF-001.yaml`, `REPORT.md`, `docs/ACTIVE.md`, and the PR description carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
