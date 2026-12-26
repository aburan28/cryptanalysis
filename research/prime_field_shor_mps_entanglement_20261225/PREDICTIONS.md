# Pre-Registered Predictions (`PRIME-SHOR-MPS-ENTANGLEMENT-20261225`)

All quantitative ranges and falsification thresholds below are frozen in Commit 1 prior to implementation and execution (`[pcc:unverified]`).

- **P1 (Positive-Control Calibration — `pow2_period_ctrl` & `anomalous_linear_ctrl`):**
  - On all `5` bit-lengths `b in {6, 7, 8, 9, 10}` and all interleaved cuts `c = 1..b-1`, `pow2_period_ctrl` (`y = (a + s) mod 2^b`) achieves exact Schmidt rank `chi_max == 2`, `S_1(c) <= 1.000000` bits, and exact Eckart–Young fidelity `F(chi = 2) == 1.000000` (within `1e-11`), while its `b`-qubit linear phase state has exact `chi == 1` and `S_1 == 0.0` (`[pcc:unverified]`).
  - On all `10` anomalous curves (`#E(F_p) = p`, `2` per bit-length `6..10b`), Smart's normalized linear lift (`c_an = 1`) achieves exact `chi == 1`, and the small-multiplier lift (`c_an = 3`) maintains bounded constant interleaved midpoint rank `chi(b/2) <= 28` independent of `b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any deviation from `chi_max == 2` on `pow2_period_ctrl` or `chi == 1` on `c_an = 1` invalidates the entanglement pipeline (`[pcc:unverified]`).

- **P2 (2b-Qubit Interleaved `|psi_E>` & `|psi_coset>` Volume-Law Entanglement Ceiling, `6..10b`):**
  - Across all `20` prime-order `E(F_p)` curves (`6..10b`), the interleaved `2b`-qubit oracle state `|psi_E>` at midpoint cut `c = floor(b/2)` saturates the sparse-bipartite volume-law regime with `chi(floor(b/2)) > 0.35 * N` (strictly exceeding `sqrt(N)` at every bit-length `6..10b`), OLS log-log slope of `chi_99` vs `b` in `[0.85, 1.15]` (scaling as `Theta(N)`), and `F(chi = 8)` collapsing below `0.15` by `b = 10` (`[pcc:unverified]`).
  - At the full register cut `A | B`, `|psi_E>` matches the exact 2-to-1 analytic rank `chi(A|B) == (N + 1) / 2` and `S_1(A|B) == log2(N) - (N - 1)/N` to `< 1e-10` on all `20/20` curves, while `random_bijection_null` achieves exact `chi(A|B) == N` and `S_1(A|B) == log2(N)` (`[pcc:unverified]`).
  - For Shor's post-measurement coset state `|psi_coset(k)>`: generic full-width keys `k_rand` exhibit volume-law interleaved rank `chi(floor(b/2)) > 0.25 * N` (growing linearly with `N`), whereas low-width `k = 3` exhibits carry-bounded `b`-independent rank `chi(floor(b/2)) <= 28` (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If `|psi_E>` interleaved `chi_99` grows with slope `< 0.45` vs `b` or retains `F(chi = 8) > 0.50` at `b = 10` (`[pcc:unverified]`).

- **P3 (b-Qubit Phase-Oracle `|phi_E>` Exact Page-Law Saturation & Null Equivalence, `6..18b`):**
  - Across both Panel 1 (`20` curves, `6..10b`) and Panel 2 (`36` curves, `10..18b`), the `b`-qubit phase-oracle state `|phi_E>` at midpoint cut `c = floor(b/2)` (`D_L = 2^{floor(b/2)} ~ sqrt(N)`) achieves `100%` rank saturation (`chi(floor(b/2)) == D_L`), Page-law normalized entropy `S_1(floor(b/2)) / floor(b/2)` rising toward `1.0` (exceeding `0.85` at `b = 18`), mean Z-score vs `random_bijection_null` within `|Z| < 2.5`, and OLS log-log slopes of both `chi_50` and `chi_99` vs `b` in `[0.45, 0.55]` (confirming `Theta(sqrt(N))`, matching exact `+0.50` theory) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If `|phi_E>` departs from `random_bijection_null` by `|Z| > 3.5` systematically across bit-lengths or exhibits `chi_50` slope `< 0.40` vs `b` (`[pcc:unverified]`).

- **P4 (Panel 2 Classical MPS Cost vs Matched `W = 16` Pollard Rho, `10..18b`):**
  - All `144/144` matched `W = 16` cycle-free Pollard rho solves (`36` curves x `4` targets) succeed and verify `[x_rec]G == Q` with `S_rho = T_rho / sqrt(N)` in `[1.0, 2.2]` (OLS log-log slope of `T_rho` vs `b` in `[0.45, 0.55]`) (`[pcc:unverified]`).
  - Classical MPS contraction cost at `chi_0.5` (`F(chi) >= 0.50`) scales with OLS log-log slope in `[0.90, 1.10]` for `chi_0.5^2` (`Theta(N)`) and `[1.35, 1.65]` for `chi_0.5^3` (`Theta(N^{3/2})`), strictly exceeding Pollard rho by `> 10x` on `chi_0.5^2` and `> 1000x` on `b * chi_0.5^3` by `b = 18` (`[pcc:unverified]`).

- **P5 (Core Lean 4 Formalization):**
  - `lean/ShorMpsEntanglementBarrier.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` constructive/algebraic theorems, `0 sorry`, zero custom axioms, and zero `native_decide` (`[pcc:unverified]`).
