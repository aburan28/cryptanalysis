# Preregistered Predictions: `PRIME-WALSH-HARDCORE-HNP-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Exact `F_2^b` FWHT, Low-Degree `W^{<= d}[f]`, & `F_2`-ANF Audit

- **P1.1 (No Goldreich–Levin linear bias on cold `E(F_p)`):** Across all `36` prime-order `E(F_p)` curves (`10..18b`, `j = 0`, `j = 1728` cofactor-2, generic) and all `10` inverse/forward bit predicates (`360` curve-predicate cells), `max_{a != 0} |F(a)| / sqrt(M)` stays statistically indistinguishable from `random_boolean_null` (`mean |Z| < 1.5`, geometric-mean ratio `in [0.90, 1.10]`), and the fitted scaling exponent satisfies `beta_ols in [0.43, 0.55]` (`2 * beta_ols >= 0.86 >> 0.50`) [pcc:unverified].
- **P1.2 (No low-degree Boolean Fourier concentration):** Low-degree weights `W^{=1}[f]`, `W^{<=2}[f]`, `W^{<=3}[f]` match `random_boolean_null` across all `360` cells (`mean |Z| < 1.5`, no monotonic upward trend with `b`) [pcc:unverified].
- **P1.3 (Full `F_2`-ANF algebraic degree — no low-degree collapse):** On all `360` natural `E(F_p)` curve-predicate cells, `deg_{F_2}(f) >= b - 2` (matching random Boolean functions in `{b - 1, b}`), with zero low-degree (`<= b/2`) collapses [pcc:unverified].
- **P1.4 (Positive controls separate cleanly):**
  - `F_p^*` multiplicative control `g_mul(k) = Legendre(g^k)` achieves exact `eps_max = 1.0`, `W^{=1} = 1.0`, `deg_{F_2} = 1`, and `> 50 sigma` separation on all `36/36` primes [pcc:unverified].
  - Planted `F_2`-linear `eps`-noisy control on `X_E` recovers the exact hidden mask `a^*` and exceeds `50 sigma` at `b = 18, eps = 0.25` [pcc:unverified].
  - Planted degree-2 quadratic ANF control achieves exact `deg_{F_2} = 2` and `W^{<=2} = 1.0` on all `36/36` curves [pcc:unverified].
- **P1.5 (Exactness invariants):** Exact `i128` Parseval error `== 0` and direct-sum FWHT cross-check mismatch `== 0` across all curves [pcc:unverified].

## Panel 2 — Live `2*beta` Conversion (`IDEA-20260904-f68c7f`) & Decompression-Charged Advice (`IDEA-20260904-d84512`)

- **P2.1 (Sharp `2*beta` conversion crossover):** Across `16..26b` prime-order `E(F_p)`, live shift-identity phase read-off + Kannan-LLL HNP achieves `>= 95%` verified `[k_rec]G == Q` recovery with fitted query-count OLS slope matching `2 * beta` within `+/- 0.08` for every `beta in {0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35}`: strictly beating matched `W = 16` Pollard rho (`slope ~ 0.50`) for `beta <= 0.20`, tying rho slope at `beta = 0.25` (`slope in [0.44, 0.56]`), and losing strictly to rho for `beta >= 0.30` [pcc:unverified].
- **P2.2 (Distinct-preimage & `2/pi` fixture calibration):** Frozen `v(k) = (-1)^k` fixture reproduces `|fhat((N-1)/2)| = 2/pi` within `1e-3`; Thue–Morse, Rudin–Shapiro, and pure phase-biased oracles at matched `(b = 20, beta = 0.15)` agree within `25%` query cost; majority-vote random self-reduction reproduces the `2 * beta` exponent [pcc:unverified].
- **P2.3 (Cold `E(F_p)` plug-in obstruction):** Plugging Panel 1's measured cold `E(F_p)` bit-predicate exponent into the verified `2*beta` conversion cost yields `2 * beta_ols >= 0.86 >> 0.50` (and raw `18b` `2 * beta_hat >= 0.65 >> 0.50`), quantitatively closing `IDEA-20260904-f68c7f` on coordinate-bit statistics [pcc:unverified].
- **P2.4 (Anomalous positive control vs ordinary `E(F_p)` advice exponent `gamma_C`):** On `12..18b`, the anomalous positive control `T2` (`#E(F_p) = p`) achieves `gamma_C3 >= 0.90` on all bit sizes via the Smart p-adic formal-group logarithm, whereas ordinary `T1`, `NULL-1`, `NULL-2`, and `NULL-3` stay at `|gamma_C| <= 0.05` across `C1, C2, C3` and empirical entropy `H_emp / log2(N) >= 0.95` under `C4` [pcc:unverified].
- **P2.5 (Decompression-charged DP frontier conservation):** Across `20..28b` live E2E DP solves (`100%` `[k_rec]G == Q` verified) and checkpoint strides `m in {1, 2, 4, 8, 16}`, charging decompression `T_decomp` keeps `S_comp * (T_online + T_decomp)^2 / N >= 0.25` in every cell and never beats the `m = 1` uncompressed frontier; on `secp256k1` (`256b`), `log2(S_comp * (T_online + T_decomp)^2) >= 256.0` at every `log2(S) in {32, 48, 64, 80, 96}` [pcc:unverified].

## Panel 3 — Core Lean 4 Formalization

- **P3.1 (Zero-dep Lean 4 formalization):** `lean/WalshHardcoreHnpConversion.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` proved theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
