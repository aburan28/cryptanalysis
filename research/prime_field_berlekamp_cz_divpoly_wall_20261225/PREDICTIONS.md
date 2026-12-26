# Preregistered Predictions: `PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225`

Frozen in Commit 1 prior to running any experiment or generating empirical outputs. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Berlekamp Frobenius Matrix `Q - I` & Cantor–Zassenhaus Parity)

- **P1.1 (Exact 100% Berlekamp-vs-CZ parity):** Across all `96` planted polynomials (`deg d in {4, 8, 12, 16, 24}`, `12b..20b` primes), Berlekamp and Cantor–Zassenhaus return identical sorted monic irreducible factorizations on `96/96` (`100.0%`) instances, with `96/96` exact product reconstruction and `96/96` exact `dim ker(Q - I) == num_irreducible_factors` [pcc:unverified].
- **P1.2 (Polynomial `O(log p)` scaling):** Fitted OLS scaling slope of `log_2(fmul)` vs `log_2(p)` across `12b..20b` at fixed degree satisfies `OLS < 0.12 << 0.50` for both Berlekamp and Cantor–Zassenhaus [pcc:unverified].

## Panel 2 — Positive Control B (Live `N`-Free Small-Known-`k` Curve Division `[k]^{-1} Q`)

- **P2.1 (Exact 100% `N`-free curve division):** Across all `28` cold prime-order `E(F_p)` curves (`12b..18b`) and `k in {2, 3, 5, 7}` (`112` pairs x `10` targets = `1,120` tests), root-finding on `F_k(x) = phi_k(x) - x(Q) psi_k(x)^2` (with zero knowledge of `N`) yields a unique `F_p`-rational root `x(P) == x([k^{-1} mod N]Q)` and verifies `[k]P == Q` on `1,120/1,120` (`100.0%`) tests [pcc:unverified].
- **P2.2 (Exact `deg(F_k) = k^2` and `O(log p)` scaling):** Constructed `F_k(x)` achieves exact degrees `4, 9, 25, 49` for `k = 2, 3, 5, 7` on all `1,120/1,120` instances, and fitted OLS scaling slope of `log_2(fmul)` vs `log_2(N)` satisfies `OLS < 0.12 << 0.50` [pcc:unverified].

## Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`28` Curves, `12b..18b`)

- **P3.1 (Unique `E(F_p)` root and `Q`-invariant splitting pattern):** Across all `28` curves x `500` cold targets (`14,000` targets per `k in {2, 3, 5}` = `42,000` factorizations), `F_k(x)` has exact `1` linear factor `(x - x([k^{-1}]Q))` on `100.0%` of instances (`0` extra `E(F_p)` or twist roots), and `dim ker(Q - I)` plus the full irreducible degree partition are `100.0%` constant across targets within each curve [pcc:unverified].
- **P3.2 (Zero key leakage):** Both `dim ker(Q - I)` / non-linear degree profile and `Q`-varying Frobenius trace `Tr(Q)` achieve `AUC in [0.493, 0.507]` and bias-corrected mutual information `MI_bc <= 0.0002` bits against `dlog_G(Q)` (`MSB`, `LSB`, `dlog mod 3`) [pcc:unverified].
- **P3.3 (Exact quadratic/cubic degree wall):** Constructed `F_k(x)` for `k = 1..15` satisfies `deg(F_k) == k^2` (`OLS = 2.0000`) and cumulative batch degree `D_cum(M) = sum_{j=1}^M j^2 = M(M+1)(2M+1)/6` (`15/15` exact identity, cubic OLS slope `~ 3.00`, implying `Omega(N^3)` for full-range ECDLP) [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks (`28` Curves `12b..18b`, `100%` Verified)

- **P4.1 (`small_k_divpoly_cz_control`):** Verifies `28/28` curves (`112/112` trials) with `OLS < 0.12 << 0.50` [pcc:unverified].
- **P4.2 (`pollard_rho_w16_neg` wins all cold ECDLP arms):** Verifies `112/112` solves (`[k_rec]G == Q`), `OLS ~ 0.50` (`in [0.42, 0.58]`), `O(1)` memory, beating both cold competitors on `28/28` curves [pcc:unverified].
- **P4.3 (`berlekamp_splitting_guided_rho`):** Verifies `112/112` solves with identical `~0.50` step slope (`in [0.42, 0.58]`) and `> 50x` Berlekamp Frobenius-matrix `fmul` overhead relative to `pollard_rho_w16_neg` [pcc:unverified].
- **P4.4 (`divpoly_sequential_cz_scan`):** Verifies `112/112` solves with `OLS ~ 1.00` (`in [0.90, 1.10]`), losing `28/28` curves to `pollard_rho_w16_neg` by `> 100x` at `18b` [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 formalization):** `lean/BerlekampCzDivPolyWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, no custom `axiom`, and no `native_decide` [pcc:unverified].
