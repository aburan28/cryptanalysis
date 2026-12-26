# Preregistered Predictions: `PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225`

Frozen in Commit 1 prior to executing any experiment or observing any output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Live `LWE` Kannan-Embedding `LLL` & Babai `CVP` Positive Control A (`24` Primes `12b..22b`, `n = 4, m = 8`)

- **P1.1 (Low-noise exact recovery & `O(1)` scaling):** At `B = floor(q^{0.20})`, Kannan-`LLL` + Babai `CVP` recovers exact `s in F_q^4` on `24/24` (`100.0%`) primes with `||e||_2 / GH(L) < 0.35`, mean unique-SVP gap `GH(L) / ||e||_2 > 2.5`, and `log2(ops)` vs `log2(q)` OLS slope in `[-0.10, +0.15]` (`<< 0.50`) [pcc:unverified].
- **P1.2 (Sharp Gaussian-heuristic phase transition):** Across the `240`-instance noise sweep (`B_ratio in {0.10..2.20}`), recovery rate collapses sharply from `>= 95%` for `B_ratio <= 0.25` (`||e||_2 / GH < 0.30`) down to `<= 15%` for `B_ratio >= 1.25` (`||e||_2 / GH > 1.15`) and `0%` at `B_ratio = 2.20` [pcc:unverified].

## Panel 2 — Live Biased-Nonce ECDSA / `HNP` Kannan-`LLL` Positive Control B (`24` Curves `14b..22b`, `m = 6`)

- **P2.1 (Biased-nonce exact recovery & `> 50x` speedup over Pollard rho at `22b`):** With `1 <= k_i <= min(N/16, floor(N^{0.60}))` (`>= 4` zero MSBs), Kannan-`LLL` + Babai `CVP` recovers exact `[d_rec]G == Q` on `24/24` (`100.0%`) curves with `OLS` slope in `[-0.10, +0.15]` (`<< 0.50`), beating matched `W = 16` Pollard rho (`48/48` verified) by `> 50x` in group-op equivalents at `22b` [pcc:unverified].
- **P2.2 (Unbiased-nonce collapse):** On the exact same `24` curves with unbiased nonces `k_i in [1, N-1]`, recovery collapses to `0/24` (`0.0%`) [pcc:unverified].

## Panel 3 — Cold Prime-Order `E(F_p)` Coordinate-`LWE`/`HNP` Non-Linearity & Minkowski Wall (`28` Curves `12b..18b`)

- **P3.1 (Uniform noise ceiling on all `28,000` cold targets):** Across all `3` coordinate encodings (`enc1_linear_x`, `enc2_mult_lwe`, `enc3_add_defect`) and all `28,000` cold targets, mean `R_unif = ||e||_2 / (sqrt(m) * M / sqrt(12))` sits in `[0.95, 1.05]`, `100.0%` (`28,000/28,000`) exceed `GH(L)` (`mean ||e||_2 / GH(L) >= 4.0 >> 1.0`), `|AUC - 0.50| <= 0.02`, and `MI_bc <= 0.01` bits [pcc:unverified].
- **P3.2 (Live cold Kannan-`LLL` & Babai `CVP` zero solves):** Across all `280` live cold-lattice trials (`28` curves x `10` targets), `||v_1|| / GH(L)` sits in `[0.75, 1.35]` (matching the Gaussian heuristic floor with zero planted unique-SVP gap), and exact recoveries equal `0/280` (`0/28` curves) [pcc:unverified].
- **P3.3 (Unique-SVP gap collapse calibration):** Mean `GH / ||e||` exceeds `2.5` on both low-noise `LWE` and biased `HNP` positive controls, whereas cold `E(F_p)` coordinate lattices and unbiased `HNP` collapse below `0.30` (`||b_2^*|| / ||v_1|| ~ 1.0..1.3`, zero planted gap) [pcc:unverified].

## Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Controls)

- **P4.1 (Generic wall vs `O(1)` controls):** `lwe_kannan_lll_o1_control` (`24/24`) and `ecdsa_biased_hnp_lll_o1_control` (`24/24`) achieve `OLS` slope `<= 0.15`; `cold_ec_pollard_rho_w16_neg` achieves `112/112` (`100.0%`) verified solves with `OLS` slope in `[0.42, 0.58]` and `O(1)` memory; both `cold_ec_coord_lwe_kannan_probe` and `cold_ec_unbiased_hnp_probe` achieve `0/28` curves (`0/280` trials) solved [pcc:unverified].

## Panel 5 — Zero-Dependency Core Lean 4 Formalization

- **P5.1 (Constructive proof suite):** `lean/LweKannanHnpVsColdEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public theorems, `0 sorry`, no custom `axiom`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].
