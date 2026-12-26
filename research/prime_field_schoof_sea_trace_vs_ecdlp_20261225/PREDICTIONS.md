# Pre-Registered Predictions (`PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Exact Schoof Point Counting & Elkies/Atkin Factorization):** Across all `28` prime-order curves (`12..22b`) and all `36` point-counting curves (`12..30b`), zero-dep Schoof recovers `#E_schoof == #E_exact` on `28/28` (`100.0%`) and `36/36` (`100.0%`) curves with `0` errors. Schoof's OLS log-log `ops30` scaling exponent falls strictly `< 0.30` (expected `[0.12, 0.28]`, `<< 0.50`), crossing and beating `O(p^{1/2})` point counting (`hasse_interval_scan_p12` and `full_range_bsgs_p12`, OLS `[0.46, 0.54]`) cleanly. Across all Elkies `(curve, ell)` pairs (`ell in {3, 5, 7}`), Cantor–Zassenhaus factorization extracts `100.0%` exact degree-`(ell-1)/2` kernel factors `h_ell(x) | tilde_psi_ell(x)` with `100.0%` exact Frobenius eigenvalues (`lambda_1 + lambda_2 == t mod ell`, `lambda_1 * lambda_2 == p mod ell`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any `#E_schoof != #E_exact`, any CZ/Elkies verification failure, or Schoof OLS `ops30` slope `>= 0.30` `[pcc:unverified]`.

- **P2 (Positive Control B — Composite-Order `ell | #E(F_p)` Pohlig–Hellman Local `k mod ell` Extraction):** Across all `24` composite-order `13`-smooth curves (`12..20b`), cofactor projection `[#E/ell]Q` recovers `k mod ell` with `100.0%` accuracy (`MI_norm = 1.0000`, `AUC = 1.0000`, `1.0000` bits on binary `k mod 2` / indicator labels). Live Pohlig–Hellman CRT verifies `24/24` `[k_rec]G == Q` with OLS `ops30` slope `< 0.20` (expected `[0.04, 0.18]`, `<< 0.50`), beating matched `W = 16` `<-1>`-Pollard rho (`24/24` verified, OLS `[0.44, 0.56]`) by `10x..100x+` at `16..20b` `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed composite solve, `MI_norm < 0.999`, or Pohlig–Hellman OLS slope `>= 0.20` `[pcc:unverified]`.

- **P3 (Cold Prime-Order `E(F_p)` Disjointness, Vélu Elkies Invariance, & Zero Leakage):** Across all `28` cold prime-order curves (`12..18b`):
  - **P3A:** `0/168` `(curve, ell)` pairs (`ell in {2, 3, 5, 7, 11, 13}`) have any root of `psi_ell` in `X(E(F_p))` (`100.0%` `E(F_p)[ell] = {O}` disjointness) `[pcc:unverified]`.
  - **P3B:** Across all `>= 60` Elkies `(curve, ell)` pairs (`ell in {3, 5, 7}`), explicit Vélu pushforward `phi_ell: E -> E'` verifies `100.0%` on-curve image, `100.0%` `#E'(F_p) == #E(F_p) = N`, and `100.0%` `phi_ell([k]G) == [k]phi_ell(G)` (`0` change in `k mod N`) `[pcc:unverified]`.
  - **P3C:** Across `28,000` cold targets (`1,000`/curve), every observable (`psi_ell_val`, `psi_ell_leg`, `h_ell_val`, `h_ell_leg`) vs `k mod ell` (`ell in {2, 3, 5, 7}`) yields `AUC in [0.493, 0.507]` and Miller–Madow bias-corrected `MI_bc <= 0.0002` bits (vs `1.0000` normalized MI on Panel 2 composite controls) `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any cold observable achieving `|AUC - 0.50| > 0.015` or `MI_bc > 0.005` bits consistently across curves `[pcc:unverified]`.

- **P4 (Live ECDLP Arms on `28` Cold Prime-Order Curves `12..18b`):** Across all `112` seeded targets per arm (`336/336` verified `[k_rec]G == Q`) `[pcc:unverified]`:
  - `pollard_rho_w16_neg` scales at OLS `ops30` slope in `[0.45, 0.55]` (`~0.50`) `[pcc:unverified]`.
  - `elkies_isogeny_pushforward_rho` scales at the identical `~0.50` exponent (`[0.44, 0.56]`, rho step ratio in `[0.90, 1.10]`) with strict `> 1.0x` total `ops30` overhead from Elkies/Vélu precomputation `[pcc:unverified]`.
  - `divpoly_guided_rho_w16` scales at the identical `~0.50` exponent (`[0.45, 0.55]`) with strict `> 2.0x` `fmul` overhead (expected `3x..8x`) from per-step `psi_3`/`psi_5` evaluation `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If `elkies_isogeny_pushforward_rho` or `divpoly_guided_rho_w16` achieved OLS `ops30` slope `< 0.43` or beat `pollard_rho_w16_neg` by `> 1.25x` in total `ops30` `[pcc:unverified]`.

- **P5 (Zero-Dependency Core Lean 4 Formalization):** `lean/SchoofSeaFrobeniusVsEcdlp.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, and standard axioms only, machine-checking Frobenius characteristic identities, Elkies Vieta/discriminant identities, Hasse–CRT uniqueness, the coprime mod-`ell` non-definability wall, and coprime isogeny DLP preservation `[pcc:unverified]`.
