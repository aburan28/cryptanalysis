# Pre-Registered Predictions (`PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A1 — Stereotyped `e = 3` RSA Coppersmith `LLL`, `24b..48b`):** Across `24/24` (`100.0%`) balanced semiprimes (`24b..48b`) with `|x_0| < M^{0.22} < M^{0.25} < M^{1/3}`, exact `BigInt` Coppersmith `LLL` (`m = 3, t = 2, w = 11`) achieves `R_HG < 1.0`, exact integer vanishing `h(x_0) == 0` over $\mathbb{Z}$, exact `(m_0 + x_0)^3 == C mod M` recovery, OLS log-log `ops` slope `< 0.15` (`<< 0.50`), and beats naive $\sqrt{M}/2$ trial factoring by `50x..10,000x+` across `24b..48b` `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed recovery (`< 24/24`), any `R_HG >= 1.0`, or OLS slope `>= 0.20` `[pcc:unverified]`.

- **P2 (Positive Control A2 — Partial-Key RSA Factoring Coppersmith `LLL`, `24b..48b`):** Across `24/24` (`100.0%`) balanced semiprimes (`24b..48b`) with `~60%` MSBs of $p$ known (`|x_0| < M^{0.20} < M^{1/4}`), exact `BigInt` Coppersmith `LLL` (`m = 6, t = 6, w = 12`) achieves `R_HG < 1.0`, exact integer vanishing `h(x_0) == 0` over $\mathbb{Z}$, exact factorization `p * q == M`, and OLS log-log `ops` slope `< 0.15` (`<< 0.50`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed factorization (`< 24/24`), any `R_HG >= 1.0`, or OLS slope `>= 0.20` `[pcc:unverified]`.

- **P3 (Positive Control B — Planted Tiny-Box Bivariate `S_3` Coppersmith Recovery, `28` Curves `28b..40b`):** On `28/28` (`100.0%`) prime-order curves (`28b..40b`) with planted `Q = P_1 + P_2` satisfying `0 < x_1 < x_2 < floor(p^{0.10})` (strictly inside `7/60 < 1/6 < 1/4`), centered bivariate `S_3^sym` `LLL` (`m = 2, w = 15`) certifies BOTH `R_HG(h_1) < 1.0` AND `R_HG(h_2) < 1.0`, verifies exact `h_1(u_1, u_2) == 0` and `h_2(u_1, u_2) == 0` over $\mathbb{Z}$, extracts exact `{x_1, x_2}` via univariate Sylvester resultant + Vieta (zero brute force), and scales at OLS slope `< 0.15` `[pcc:unverified]`.
  - *Instrument failure threshold:* Recovery `< 28/28`, any `R_HG(h_1) >= 1.0`, or any false positive `[pcc:unverified]`.

- **P4 (Panel 3A — Howgrave–Graham Norm-Ratio Breakdown Across $\beta$):** On `28` cold `28b..40b` curves, `R_HG(beta) < 1.0` (`28/28` certs) holds ONLY below the exact finite-$m = 2$ bivariate ceiling (`beta <= 0.1167 < 1/6 < 1/4`, i.e., `beta in {0.08, 0.10}`), while for ALL `beta in {0.15, 0.20, 0.25, 0.35, 0.50}` on BOTH `28b..40b` and `12b..18b` cold curves, `R_HG` collapses to the trivial constant plateau `sqrt(15) = 3.8730` (`R_HG(h_2) >> 1.0`) with **`0/28` Howgrave–Graham certificates and `0/28` cold recoveries** `[pcc:unverified]`.
  - *Falsification / positive lead:* Any genuine cold integer-root `S_3` recovery at `beta >= 0.35` `[pcc:unverified]`.

- **P5 (Panel 3B — Cold Tiny-Box Density Collapse, `28,000` Cold Targets `12b..18b`):** Across `28,000` cold targets on `28` cold prime-order `12b..18b` curves, empirical decomposition density follows the $p^{2\beta - 1}$ scaling law: OLS slope in `[-0.75, -0.45]` (theory `-0.60`) at `beta = 0.20` (collapsing to `< 0.5%` hits at `18b`), slope in `[-0.80, -0.52]` (theory `-0.67`) at `beta = 1/6`, and constant `O(1)` density (`>= 10%` hits, slope in `[-0.10, +0.10]`) at `beta = 0.50` `[pcc:unverified]`.

- **P6 (Panel 4 — Cold E2E Benchmark: `<-1>` Pollard $\rho$ Beats All Cold Coppersmith Arms `28/28`):** On `28` cold `12b..18b` curves, `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `O(1)` RAM `< 2 KiB`, OLS slope in `[0.42, 0.58]`) wins `28/28` curves against BOTH `cold_s3_bivar_coppersmith_beta50_probe` (`0/28` recoveries) and `cold_s3_tinybox_harvest_ic` (`28/28` verified IC solves at `beta = 0.20` using an idealized `1`-op oracle, OLS harvest slope in `[0.65, 0.95]`, theory `0.80`, strictly slower than `<-1>`-rho on `28/28` curves) `[pcc:unverified]`.

- **P7 (Panel 5 — Core Lean 4 Formalization):** `lean/CoppersmithHowgraveGrahamEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, zero external dependencies, and standard axioms only `[pcc:unverified]`.
