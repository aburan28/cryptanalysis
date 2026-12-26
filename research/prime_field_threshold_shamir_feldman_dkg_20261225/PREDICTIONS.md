# Pre-Registered Predictions (`PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Exact `t`-Share Shamir + Feldman & Pedersen VSS Positive Control A, `24` curves `12b..22b`):**
  - Feldman VSS verification passes on `100.0%` of honest shares and rejects `100.0%` of corrupted shares across `(t, n) in {(2,3), (3,5), (4,7), (5,9)}` (`384` VSS trials).
  - Exact `O(t^2)` Lagrange reconstruction recovers `100.0%` (`384/384`) of secrets with OLS exponent in `[-0.02, 0.02]` in `log2(N)`, beating matched `W = 16` Pollard rho (`96/96` verified) by `> 100x` at `22b`.
  - Pedersen VSS passes `100.0%` of honest checks, trapdoor equivocation forges `100.0%` (`384/384`) arbitrary openings in `O(1)`, and discrete-log binding extracts the exact trapdoor `s` on `100.0%` (`384/384`) of double-openings `[pcc:unverified]`.
  - *Invalidation threshold:* Any `< 100%` honest pass/recovery or `22b` Lagrange speedup `<= 100x` `[pcc:unverified]`.

- **P2 (Panel 2 — Active Fault Degree-Drop & Biased Top-Coefficient Collapse Positive Control B, `24` curves `12b..22b`):**
  - Dealer degree-drop fault (`a_{t-1} = 0`, `C_{t-1} = O`) achieves `100.0%` (`96/96`) verified `k` recovery from `t - 1` shares in `O((t-1)^2)`.
  - Biased top-coefficient (`0 <= a_{t-1} < floor(sqrt(N))`) achieves `100.0%` (`96/96`) verified `k` recovery via live Pollard Kangaroo with strictly sub-rho OLS slope in `[0.20, 0.30]` vs. `[0.45, 0.55]` for matched Pollard rho `[pcc:unverified]`.
  - *Invalidation threshold:* Any `< 100%` verified recovery or Kangaroo OLS slope `>= 0.35` `[pcc:unverified]`.

- **P3 (Panel 3 — Cold `(t-1)`-Share + Feldman Transcript Simulator Identity & Zero-Leakage Wall, `28` curves `12b..18b`, `28,000` Transcripts):**
  - Simulator identity `C_j == [a_j^{(0)}]G + [ell_j]Q` holds on **`28,000 / 28,000` (`100.00%`)** of cold Feldman transcripts across all `4` thresholds.
  - Zero-leakage audit yields `|AUC - 0.50| < 0.02` and bias-corrected mutual information `MI_bc < 0.01` bits across `(t-1)` shares and Feldman commitment `x`-coordinates, contrasting sharply with the `t`-share positive control (`AUC = 1.0000`, `MI_bc >= 0.99` bits).
  - Pedersen ZK simulator identity holds on `2,800/2,800` (`100.0%`) transcripts, and `m`-of-`m` additive DKG split collapses identically (`2,800/2,800`, `100.0%`, `|AUC - 0.50| < 0.03`, `MI_bc < 0.01` bits) to cold single-target ECDLP `(G, Q_m)` `[pcc:unverified]`.
  - *Falsifier (positive lead):* Any cold `(t-1)`-share + Feldman transcript feature yielding `|AUC - 0.50| > 0.05` or `MI_bc > 0.05` bits `[pcc:unverified]`.

- **P4 (Panel 4 — End-to-End Live 5-Arm Benchmark on `28` Cold Prime-Order Curves `12b..18b`):**
  - `shamir_t_share_lagrange_o1`: `112/112` verified, OLS in `[-0.02, 0.02]`.
  - `biased_top_coeff_tminus1_kangaroo`: `112/112` verified, OLS in `[0.20, 0.31]` (strictly sub-rho).
  - `cold_ec_pollard_rho_w16_neg`: `112/112` verified, OLS in `[0.44, 0.56]`, `O(1)` RAM.
  - `cold_tminus1_feldman_augmented_rho`: `112/112` verified, OLS in `[0.44, 0.56]`, ops ratio vs. bare `cold_ec_pollard_rho_w16_neg` in `[0.85, 1.15]` with `|Welch Z| < 2.5` (zero sub-rho speedup).
  - `cold_tminus1_lagrange_extrapolation_probe`: `0/28` solves (`0.0%`) `[pcc:unverified]`.
  - *Falsifier (positive lead):* If `cold_tminus1_feldman_augmented_rho` achieves OLS `< 0.43` or ratio `< 0.75` with `Welch Z < -3.0` against matched bare Pollard rho `[pcc:unverified]`.

- **P5 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):**
  - `lean/ThresholdShamirFeldmanDkgEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, zero external deps, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
