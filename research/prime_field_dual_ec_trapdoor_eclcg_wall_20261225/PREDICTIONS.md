# Pre-Registered Predictions (`PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — `Dual_EC_DRBG` Trapdoor Backdoor Control):** Across all `24` prime-order curves (`12b..22b`, `t = 4` truncated top bits), the trapdoor backdoor `P = [d]Q` recovers `24/24` (`100.0%`) exact internal states `s_2` and predicts `240/240` (`100.0%`) exact future outputs `r_3..r_{12}` with `O(1)` OLS log-log scaling (`OLS < 0.12 << 0.50` in both candidate lifts and full EC group operations), beating matched cold `W = 16` `<-1>`-Pollard $\rho$ (`24/24` verified) by `10x..500x+` at `18b..22b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed state recovery (`< 24/24`), missed prediction (`< 240/240`), or OLS slope `>= 0.15` (`[pcc:unverified]`).

- **P2 (Panel 2 — `EC-LCG` `S_3` Next-State & Truncated-LSB Control):** Across all `28` prime-order curves (`12b..18b`, `t = 3` truncated LSBs), exact `S_3(x_i, x_G, x_{i+1}) == 0` filtering recovers `28/28` (`100.0%`) exact affine states `(P_0, P_1, P_2)` and predicts `280/280` (`100.0%`) exact future outputs `P_3..P_{12}` in `O(1)` (`OLS < 0.12 << 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed state recovery (`< 28/28`), missed prediction (`< 280/280`), or OLS slope `>= 0.15` (`[pcc:unverified]`).

- **P3 (Panel 3A — Cold Backdoor-Free `Dual_EC` Collapse):** Across `28,000` cold backdoor-free `Dual_EC` output pairs `(r_1, r_2)` on the `28` cold curves (`12b..18b`), cold coordinate observables (`r_1`, Legendre symbols, `S_3(r_1, x_P, r_2)`, and held-out linear/quadratic regression) yield `0/28` cold state recoveries, pooled `AUC in [0.493, 0.507]` (`|Z_AUC| < 2.5`), and Miller–Madow bias-corrected `MI_bc <= 0.0002` bits against `MSB(s_2)` and `LSB(s_2)`, contrasting sharply with `28/28` (`100.0%`) recovery and `AUC = 1.0000` when the trapdoor `d` is known (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any cold observable achieving `AUC > 0.52` or `MI_bc > 0.005` bits consistently across `12b..18b`, or any non-zero cold state recovery without `d` (`[pcc:unverified]`).

- **P4 (Panel 3B — `EC-LCG` `16`-State Prefix Zero Seed-`k_0` Leakage):** Across `28,000` cold `EC-LCG` `16`-state prefixes `P_0..P_{15}` on the `28` cold curves (`12b..18b`), all prefix summary observables (`sum x(P_j) mod p`, Legendre pattern, `x`-transition signs, and held-out polynomial features) yield `AUC in [0.493, 0.507]` (`|Z_AUC| < 2.5`), `MI_bc <= 0.0002` bits against `MSB(k_0)`, `LSB(k_0)`, and `k_0 mod 3`, and `0/28` cold seed recoveries (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any prefix observable achieving `AUC > 0.52` or `MI_bc > 0.005` bits against `k_0`, or any sub-`sqrt(N)` cold seed recovery (`[pcc:unverified]`).

- **P5 (Panel 4 — Head-to-Head End-to-End Benchmarks & Seeded-Rho Parity):** Across the `28` cold curves (`12b..18b`, `4` seeds each = `112` targets), both `cold_pollard_rho_w16_neg` and `eclcg_16prefix_seeded_rho` verify `112/112` (`100.0%`) exact solves with OLS log-log exponents in `[0.42, 0.58]` (`~0.50`), mean group-op work ratio in `[0.90, 1.10]` (`~1.00x`), and `|Welch Z| < 2.0`, while `cold_dual_ec_no_trapdoor_probe` achieves `0/28` state recoveries (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If `eclcg_16prefix_seeded_rho` achieves a statistically significant speedup (`Welch Z < -3.0` and ratio `< 0.85x`) or an OLS slope `< 0.42` (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):** `lean/DualEcTrapdoorEclcgWall.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with zero external dependencies, `>= 105` public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms only (`[pcc:unverified]`).
