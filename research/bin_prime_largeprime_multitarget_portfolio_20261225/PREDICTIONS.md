# Pre-Registered Predictions (`BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225`)

All hypotheses, quantitative bands, positive controls, and falsification thresholds below are frozen in Commit 1 prior to code implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control — Live `F_p^*` `0LP`/`1LP`/`2LP` Graph-Cycle IC on `24..32b` Safe Primes):**
  - Across all `12` safe primes (`3` each at `24, 26, 28, 32` bits, `3` targets each = `36` targets x `4` arms = `144` live solves): `100%` (`144/144`) pass exact `g^{k_rec} == h mod p` verification `[pcc:unverified]`.
  - `1LP` and `2LP` graph-cycle merging cut relation-collection trials dramatically vs `0LP` (`>= 2.0x` mean reduction for `1LP`, `>= 3.0x` mean reduction for `2LP`, reaching `>= 4.0x` at `32b`) `[pcc:unverified]`.
  - `2LP` achieves strictly sub-rho scaling (`OLS alpha_2LP < 0.45` vs matched `F_p^*` Pollard rho `alpha_rho in [0.43, 0.57]`) and beats matched `F_p^*` Pollard rho in total charged operations on `100%` of `28b` and `32b` safe primes `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed `g^k == h mod p` verification, or `2LP` failing to beat both `0LP` (by `>= 2x` in trials) and matched `F_p^*` Pollard rho at `32b` `[pcc:unverified]`.

- **P2 (`LEAD-ICB-large-prime-variants` — `E(F_p)` `14..20b` & Koblitz `E_a(F_{2^n})` `n in {17, 19, 23}` `0LP`/`1LP`/`2LP` Audit):**
  - Across all `12` prime-order `E(F_p)` curves (`14..20b`) and `6` binary Koblitz `E_a(F_{2^n})` curves (`n in {17, 19, 23}`), `100%` of live `0LP`, `1LP`, `2LP`, and matched `W = 16` Pollard rho (`<-1>` on `E(F_p)`, `<-1, tau>` on Koblitz) solves verify `[k_rec]G == Q` `[pcc:unverified]`.
  - In `2LP`, the large-prime graph `G_LP` crosses giant-component percolation near the theoretical Erdős–Rényi threshold (`R_LP / |L_1| in [0.35, 2.00]` upon reaching `|B|` full cycles after 2-core peeling) `[pcc:unverified]`.
  - Neither `1LP` nor `2LP` escapes the `Omega(sqrt(N / |Aut|))` birthday barrier on EITHER prime-field `E(F_p)` OR binary Koblitz `E_a(F_{2^n})`: both yield at most modest constant-factor tuning vs `0LP`, keep OLS log-log scaling exponent `alpha >= 0.50` (specifically `alpha in [0.58, 0.78]` under full charged ops and `alpha >= 0.48` even under an idealized `1`-op oracle floor), and lose strictly to matched `W = 16` Pollard rho on `18 / 18` (`100%`) curves `[pcc:unverified]`.
  - *Falsification of obstruction (positive lead):* If `1LP` or `2LP` achieves OLS `alpha < 0.45` OR beats matched `W = 16` Pollard rho in total charged ops on `>= 2` curves at the top scale (`20b` `E(F_p)` or `n = 23` Koblitz) `[pcc:unverified]`.

- **P3 (`LEAD-ICB-multi-target-and-portfolio` — Batch IC `L in {1, 4, 16, 64}` & IC+Rho Restart Portfolios vs Batch Kuhn–Struik Rho):**
  - Across all `12` `E(F_p)` curves (`14..18b`) and `6` Koblitz curves (`n in {17, 19, 23}`) and all `L in {1, 4, 16, 64}`, `100%` of Batch IC and Batch Kuhn–Struik Pollard rho target recoveries satisfy `[k_j]G == Q_j` `[pcc:unverified]`.
  - Batch Kuhn–Struik Pollard rho achieves exact square-root batch scaling: OLS slope of total steps vs `log_2(L)` in `[0.42, 0.58]` (per-target slope in `[-0.58, -0.42]`) on both `E(F_p)` and Koblitz `E_a(F_{2^n})` `[pcc:unverified]`.
  - Batch IC loses to Batch Kuhn–Struik rho across `100%` of tested `(curve, L)` cells (`18 x 4 = 72/72`), the idealized `S_online = 0` break-even target count `L*_ideal = S_setup^2 / (c_rho^2 N_orb)` grows monotonically with `N`, and the exact AM-GM product `4 * S_setup * S_online / N_orb > 1.0` on `100%` of curves (confirming `L*_actual = infinity`) `[pcc:unverified]`.
  - Across all empirical `(curve, L)` distributions where `T_IC / E[T_rho] >= 1.0`, `0` time-sliced parallel portfolios `(p_IC in (0, 1))` and `0` sequential restart portfolios (`t_0`) beat pure Kuhn–Struik rho in mean total work (minimum portfolio ratio `>= 1.00`, modulo finite-sample `<= 2%` Monte Carlo noise), whereas the heavy-tailed NWUE positive control (`T_IC = 60 > E[T] = 50.5`) beats pure baseline by `>= 30%` (`ratio <= 0.70`) `[pcc:unverified]`.
  - *Falsification of obstruction:* If Batch IC beats Batch Kuhn–Struik rho at `L = 64` at the largest scales (`18b` `E(F_p)` or `n = 23` Koblitz), OR if any hybrid restart portfolio beats pure Kuhn–Struik rho by `> 5%` when `T_IC / E[T_rho] >= 1.0` `[pcc:unverified]`.

- **P4 (Core Lean 4 `v4.34.1` Formalization):**
  - `lean/LargePrimeMultiTargetPortfolio.lean` compiles cleanly in `< 15 s` under `leanprover/lean4:v4.34.1` with `>= 55` constructive proved theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms only (`[propext, Quot.sound]`) `[pcc:unverified]`.
