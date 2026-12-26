# Preregistered Predictions (`PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225`)

Frozen prior to implementation and measurement (Commit 1). Every empirical prediction below is tagged `[pcc:unverified]`.

- **P1 (Unit Automorphism Order Cap — Panel 1):**
  Across all `32` prime-order curves (`14..24b`), `100%` of unit automorphisms (`-1` on all `32` curves, `omega` and `zeta_6 = 1 + omega` on `8` `j = 0` curves, `i` on `8` `j = 1728` curves) will verify live on `E(F_p)` with exact multiplicative order `ord_N(lambda) in {2, 3, 4, 6}` (`|Aut(E)| in {2, 4, 6}`), confirming `O(1)` orbit size for automorphism-folded Pollard rho `[pcc:unverified]`.

- **P2 (Non-Unit Endomorphism Orbit Explosion — Panel 1):**
  Across all `48` non-unit endomorphisms (`1 - omega`, `2 - omega` on `j = 0`; `1 + i`, `2 + i` on `j = 1728`; explicit Vélu `omega_D` on `D in {-7, -8, -11, -19}`; explicit Vélu horizontal 3-isogeny loops `c_loop` on `8` generic curves), `100%` will satisfy `ord_N(lambda) > sqrt(N)` — and `>= 90%` will satisfy `ord_N(lambda) >= (N - 1) / 24` — with geometric-mean `ord_N(lambda) / sqrt(N)` growing as `Theta(sqrt(N))` (log-log slope in `[0.40, 0.60]` in `N`), rendering cyclic orbit canonicalization strictly more expensive than Pollard rho (`Omega(ord_N(lambda)) >> sqrt(N)`) `[pcc:unverified]`.

- **P3 (Positive Control — Live GLV-2 `k*P` Speedup — Panel 2A):**
  Across all `12` `j = 0` and `j = 1728` curves (`16..24b`, `49,152` random scalars total), `glv2_shamir` will achieve `100%` exact point parity with `binary_da` and `wnaf_4` and deliver a genuine speedup of `1.35x–1.90x` in counted field ops (`M+S`) and `>= 1.35x` in wall-clock time versus `binary_da` (and `>= 1.25x` vs `wnaf_4` at `20..24b`), confirming the GLV-2 implementation is fast and calibrated `[pcc:unverified]`.

- **P4 (Incremental `1`-Add Dominance over Fresh GLV-2 IC Sampling — Panel 2B):**
  Across all `8` GLV curves (`14..20b`, `48` cold ECDLP instances, `100%` verified solves), `ic_incremental_1add` will dominate `ic_fresh_glv2_sample` in candidate-generation group ops and field ops by `10x–22x` (rising linearly with bit-length `b`, i.e., `Theta(log N)`), and `ic_fresh_glv2_sample` will still lose to `ic_incremental_1add` in end-to-end candidate-stage wall time by `>= 6x`, closing the `revisit_when` clause of `LEAD-STR-glv-gls-isogeny-loop-scalar-mult` `[pcc:unverified]`.

- **P5 (`a = -3` Neighbour Routing Invariance & Matched Rho Dominance — Panel 2B):**
  Across all `8` generic `a = -3`-routed curves (`14..20b`, `48` cold ECDLP instances, `100%` verified solves), `rho_a_minus_3_neighbour` on a standard `W = 16` adding walk will produce `0.0%` reduction in per-step addition `fmul` (within `<= 3%` end-to-end including transport), and even under a `25%`-doubling mixed-walk stress test (`rho_mixed_dbl_am3` vs `rho_mixed_dbl_orig`), the `a = -3` saving will remain a tiny constant `<= 5%` with `0` change to the `Omega(sqrt(N))` birthday exponent; furthermore, matched `W = 16` Pollard rho (`S_rho in [1.0, 2.2]`) will beat `m = 2` IC (`ic_incremental_1add`) monotonically as bit-length grows (`18..20b`) `[pcc:unverified]`.

- **P6 (Core Lean 4 Formalization — Panel 3):**
  `lean/GlvLoopOrbitRhoIc.lean` will compile cleanly under `leanprover/lean4:v4.34.1` with `0` external dependencies, `>= 35` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and `lake build` wall time `< 5 s` `[pcc:unverified]`.
