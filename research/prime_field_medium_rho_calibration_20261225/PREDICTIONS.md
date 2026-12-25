# Preregistered Predictions: Prime-Field Medium-Tier Rho Calibration (`PRIME-MEDIUM-RHO-CALIBRATION-20261225`)

Frozen in Commit 1 before any solver code is written or executed. All numerical predictions carry `[pcc:unverified]`.

## Predictions

- **P1 (Medium-Tier `rho.negation` Converges Inside `<= 1.10x` Floor — Resolves `LEAD-RHO-matched-rho-calibration`):**
  On the medium-tier prime-order ladder (`32, 36, 40, 44b`, 152 runs), `rho.negation` with `W = 64`, `r = 32`, and deterministic `escape_full` lands within `<= 1.10x` of the theoretical floor $\sqrt{\pi N / 4}$ (`0.886227 * sqrt(N)`) on BOTH pure walk ops and total charged ops (expected `~1.04..1.08x`), decisively rejecting the persistent `1.3..1.5x` walk-shortfall alternative (`confidence: 0.92`) `[pcc:unverified]`.

- **P2 (Toy Excess & Finite-Size Law `H-ECDLP-ff38dc`):**
  On the toy tier (`20, 24, 28b`, 144 runs), `rho.negation` total charged ops exhibit substantial finite-size overhead (`>= 1.25x` mean ratio, peaking `~1.7..2.0x` at `20b`) and a depressed log-log scaling exponent `alpha_toy < 0.45`, matching the historical `1.453x` / `alpha = 0.398` signature. Across the full `20..44b` ladder, `R(N) = 1 + c / N^beta` fits the total-ops excess ratio cleanly with `beta in [0.35, 0.55]` and `R^2 >= 0.90`, while the medium-tier slope recovers `alpha_medium in [0.47, 0.53]` (`confidence: 0.90`) `[pcc:unverified]`.

- **P3 (Exact `sqrt(2)` Negation Speedup & Rayleigh CV):**
  Across the medium tier (`32..44b`), the empirical `rho.plain / rho.negation` total-ops ratio lies within `[1.30, 1.52]` (bracketing $\sqrt{2} = 1.4142$), both `rho.plain` and `rho.negation` have pooled empirical coefficient of variation `CV = std / mean` in `[0.42, 0.62]` (bracketing the Rayleigh value `0.5227`), and `bsgs.negation` lands within `[1.00, 1.12] * sqrt(N)` (bracketing `(3/2)/sqrt(2) = 1.0607 * sqrt(N)`) with low CV (`~0.19`) (`confidence: 0.92`) `[pcc:unverified]`.

- **P4 (Section 5a GAE Band Behavior):**
  Across the Section 5a pricing band `w in {0, 0.1, 1}`, `bsgs.negation` exhibits a sharp `~2.0x` jump from `w = 0` to `w = 1` (since every baby/giant step incurs a hash-table operation), whereas `rho.plain` remains nearly invariant (`< 5%` shift across `w in {0, 0.1, 1}` at medium tiers because DP lookups occur only at rate $2^{-d} \ll 1$) (`confidence: 0.96`) `[pcc:unverified]`.

- **P5 (Verification, Replay, and A/A Control):**
  100% (`888/888`) of Panel 1 solves verify `[k_rec]G == Q`, 100% (`592/592`) of `rho.plain` and `rho.negation` solves pass independent unbatched DP-trail replay certificates, and all `48/48` `rho.negation` A/A replay runs reproduce bit-identical step counts (`ratio = 1.000000`, `0` diffs) (`confidence: 0.99`) `[pcc:unverified]`.

- **P6 (Panel 2 Spectral Gap `1 - |lambda_2|` & Teske `r`-Adding Constant):**
  On `12..14b` prime-order curves across `r in {4, 8, 16, 20, 32, 64}`, exact Fourier and deflated sparse power-iteration `|lambda_2|` agree to `< 1e-8`, the spectral gap `1 - |lambda_2|` increases monotonically with `r`, `L^1` mixing time `t_mix(1/4)` decreases monotonically with `r`, the degraded consecutive-step `{1, 2, 3, 4}*G` control collapses to spectral gap `< 1e-3`, and the empirical Teske collision factor `c(r)` drops from `~1.22..1.38x` at `r = 4` to `<= 1.06x` at `r = 32` (`confidence: 0.94`) `[pcc:unverified]`.

- **P7 (Panel 3 Core Lean 4 Formalization):**
  Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) compiles cleanly in `< 5 s` with `>= 35` theorems, `0 sorry`, and standard axioms only (`confidence: 0.99`) `[pcc:unverified]`.
