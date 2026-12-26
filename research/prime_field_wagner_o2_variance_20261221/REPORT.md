# Experiment Report: WAGNER-KTREE-O2-VARIANCE-20261221

## Verdict: `SMALL-W` (Obstruction Confirmed; Falsifier Not Triggered)

Across four ordinary, non-anomalous, non-supersingular prime-order elliptic curves
`E(F_p)` (`p in {4099, 16411, 65537, 262147}` `[pcc:unverified]`) and four bucket counts
`M in {4, 8, 16, 32}` `[pcc:unverified]`, **none** of the five public coordinate-only
bucket filters exhibits sum-compatibility above the finite-sample uniform floor
`[pcc:unverified]`. The pre-registered `LARGE-W` falsifier did **not** trigger
`[pcc:unverified]`.

By contrast, the calibrated positive control (`planted_log_mod_M_control`,
`h(P) = log_G(P) mod M`) cleanly separates at every `(p, M)`: on unrestricted pairs
(with mod-`r` wraparound) it measures `W_cond_unb ≈ M/2 - 1` and `I_cond_mm ≈ log2(M) - 1`
bits (`+7.000345` and `3.000044` bits at `M = 16, p = 262147` `[pcc:unverified]`), and on
non-wrapping pairs (`log_G(P) + log_G(Q) < r`) it reaches exact maximum variance
`W_nonwrap = 15.0000` and `I_nonwrap = 3.9998` bits at `M = 16, p = 262147`
`[pcc:unverified]`.

On the full charged 4-list Wagner join (`L1 + L2 + L3 + L4 = Q`, `M = 16`, `8/8` verified
solves per method and prime `[pcc:unverified]`), `wagner_x_high_bits` is **strictly worse**
than `cyclefree_pollard_rho` at every prime, with the total `F_p` op ratio widening
monotonically from `1.30x` (`p = 4099`) to `2.04x` (`p = 16411`) to `2.58x` (`p = 65537`)
`[pcc:unverified]`.

## Curve Panel

All curves use short Weierstrass form `y^2 = x^3 + x + b` over `F_p` with prime order `r`,
`j not in {0, 1728}`, `r != p`, and `r != p + 1` `[pcc:unverified]`:

| `p` | `a` | `b` | Order `r` | Generator `G` |
|---|---|---|---|---|
| 4099 `[pcc:unverified]` | 1 `[pcc:unverified]` | 34 `[pcc:unverified]` | 4049 `[pcc:unverified]` | (1, 6) `[pcc:unverified]` |
| 16411 `[pcc:unverified]` | 1 `[pcc:unverified]` | 36 `[pcc:unverified]` | 16657 `[pcc:unverified]` | (2, 5113) `[pcc:unverified]` |
| 65537 `[pcc:unverified]` | 1 `[pcc:unverified]` | 154 `[pcc:unverified]` | 65167 `[pcc:unverified]` | (5, 15572) `[pcc:unverified]` |
| 262147 `[pcc:unverified]` | 1 `[pcc:unverified]` | 6 `[pcc:unverified]` | 262111 `[pcc:unverified]` | (2, 4) `[pcc:unverified]` |

## Conditional Bucket Variance `W_eff` & Mutual Information `I_mm` at `p = 262147`

Evaluated over `N_pairs = 131072` independent uniform pairs `(P, Q)` per `(M, filter)`
`[pcc:unverified]`. For `legendre_x_chain` (native 3-bit output), `W_eff` uses
`M_eff = min(M, 8)` as specified in `PROTOCOL.md`. At `M = 32`, `32^3 = 32768` joint
cells share `131072` pairs (~4 samples/cell), producing a matched finite-sample MI
residual of `0.015339` bits on `uniform_random_null` `[pcc:unverified]`.

| Filter | Type | `M = 4` `W_eff` / `I_mm` | `M = 8` `W_eff` / `I_mm` | `M = 16` `W_eff` / `I_mm` | `M = 32` `W_eff` / `I_mm` |
|---|---|---|---|---|---|
| `x_mod_M` | public | -0.000065 / 0.000000 `[pcc:unverified]` | -0.000518 / 0.000000 `[pcc:unverified]` | -0.000758 / 0.000000 `[pcc:unverified]` | +0.001014 / 0.015515 `[pcc:unverified]` |
| `y_parity_x_bucket` | public | -0.000135 / 0.000000 `[pcc:unverified]` | -0.000141 / 0.000000 `[pcc:unverified]` | +0.000414 / 0.000322 `[pcc:unverified]` | -0.000769 / 0.014882 `[pcc:unverified]` |
| `legendre_x_chain` | public | +0.000139 / 0.000113 `[pcc:unverified]` | +0.000335 / 0.000249 `[pcc:unverified]` | -0.000302 / 0.000000 `[pcc:unverified]` | -0.000008 / 0.000000 `[pcc:unverified]` |
| `slope_chord_hash` | public | +0.000061 / 0.000050 `[pcc:unverified]` | -0.000187 / 0.000000 `[pcc:unverified]` | +0.000669 / 0.000600 `[pcc:unverified]` | +0.002349 / 0.015633 `[pcc:unverified]` |
| `x_high_bits` | public | -0.000012 / 0.000000 `[pcc:unverified]` | +0.000221 / 0.000038 `[pcc:unverified]` | +0.000383 / 0.000277 `[pcc:unverified]` | +0.000377 / 0.014909 `[pcc:unverified]` |
| `planted_log_mod_M_control` | pos ctrl | +0.999921 / 0.999964 `[pcc:unverified]` | +3.000156 / 1.999999 `[pcc:unverified]` | +7.000345 / 3.000044 `[pcc:unverified]` | +15.001218 / 4.000058 `[pcc:unverified]` |
| `uniform_random_null` | neg ctrl | -0.000051 / 0.000000 `[pcc:unverified]` | +0.000073 / 0.000024 `[pcc:unverified]` | -0.000285 / 0.000000 `[pcc:unverified]` | +0.001058 / 0.015339 `[pcc:unverified]` |

Every public coordinate-only filter stays at `W_eff <= +0.002349` `[pcc:unverified]`
(more than `21x` below the `0.05` falsifier threshold `[pcc:unverified]`) and
`I_mm <= 0.015633` bits `[pcc:unverified]` (matching `uniform_random_null` at `0.015339`
bits `[pcc:unverified]`, well below the `0.05` bit threshold). Because `W_eff` is already
indistinguishable from zero across the entire prime ladder `p in [4099, 262147]`, raw
log-log OLS slopes reflect zero-floor sign noise rather than a slow power law; the
pre-registered conjunctive gate (`slope > -0.35 AND W_eff > 0.05`) does not fire on any
cell `[pcc:unverified]`.

### Planted Positive Control Non-Wrapping Verification (`M = 16`)

| `p` | `W_cond_unb` (all) | `I_cond_mm` (all, bits) | `W_nonwrap_unb` | `I_nonwrap_mm` (bits) |
|---|---|---|---|---|
| 4099 | 7.0002 `[pcc:unverified]` | 3.0000 `[pcc:unverified]` | 15.0000 `[pcc:unverified]` | 3.9996 `[pcc:unverified]` |
| 16411 | 6.9982 `[pcc:unverified]` | 2.9999 `[pcc:unverified]` | 15.0000 `[pcc:unverified]` | 3.9997 `[pcc:unverified]` |
| 65537 | 7.0000 `[pcc:unverified]` | 3.0000 `[pcc:unverified]` | 15.0000 `[pcc:unverified]` | 3.9997 `[pcc:unverified]` |
| 262147 | 7.0003 `[pcc:unverified]` | 3.0000 `[pcc:unverified]` | 15.0000 `[pcc:unverified]` | 3.9998 `[pcc:unverified]` |

## Charged 4-List Wagner Join vs Cycle-Free Pollard Rho (`M = 16`, 8 Trials/Prime)

Every trial verified exact `k G == Q` (`8/8` solved in all 9 cells `[pcc:unverified]`).

| `p` | `r` | Method | Mean `F_p` ops | Peak mem (bytes) | Bucket hit rate | Mean pairs/steps |
|---|---|---|---|---|---|---|
| 4099 | 4049 | `wagner_x_high_bits` | 16340.0 `[pcc:unverified]` | 3048.0 `[pcc:unverified]` | 0.0748 `[pcc:unverified]` | 309.2 `[pcc:unverified]` |
| 4099 | 4049 | `wagner_planted_log_mod_M_control` | 11721.0 `[pcc:unverified]` | 3120.0 `[pcc:unverified]` | 0.5406 `[pcc:unverified]` | 75.4 `[pcc:unverified]` |
| 4099 | 4049 | `cyclefree_pollard_rho` | 12566.5 `[pcc:unverified]` | 1558.0 `[pcc:unverified]` | — | 96.2 `[pcc:unverified]` |
| 16411 | 16657 | `wagner_x_high_bits` | 33801.0 `[pcc:unverified]` | 5688.0 `[pcc:unverified]` | 0.0651 `[pcc:unverified]` | 914.6 `[pcc:unverified]` |
| 16411 | 16657 | `wagner_planted_log_mod_M_control` | 23112.2 `[pcc:unverified]` | 6396.0 `[pcc:unverified]` | 0.4815 `[pcc:unverified]` | 142.0 `[pcc:unverified]` |
| 16411 | 16657 | `cyclefree_pollard_rho` | 16549.5 `[pcc:unverified]` | 2314.0 `[pcc:unverified]` | — | 228.0 `[pcc:unverified]` |
| 65537 | 65167 | `wagner_x_high_bits` | 53466.8 `[pcc:unverified]` | 8892.0 `[pcc:unverified]` | 0.0636 `[pcc:unverified]` | 1399.5 `[pcc:unverified]` |
| 65537 | 65167 | `wagner_planted_log_mod_M_control` | 42300.5 `[pcc:unverified]` | 13638.0 `[pcc:unverified]` | 0.5128 `[pcc:unverified]` | 283.0 `[pcc:unverified]` |
| 65537 | 65167 | `cyclefree_pollard_rho` | 20726.8 `[pcc:unverified]` | 2998.0 `[pcc:unverified]` | — | 359.5 `[pcc:unverified]` |

At `p = 65537`, `wagner_x_high_bits` achieves a bucket hit rate of `0.0636` (matching
uniform `1/16 = 0.0625` `[pcc:unverified]`), whereas `wagner_planted_log_mod_M_control`
achieves `0.5128` (matching the exact `1/2` carry split `[pcc:unverified]`). Total
`F_p` op overhead of `wagner_x_high_bits` relative to `cyclefree_pollard_rho` grows
from `1.30x` (`p = 4099`) to `2.04x` (`p = 16411`) to `2.58x` (`p = 65537`)
`[pcc:unverified]`.

## Core Lean 4 Formalization

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib) in
`lean/BucketVariance.lean` proves three theorems with `0 sorry` and only standard axioms
`[propext, Quot.sound]` `[pcc:unverified]`:

1. `BucketVariance.bucket_variance_nonneg`: for any bucket count list `cs : List Int`,
   `(sumInt cs)^2 <= cs.length * sumSqInt cs` (discrete Cauchy-Schwarz via Lagrange's
   exact variance identity).
2. `BucketVariance.bucket_variance_eq_zero_iff`: equality holds iff all bucket counts in
   `cs` are pairwise equal.
3. `BucketVariance.addHom_trivial_of_coprime`: for any `r, M` with `Nat.Coprime r M`,
   every additive homomorphism `phi : Z/rZ -> Z/MZ` is identically zero.

## Prediction Scorecard

| Prediction | Outcome |
|---|---|
| P1 (planted positive control) | Consistent (`W_cond_unb = 7.0003` vs `7.0`, `W_nw = 15.0000` vs `15.0` at `M = 16, p = 262147` `[pcc:unverified]`) |
| P2 (uniform random null) | Consistent (`|W_eff| <= 0.001058`, `I_mm <= 0.015339` bits `[pcc:unverified]`) |
| P3 (5 public filters `SMALL-W`) | Consistent (max `W_eff = 0.002349`, max `I_mm = 0.015633` bits `[pcc:unverified]`) |
| P4 (4-list join vs Pollard rho) | Consistent (`1.30x`, `2.04x`, `2.58x` worse in mean `F_p` ops `[pcc:unverified]`) |
| P5 (core Lean 4 proofs) | Consistent (`lake build` exit 0, `0 sorry`, `[propext, Quot.sound]`) |

## Artifacts & Reproducibility
- Protocol: `PROTOCOL.md` (frozen Commit 1)
- Predictions: `PREDICTIONS.md` (frozen Commit 1)
- Seeds: `SEEDS.json` (frozen Commit 1)
- Rust harness: `native/src/main.rs` (`#![forbid(unsafe_code)]`, zero deps, `4/4` tests pass, clippy clean)
- Raw output: `results-summary.json`
- Lean 4 proofs: `lean/BucketVariance.lean`
- Otto lab: `otto_lab/`
- Bench record: `benchmarks/records/20261222T0409Z-prime-wagner-o2-variance.json`
