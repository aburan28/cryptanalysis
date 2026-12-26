# Pre-registered Predictions: ML-LEARNABILITY-BEAM-AUDIT-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Coordinate-to-Log-Bit Learnability Control Ladder (`12b..22b`, `6` rungs, `24` prime-order curves + controls):**
   - **Positive controls pass decisively:** On the `24` authentic `cofactor-2` Legendre curves (`y^2 = x^3 + a x`, `LSB(k)`) and the `24` planted coordinate-bit control suites (`LSB(k), MSB(k), parity(k)`), all three zero-dep Rust learners (`mlp_h32`, `gbdt_32x3`, `logreg_l2`) will achieve `>= 98.0%` held-out test accuracy (`z > 30 sigma`, ROC-AUC `>= 0.99`), proving the feature pipeline and learners detect genuine coordinate-to-log structure.
   - **Genuine prime-order `E(F_p)` stays strictly at chance:** Across all `6` rungs (`12b..22b`), `3` targets (`LSB`, `MSB`, `parity`), and `3` learners (`216` runs, `221,184` held-out predictions), mean held-out accuracy will stay within `50.0% ± 2/sqrt(n_test)` (`|z| < 3.0` on every learner-target aggregate and every rung, ROC-AUC `~0.500`).
   - **Equivalence to random-relabelling permutation null:** The difference `acc_genuine - acc_null` will satisfy `|z_diff| < 2.0` and pass TOST equivalence within `±1.5%` (`90% CI` strictly inside `[-0.015, +0.015]`) across every learner and target.

2. **Panel 2 — Full Execution of `EXP-ECDLP-9f7772` (`x_mod_7 / exact / beam 8`, `48` curves, `768` targets):**
   - **100% exact verification:** All `3,840 / 3,840` (`100%`) E2E curve solves across the `5` arms (`exp_9f7772_beam8_hybrid`, `cyclefree_pollard_rho`, `cyclefree_pollard_rho_aa`, `bsgs_plain`, `bernstein_lange_advice`) will independently verify `[x]P == Q` and `0 <= x < N`, with exact `0` work drift between `cyclefree_pollard_rho` and `cyclefree_pollard_rho_aa`.
   - **Zero non-chance beam hits:** `exp_9f7772_beam8_hybrid` candidate-only beam hit rate will be `<= B_queries / N` (`~0%` non-chance hits; `>= 99%` of targets fall back to `W = 16` Pollard rho across both the `192`-target core and `576`-target extension).
   - **Strict dominance by every baseline:** Including charged `2,048`-sample training + beam probes + honest rho fallback, `exp_9f7772_beam8_hybrid` will strictly lose (`> 1.0x` total `ops30` and wall `ms`) to:
     - cold `cyclefree_pollard_rho` on both cold 1-target (`> 10x` worse) and `m = 16`-amortized (`> 2x` worse) `ops30`,
     - `bsgs_plain` on both cold and amortized `ops30` at every rung, and
     - equal-memory (`2,048`-entry) `bernstein_lange_advice` on online-only (`> 5x` worse), cold 1-target, and `m = 16`-amortized `ops30` at every rung (`12b..18b`).

3. **Panel 3 — Latent-Linearization Reconstruction Test (`IDEA-20260806-94676a`):**
   - **Planted positive controls converge linearly:** On the `12` planted additive-group controls (and `12` planted torus rotation controls), both `mlp_varnorm` and `ridge_spectral` (and anchored `mlp_unpenalized`) will achieve held-out additivity `R^2 > 0.99`.
   - **Genuine `E(F_p)` collapses or fails to generalize:** On the `12` prime-order `E(F_p)` curves, `mlp_unpenalized` will collapse toward a trivial constant map (`std(phi) < 0.05` relative to positive control), while `mlp_varnorm` and `ridge_spectral` will achieve `R^2_corr ~ 0.00` (`< 0.03`) and `R^2_add <= 0.00` on held-out pairs (indistinguishable from the `12` scrambled-group nulls within `±0.02`), showing zero held-out additive linearization.

4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`lean/MlLearnabilityBeamAudit.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-ML-COORDINATE-LEAK-OR-BEAM-WIN` will **NOT** trigger (`falsifier_triggered = false`), and full Panel 1 + Panel 2 + Panel 3 execution will finish in `< 40 s`.
