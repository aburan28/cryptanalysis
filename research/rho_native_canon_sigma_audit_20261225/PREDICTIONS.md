# Preregistered Predictions: RHO-NATIVE-CANON-SIGMA-AUDIT-20261225

Frozen prior to implementation and data collection (`2026-12-25`). All empirical target ranges carry `[pcc:unverified]`.

## P1 — `ECC2K-130` Native Step Cost & `LEAD-RHO-native-step-cost` Discriminator (`EXP-CERTBIN-b4d29c`, `IDEA-20261015-2d8e5a`)
- **P1a (Arithmetic Floor):** `plain_unquotiented_koblitz` at `W = 64` achieves an arithmetic cost of `5.125 fmul + 3.03 fsqr` (`~5.3–7.0 fmul`-equivalents in both wall time and counted `u64` ops) [pcc:unverified].
- **P1b (`design_c_perstep_canon` Overhead):** Even with an optimized normal-basis `131`-rotation scan (`canon2`), canonicalizing at every step pushes `design_c_perstep_canon` strictly above `> 2.0x` the `plain_unquotiented_koblitz` floor in both `fmul`-equivalents and `u64` op counts [pcc:unverified].
- **P1c (DP-Only Equivariant Collapse):** `bailey_sigma_dp_only`, `class_signed_sigma`, and `rot_invariant_poly_key` eliminate per-step canonicalization (paying `2^{-16} * c_canon < 0.001 fmul`), collapsing native step cost down to `1.00x–1.35x` of the `plain_unquotiented_koblitz` `~6–7 fmul` floor (strictly `< 1.5x` floor and `> 1.8x` faster per step than `design_c_perstep_canon`) [pcc:unverified].
- **P1d (`A/A` Stability):** Interleaved `A/A` drift on `bailey_sigma_dp_only` stays within `±1.5%` [pcc:unverified].

## P2 — Toy-to-Medium Koblitz E2E Convergence & `LEAD-RHO-ecc2k130-iteration-function`
- **P2a (`100%` Verified Solves):** All `1,536/1,536` DP-replayed Koblitz E2E solves (`64` per rung $\times$ `4` rungs $\times$ `6` kernels) verify `[k_rec]G == Q` with `0` failures [pcc:unverified].
- **P2b (Exact $\sqrt{2n}$ Reduction):** Across `n in {23, 29, 37, 43}`, every quotiented walk matches the theoretical $\sqrt{2n} \in \{6.78, 7.62, 8.60, 9.27\}$ step reduction relative to `plain_unquotiented_koblitz` within sampling variance (`±18%` for `N = 64` solves per rung) [pcc:unverified].
- **P2c (Walk-Constant Inflation & `rot_invariant_poly_key` / `SIGMA_SIGN=2` / `v3`):**
  - `bailey_sigma_dp_only` (8 unsigned branches) exhibits walk-constant inflation $c_{\text{walk}} \approx 1.05\text{–}1.15$ relative to the ideal $\sqrt{\pi r / (4n)}$ floor [pcc:unverified].
  - `class_signed_sigma` (`SIGMA_SIGN=2`, 16 signed branches), `rot_invariant_poly_key` (32 signed autocorrelation branches), and `v3_table_walk_dp_only` reduce walk-constant inflation toward `~1.00–1.08` while preserving `~1.0x` DP-only step cost, yielding the lowest projected `ECC2K-130` `ns / solve` [pcc:unverified].

## P3 — Prime-Field `Fp64` Branch-Free vs Branching Kernel (`24..36b`)
- **P3a (Bit-Identical Parity):** `fp64_branchfree` produces `100%` bit-identical state and step counts (`ratio = 1.000000`) to `fp64_branching` across all benchmark steps and all `256/256` verified E2E solves (`512/512` total) [pcc:unverified].
- **P3b (Constant-Factor Native Speedup, Unchanged $\Omega(\sqrt{N})$):** `fp64_branchfree` delivers a measurable constant-factor `ns/step` speedup over `fp64_branching` (branch-misprediction elimination on data-dependent modular reductions and negation canonicalization), while both kernels track the exact $\Omega(\sqrt{N})$ OLS log-log slope $\alpha \in [0.46, 0.54]$ (`0` asymptotic change) [pcc:unverified].

## P4 — Lean 4 Formalization
- `lean/RhoNativeCanonSigma.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` theorems, `0 sorry`, zero external dependencies, and standard axioms only [pcc:unverified].
