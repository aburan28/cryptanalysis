# Protocol: RHO-NATIVE-CANON-SIGMA-AUDIT-20261225

- **Experiment ID:** `EXP-RHO-NATIVE-CANON-SIGMA-001`
- **Date Frozen:** `2026-12-25`
- **Leads Resolved:** `LEAD-RHO-native-step-cost` (`EXP-CERTBIN-b4d29c`, `IDEA-20261015-2d8e5a`) and `LEAD-RHO-ecc2k130-iteration-function`
- **Claim Hygiene:** All empirical counts, ratios, timings, and exponents in this study carry `[pcc:unverified]`; zero `PCC-*` IDs are minted.

## 1. Research Objective

Resolve both open generic-ECDLP native Pollard rho leads in a single zero-dependency Rust (`#![forbid(unsafe_code)]`) and core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`) audit:

1. **Panel 1 — `ECC2K-130 (n = 131)` Native Step Cost in Exact Field-Multiplication Equivalents (`EXP-CERTBIN-b4d29c`, `IDEA-20261015-2d8e5a`):**
   - Implement exact `[u64; 3]` bit-packed $\mathbb{F}_{2^{131}}$ arithmetic over the standard sparse pentanomial $t^{131} + t^8 + t^3 + t^2 + 1$ alongside an exact normal-basis isomorphism ($\alpha = t + 1$, verified `p2n(x^2) == rotl131(p2n(x), 1)` and `n2p(p2n(x)) == x` across `100%` of test vectors) on `ECC2K-130`: $E_0(\mathbb{F}_{2^{131}}): y^2 + xy = x^3 + 1$.
   - Calibrate `1 fmul`, `1 fsqr`, `1 finv` (Itoh–Tsujii chain `1,2,4,8,16,32,64,65,130` = `8 fmul + 130 fsqr`), `W = 64` batched Montgomery simultaneous inversion (`3(W-1)/W fmul + 1/W finv` per lane), and full `131`-rotation orbit canonicalization (`canon2` normal-basis rotation scan + negation canonicalization) in both wall-clock `ns` (7 interleaved rounds) and exact counted `u64` bitwise/arithmetic operations (`u64_ops`).
   - Benchmark six exact `W = 64` `ECC2K-130` walk step kernels over `143,360` steps each (`7` interleaved rounds $\times$ `320` batches $\times$ `64` lanes) plus a matched `A/A` control (`bailey_sigma_dp_only` Run A vs Run B, gate `<= 1.5%` drift):
     1. `plain_unquotiented_koblitz`: plain $M=32$ $r$-adding walk without Frobenius or negation quotient (the `~6–7 fmul` arithmetic floor).
     2. `design_c_perstep_canon`: full `131`-rotation Frobenius + negation canonicalization at every step (`EXP-CERTBIN-b4d29c` Arm 1).
     3. `bailey_sigma_dp_only`: Bailey `sigma` walk $R' = R + \tau^{j(R)}(R)$ with $j(R) = 3 + ((\text{HW}_{\text{nb}}(x) \gg 1) \mathbin{\&} 7)$, canonicalizing only at Distinguished Points ($dp = 2^{-16}$) (`EXP-CERTBIN-b4d29c` Arm 2).
     4. `rot_invariant_poly_key`: `IDEA-20261015-2d8e5a` rotation-invariant circular autocorrelation key `(HW(x), A_1(x), A_2(x), A_3(x))` where $A_d(x) = \sum_{i=0}^{n-1} x_i x_{(i+d) \bmod n}$, selecting among `32` signed Frobenius branches $R' = R + (-1)^{\varepsilon} \tau^j(R)$ without rotating `x` at every step (DP-only canonicalization at $dp = 2^{-16}$).
     5. `class_signed_sigma`: `SIGMA_SIGN=2` class-signed Bailey `sigma` walk $R' = R + (-1)^{\text{HW}_{\text{nb}}(x) \mathbin{\&} 1} \tau^{j(R)}(R)$ (`16` signed branches, DP-only canonicalization at $dp = 2^{-16}$).
     6. `v3_table_walk_dp_only`: `v3` equivariant Frobenius table walk $R' = R + (-1)^{\varepsilon(R)} \tau^{k(R)}(T_{h(R)})$ with $M = 16$ precomputed table, Frobenius phase $k(R) = (\sum i x_i) \cdot \text{HW}(x)^{-1} \bmod 131$, pivot sign $\varepsilon(R)$, and equivariant 2-cycle escape (DP-only canonicalization at $dp = 2^{-16}$).
   - Verify `100%` curve membership ($y^2 + xy = x^3 + 1$), exact algebraic point addition against reference single-point addition, and exact $\langle -1, \tau \rangle$ orbit equivariance on all equivariant kernels.
   - Price every kernel in exact `fmul`-equivalents (`t_step / t_fmul` and `u64_ops_step / u64_ops_fmul`) and ratio against `plain_unquotiented_koblitz`.

2. **Panel 2 — Toy-to-Medium Koblitz E2E Convergence & Step-Count Comparison (`n in {23, 29, 37, 43}`, `LEAD-RHO-ecc2k130-iteration-function`):**
   - Execute complete, DP-replayed end-to-end ECDLP solves (`64` independent solves per rung per kernel $\times$ `4` rungs $\times$ `6` kernels = `1,536` total solves) on verified Koblitz curves over $\mathbb{F}_{2^{23}}, \mathbb{F}_{2^{29}}, \mathbb{F}_{2^{37}}, \mathbb{F}_{2^{43}}$ specified in `SEEDS.json`.
   - Every solve recovers $k_{\text{rec}} \in [1, r-1]$ from a genuine DP collision (canonicalized over $\langle -1, \tau \rangle$ for quotiented walks) and verifies $[k_{\text{rec}}]G = Q$ (`100%` exact solve gate).
   - Measure:
     - Empirical $\sqrt{2n}$ step reduction (`mean_plain / mean_quotient`) against exact theoretical $\sqrt{2n} \in \{6.7823, 7.6158, 8.6023, 9.2736\}$,
     - Exact walk-constant inflation $c_{\text{walk}} = E[\text{steps}] / \sqrt{\pi r / (4n)}$ (and $E[\text{steps}] / \sqrt{\pi r / 2}$ for `plain_unquotiented_koblitz`),
     - Branch-selection entropy / non-uniformity comparing `HW(x)` (`bailey_sigma_dp_only`) vs circular autocorrelation (`rot_invariant_poly_key`) vs uniform table selection,
     - Combined `ECC2K-130` projected net `ns / solve` ranking: `(ns/step at n=131) * (n=43 walk-constant inflation) / sqrt(orbit_size)`.

3. **Panel 3 — Prime-Field `Fp64` Branch-Free vs Branching Montgomery Rho Kernel (`24..36b` Prime-Order `E(F_p)`):**
   - On four verified general ordinary prime-order curves ($j \notin \{0, 1728\}$, non-anomalous) at `24b, 28b, 32b, 36b` from `SEEDS.json`, benchmark `W = 64` negation-class Montgomery Pollard rho steps (`143,360` steps per curve, `7` interleaved rounds, `A/A` drift gate `<= 1.5%`) comparing:
     - `fp64_branching`: standard branching `if`-reductions and `y`-canonicalization,
     - `fp64_branchfree`: branch-free arithmetic mask / conditional-select reductions and negation canonicalization.
   - Verify `100%` bit-identical step-by-step state equality between `fp64_branchfree` and `fp64_branching` across all lanes and rounds.
   - Execute `256` E2E verified solves per kernel (`64` per rung across `24b, 28b, 32b, 36b`, `512` total verified solves, `100%` `[k_rec]G == Q`), confirming `1.0000` step-count identity, OLS log-log slope $\alpha \approx 0.50$ (`0` change to $\Omega(\sqrt{N})$), and constant-factor native wall-clock speedup.

4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`lean/RhoNativeCanonSigma.lean`):**
   - Build under `leanprover/lean4:v4.34.1` with zero external dependencies, `0 sorry`, standard axioms only, and `lake build < 5 s`.
   - Prove `>= 35` theorems covering: cyclic rotation algebra on `Fin n`, constructive rotation-invariance of Hamming weight and circular autocorrelation (`IDEA-20261015-2d8e5a`), exact $\langle -1, \tau \rangle$-equivariance of Bailey `sigma`, `SIGMA_SIGN=2`, `rot_invariant_poly_key`, and `v3` table walks, DP-only canonicalization orbit-collision completeness, exact `ECC2K-130` orbit size $2 \cdot 131 = 262$ preserving $\Omega(\sqrt{r})$, exact DP-amortization bounds (`c_step + c_canon / D -> c_step`), Montgomery batch-inversion multiplication count identity, and branch-free conditional-select equivalence for `Fp64`.

## 2. Invalidation & Acceptance Gates

- **Exact Algebraic Verification:** `100%` curve membership, basis-isomorphism round-trip, Frobenius equivariance, and `100%` `[k_rec]G == Q` on all `1,536` Koblitz E2E solves and all `512` (`256` per kernel) prime-field `Fp64` E2E solves.
- **Bit-Identical Parity (Panel 3):** `0` bit discrepancies between `fp64_branchfree` and `fp64_branching` across all benchmarked steps and all `256` solves.
- **Timing Controls:** Interleaved `A/A` drift strictly within `±1.5%` on Panel 1 and Panel 3; total `benchrec` wall time strictly `< 45 s`.
- **Lean 4 Integrity:** `>= 35` theorems, `0 sorry`, standard axioms only, `lake build` exit `0`.
- **Hygiene:** Zero `PCC-*` IDs minted; `[pcc:unverified]` attached to every empirical metric; `SEEDS.json` immutable after Commit 1.
