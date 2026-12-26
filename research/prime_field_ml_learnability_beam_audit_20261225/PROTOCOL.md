# Protocol: ML-LEARNABILITY-BEAM-AUDIT-20261225

Date: 2026-12-25
Branch: `research/prime-ml-learnability-beam-audit-20261225`
Directory: `research/prime_field_ml_learnability_beam_audit_20261225/`
Atlas Lead: `LEAD-EXO-ml-learned-models` ("Machine learning / neural and RL approaches to ECDLP and its subroutines")
Ledger References: `EXP-ECDLP-9f7772`, `IDEA-20260806-94676a`, `H-ECDLP-77fa7c`, `H-ECDLP-15dc5f`, `DEC-20261025-ebc3a9`, `DEC-20261025-2963f2`
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

Machine-learning proposals for the elliptic-curve discrete logarithm problem (ECDLP) attempt to (i) predict logarithm bits (`LSB(k)`, `MSB(k)`, Hamming `parity(k)`) directly from affine coordinates `(x([k]P), y([k]P))`, (ii) train a public coordinate transition heuristic (`EXP-ECDLP-9f7772`: `x_mod_7 / exact / beam 8`, `2,048` training samples) to guide a beam solver with Pollard rho fallback, or (iii) learn an additive latent linearization `phi : E(F_p) -> R^d` satisfying `phi(P + Q) = phi(P) + phi(Q)` (`IDEA-20260806-94676a`).

As formalized in `IDEA-20260806-94676a`, an exact non-zero additive linearization over `Z/NZ` (`N` prime) IS a discrete logarithm oracle, while any generic trained model of `S` bits acts solely as preprocessing advice subject to `S * T^2 = Omega(N)` (competing directly against a plain Bernstein–Lange distinguished-point table of equal storage `S`). The sole opening is coordinate structure (Type III non-generic leakage), which is empirically falsifiable only when benchmarked simultaneously against a **planted homomorphic-leak positive control** (proving the learners detect real structure) and a **random-relabelling / scrambled-group null** (isolating coordinate structure from memorization).

This study resolves `LEAD-EXO-ml-learned-models` (`EXP-ECDLP-9f7772`, `IDEA-20260806-94676a`, `H-ECDLP-77fa7c`) via three coupled empirical panels and a zero-dependency Lean 4 formalization:

1. **Panel 1 — Coordinate-to-Log-Bit Learnability Control Ladder (`12b..22b`, `6` rungs, `24` prime-order curves + `24` cofactor-2 positive-control curves + planted coordinate controls + permutation nulls).**
2. **Panel 2 — Full Execution of `EXP-ECDLP-9f7772` (`x_mod_7 / exact / beam 8`, `2,048` training samples, `48` fresh `12b..18b` prime-order curves, `768` public targets + nested `192`-target core, honest `W = 16` Pollard rho fallback vs matched cold `rho`, `rho_aa`, `bsgs_plain`, and equal-memory `bernstein_lange_advice`).**
3. **Panel 3 — Latent-Linearization Reconstruction Test (`IDEA-20260806-94676a`, `12` prime-order curves vs planted additive/torus controls and scrambled-group nulls across unpenalized MLP, variance-regularized MLP, and exact spectral ridge encoders).**
4. **Panel 4 — Core Zero-Dependency Lean 4 Formalization (`lean/MlLearnabilityBeamAudit.lean`, `leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only).**

## 2. Panel 1 — Coordinate-to-Log-Bit Learnability Control Ladder

- **Curve ladder (`6` rungs × `4` curves = `24` prime-order curves):** For each bit size `b in {12, 14, 16, 18, 20, 22}`, deterministically generate `4` distinct ordinary Short Weierstrass curves `E(F_p): y^2 = x^3 + a x + b` with prime `p`, prime group order `N = #E(F_p)` satisfying `2^{b-1} < N < 2^b` (with `N >= 2,200` at `b = 12` to guarantee disjoint `1,024 + 1,024` splits), `j != 0, 1728`, and verified generator `P != O`, `[N]P == O`.
- **Feature map (`F = 32` FP64 coordinate features, strictly from `(x([k]P), y([k]P))` and public `p`):**
  - Normalized coordinates: `x / p`, `y / p` (`2`).
  - Binary bit-decompositions: `8` LSBs of `x`, `8` LSBs of `y`, `4` MSBs of `x`, `4` MSBs of `y` (`24`).
  - Modular residues: `(x mod 3) / 2`, `(x mod 5) / 4`, `(x mod 7) / 6`, `(x mod 11) / 10` (`4`).
  - Legendre symbols: `(x | p)` and `(y | p)` in `{-1, 0, +1}` (`2`).
- **Strictly disjoint splits:** Per curve, sample `n_train = 1,024` and `n_test = 1,024` mutually disjoint scalar logarithms `k in [1, N - 1]` without replacement (zero train/test logarithm overlap).
- **Binary targets (`3`):** `LSB(k) = k & 1`, `MSB(k) = 1[k >= N/2]`, and Hamming `parity(k) = popcount(k) & 1`.
- **Three zero-dependency Rust learners:**
  1. `mlp_h32`: 2-layer FP64 MLP (`32 -> 32 ReLU -> 1 sigmoid`), mini-batch SGD (`batch = 32`, `24` epochs, cosine LR `0.08 -> 0.001`, L2 `1e-4`).
  2. `gbdt_32x3`: Gradient-boosted decision-tree ensemble (`32` depth-3 trees, `16`-bin histogram split search, `lr = 0.15`, leaf L2 `1.0`).
  3. `logreg_l2`: L2-regularized logistic linear probe (`lambda = 1e-2`, `10` damped Newton-IRLS iterations via exact Cholesky solve on standardized features).
- **Four evaluation regimes:**
  1. **Authentic `cofactor-2` Legendre positive control (`24` curves, `LSB(k)`):** Curves `y^2 = x^3 + a x` with `#E(F_p) = 2 * N'` (`N'` prime, `2^{b-1} < 2*N' < 2^b`) and generator `P` of order `2*N'` satisfying `(x(P) | p) = -1`, where the 2-descent homomorphism gives `(x([k]P) | p) = (-1)^k` directly in coordinate feature `30` (zero synthetic feature tampering).
  2. **Planted coordinate-bit positive control (`24` curves × `3` targets × `3` learners = `216` runs):** Couples bit `0` of `x` to the target bit (`LSB`, `MSB`, or `parity`), proving every learner and feature pipeline detects coordinate leakage across all `3` target types.
  3. **Genuine prime-order `E(F_p)` (`24` curves × `3` targets × `3` learners = `216` runs, `221,184` held-out predictions):** Evaluates held-out accuracy, ROC-AUC, binomial `z`-score vs `0.50`.
  4. **Random-relabelling permutation null (`24` curves × `3` targets × `3` learners = `216` runs):** Identical curves and coordinate features with randomly permuted target labels; tests difference `z_diff` vs genuine `E(F_p)` and Two One-Sided Tests (TOST) equivalence within `±1.5%`.

## 3. Panel 2 — Full Execution of `EXP-ECDLP-9f7772` (`x_mod_7 / exact / beam 8`)

- **Fresh cohort (`48` prime-order curves × `16` public targets = `768` targets):** `12` fresh ordinary prime-order curves at each of `12b, 14b, 16b, 18b`, strictly disjoint by `(p, a, b)` from Panel 1. Predeclared nested `192`-target core (`6` curves/rung × `8` targets/curve) and `576`-target extension are reported separately per `EXP-ECDLP-9f7772`.
- **Unified operation accounting:** All five arms execute over the exact same affine Short Weierstrass `F_p` arithmetic backend recording `group_ops`, `fp_mul`, `fp_sqr`, `fp_inv`, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`, `peak_table_entries`, and wall-clock `ms`. Every returned scalar `x` is independently verified for `[x]P == Q` and `0 <= x < N`.
- **Five matched arms (`768` targets each -> `3,840` total E2E verified solves):**
  1. **`exp_9f7772_beam8_hybrid` (`x_mod_7 / exact / beam 8` + honest `W = 16` rho fallback):**
     - **Training (`2,048` samples):** Samples `2,048` public training pairs `(k_i, [k_i]P)` per curve (charging all scalar multiplications and view evaluations to `train_ops30` and table storage to `2,048` entries) and estimates the empirical log-likelihood table over `4` public views `{x(R) mod 7, x(2R) mod 7, x(R+P) mod 7, x(R-P) mod 7}` for the next halving bit `b_t in {0, 1}` of `k`.
     - **Online `beam = 8` search:** From `Q`, expands up to `beam = 8` partial-halving states across `b` bit depths (`R_{t+1} = [2^{-1}](R_t - b_t P)`), scoring each expansion by the trained 4-view `x_mod_7` table and testing each beam candidate against `O` / `[k_cand]P == Q` (strictly bounded at `<= 16 * b` candidate checks; charging all group ops to `beam_ops30`).
     - **Honest fallback:** On any miss, runs the identical cold `W = 16` `cyclefree_pollard_rho` solver with the exact same per-target seed (zero shared state/cache; charging all fallback ops to `fallback_ops30`).
     - Reports candidate-only hit rate (comparing against the binomial query-count ceiling `B_queries / N`), fallback rate, counterfactual cold 1-target `ops30 = train_ops30 + beam_ops30 + fallback_ops30`, and `m = 16`-target amortized `ops30 = train_ops30 / 16 + beam_ops30 + fallback_ops30`.
  2. **`cyclefree_pollard_rho` (Cold `W = 16` baseline):** Batched Montgomery-inversion `16`-lane Pollard rho with `32`-step deterministic additive random walk, distinguished-point collision detection, strictly bounded iteration cap with deterministic re-seed on cap (`0` training cost, `0` precomputed memory).
  3. **`cyclefree_pollard_rho_aa` (A/A control):** Exact replay of `cyclefree_pollard_rho` with identical per-target seeds verifying `0` arithmetic work drift.
  4. **`bsgs_plain` (Exact Baby-Step Giant-Step):** `m_step = ceil(sqrt(N))` baby steps and giant steps using `W = 16` batched Montgomery inversion (reporting both cold 1-target and `m = 16`-target amortized costs).
  5. **`bernstein_lange_advice` (Matched-memory `2,048`-entry distinguished-point table):** Offline precomputation builds `2,048` distinguished-point chains of length `L in {2, 4, 8, 16}` at `{12b, 14b, 16b, 18b}` (matching `EXP-ECDLP-9f7772`'s `2,048`-point storage budget with strictly less offline work), and online walks from `Q` query the DP table (falling back honestly to `W = 16` rho on any rare cap miss), reporting online-only, cold 1-target, and `m = 16`-target amortized `ops30`.

## 4. Panel 3 — Latent-Linearization Reconstruction Test (`IDEA-20260806-94676a`)

- **Cohort:** `12` fresh prime-order curves (`3` per rung across `12b, 14b, 16b, 18b`), paired with `12` **scrambled-group nulls** (cryptographic bijective relabelling destroying affine coordinates while preserving the group law), `12` **planted additive-group positive controls** (`(x_k, y_k) = (k, (7k + 13) mod p)` on non-wrapping `k in [1, N/4)`), and `12` **planted torus rotation controls** (`(cos(2pi k/N), sin(2pi k/N))` verifying exact 2D linear rotation `T_Q` reconstruction).
- **Split:** `1,024` training pairs `(A_i, B_i, A_i + B_i)` and `1,024` held-out test pairs built from strictly disjoint logarithm pools.
- **Encoders (`d = 4`):**
  1. `mlp_unpenalized`: 2-layer MLP `32 -> 32 -> 4` minimizing pure `||phi(P+Q) - (phi(P) + phi(Q))||^2` (measuring trivial constant collapse `std(phi)` on `E(F_p)` vs anchored positive-control recovery).
  2. `mlp_varnorm`: 2-layer MLP `32 -> 32 -> 4` minimizing `||phi(P+Q) - (phi(P) + phi(Q))||^2 + lambda_var * ||Cov(phi) - I_4||_F^2` (measuring both training memorization and held-out additivity `R^2_add` and linear predictability `R^2_corr`).
  3. `ridge_spectral`: Exact closed-form ridge/generalized-eigenvalue linear encoder `W in R^{4 x 32}` minimizing `E[||W(f(P+Q) - f(P) - f(Q))||^2]` subject to unit output covariance.

## 5. Pre-registered Numeric Falsifier (`FALSIFIER-ML-COORDINATE-LEAK-OR-BEAM-WIN`)

The obstruction / null conclusion for `LEAD-EXO-ml-learned-models` (`EXP-ECDLP-9f7772`, `IDEA-20260806-94676a`, `H-ECDLP-77fa7c`) is **falsified** (`falsifier_triggered = true`) if **any** of the following holds (with all positive controls passing):
1. **Panel 1 coordinate-bit learnability:** On genuine prime-order `E(F_p)`, any learner-target aggregate across the `6`-rung ladder exceeds chance with `|z| >= 3.0` AND beats the random-relabelling null by `> +1.5%` (`z_diff >= 3.0`).
2. **Panel 2 `EXP-ECDLP-9f7772` beam advantage:** On the `48`-curve (`768`-target) cohort, `exp_9f7772_beam8_hybrid` achieves candidate-only beam hits significantly above the query-count bound (`z >= 3.0` above `B_queries / N`), OR beats cold `cyclefree_pollard_rho` (`< 0.95x` total `ops30`), OR beats equal-memory `bernstein_lange_advice` (`< 1.0x` online or amortized `ops30`), OR beats `bsgs_plain` (`< 1.0x` amortized `ops30`).
3. **Panel 3 latent-linearization generalization:** On genuine prime-order `E(F_p)`, any encoder achieves held-out additivity `R^2_add > 0.05` or held-out linear predictability `R^2_corr > 0.05` exceeding the scrambled-group null by `> 0.03`.

## 6. Lean 4 Formalization Scope (`lean/MlLearnabilityBeamAudit.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) formally proving:
1. **Exact Latent-Linearization-Is-DLP Theorem (`IDEA-20260806-94676a`):** Any non-zero additive homomorphism `phi : Z/NZ -> Z/NZ` (`N` prime) satisfies `phi(1) != 0` and exact discrete-log recovery `x = phi(x) * (phi(1))^{-1} mod N` (plus affine-map reduction and injectivity/trichotomy).
2. **Real/Integer/Rational/Coprime Homomorphism Collapse:** Every additive homomorphism `Z/NZ -> Z`, `Z/NZ -> Z^d`, `Z/NZ -> Q`, `Z/NZ -> Q^d`, and `Z/NZ -> Z/MZ` (`Nat.Coprime N M`, including prime `N` and `1 < M < N`) is identically `0` — contrasted with the explicit non-trivial `Z/2Z` homomorphism when `2 ∣ N` (the `cofactor-2` positive control).
3. **Beam-Plus-Fallback Cost Lower Bound & Preprocessing Frontier:** Exact integer-arithmetic proof that beam-plus-fallback expected cost strictly exceeds cold rho whenever `(T_train + T_beam) * N > B * T_rho` (cold and amortized forms + concrete `12b..18b` `EXP-ECDLP-9f7772` bounds), preprocessing advice frontier `S * T^2 >= N` arithmetic (`S = 2^35, N = 2^256 -> T >= 2^110`), and balanced binary permutation-null chance symmetry (`50%`).
