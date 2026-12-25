# Protocol: CONSTRUCTION-NORMAL-FORM-BIAS-20261223

## 1. Objective & Atlas Lead Context (`LEAD-ICP-construction-normal-form`)

Close the final `open_unexamined` lead in the 213-lead prime-field ECDLP YAML atlas (`LEAD-ICP-construction-normal-form`: *"Normal form and calibrated instruments for proposed prime-field attack systems — dedup, result classes, estimator bias, dynamic range"*) by building, formally proving in Lean 4, and empirically auditing two coupled methodological instruments over $\mathbb{F}_p$:

1. **Part A — Decidable Canonical Normal-Form Compiler & Equivalence Quotienter (`NF(sys)`):**
   Every proposed prime-field ECDLP relation/collision system `sys` is compiled mechanically through a 5-pass canonicalizer (birational curve-chart normalization to $\mathbb{P}^1_x$ / Weierstrass $j$-class, linear/definitional auxiliary & secant/Padé elimination, monic degree-sequence sorting, stabilizer symmetry-group identification, and solver-oracle / transfer-ring canonicalization) into the decidable 7-tuple normal form:
   $$\mathrm{NF}(\mathrm{sys}) = (\texttt{base\_class},\; \texttt{arity\_m},\; \texttt{nvars},\; \texttt{deg\_seq},\; \texttt{symmetry\_quotient},\; \texttt{solver\_oracle},\; \texttt{transfer\_field\_deg}).$$
   We evaluate `NF(sys)` across a canonical catalog of **`64` proposed prime-field ECDLP formulations** (`P01..P64`) spanning all 14 campaign families and verify exact finite-field solution-set and solution-count equivalence on sealed $\mathbb{F}_{101}$ and $\mathbb{F}_{257}$ fixtures across every pair placed in the same normal-form fiber (`0` false merges).
2. **Part B — Single-Cell & Narrow-Window Exponent Estimator Bias Audit (`8..28`-Bit Prime Ladder, `Stream A` + `Stream A'`):**
   We benchmark **4 exponent estimators** (`est_single_cell`, `est_narrow_ols_12_20`, `est_top_diff_24_28`, and `est_aic_two_term_debiased`) across **6 ground-truth campaign & synthetic work curves with known asymptotic exponents** (`alpha_true in {0.500, 0.500, 0.500, 0.600, 1.000, 0.400}`) over an `11`-point prime-order curve ladder (`b in {8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28}` bits), quantifying exact false-sub-$\rho$ trigger rates (`alpha_hat < 0.48` when `alpha_true >= 0.50`), root-mean-square error (`RMSE`), dynamic-range starvation (`ops(p_max)/ops(p_min) < 16x`), and planted `alpha_true = 0.400` GTTD recovery (`> 4 sigma` separation from `0.500`).

## 2. Part A Specification: `64`-Proposal Catalog & Native Finite-Field Equivalence Audit

1. **5-Pass Deterministic Normal-Form Compiler (`#![forbid(unsafe_code)]` Zero-Dep Rust):**
   - **Pass 1 (Birational Chart Canonicalization):** Normalizes `ShortWeierstrass`, `WeierstrassScaled(u)`, `WeierstrassAffineShift(r)`, `MontgomeryX`, `TwistedEdwardsV`, `JacobiQuarticUV`, and `HesseCubicInflection` to canonical Weierstrass isomorphism class via explicit $\mathrm{PGL}_2(\mathbb{F}_p)$ / birational coordinate maps.
   - **Pass 2 (Definitional & Linear Auxiliary Elimination):** Eliminates intermediate split-graph secant slopes/intercepts $(\lambda_j, \nu_j)$, affine secant ordinates $y_i$, Riemann–Roch $L((k+1)\mathcal{O})$ Padé coefficients, Newton power sums $(p_1 \dots p_k) \to (e_1 \dots e_k)$, and shifted symmetric bases.
   - **Pass 3 (Canonical Degree Sequence):** Strips tautologies, normalizes homogenized resultant associations, and sorts reduced generator total degrees into non-decreasing `deg_seq`.
   - **Pass 4 (Symmetry Quotient Identification):** Classifies the ideal's canonical variable-group quotient in `{Id, SymmetricSm, BipartiteSplit, GraphCycleKernel, CleavageInvolution, MobiusAff1}`.
   - **Pass 5 (Solver Oracle & Transfer Degree Canonicalization):** Maps equivalent algorithmic backends (`AlgebraicElimGroebner`, `PolyRemMembership`, `GraeffeCyclicSquaring`, `SplitTableCollision`, `GainGraphCycleKernel`, `PrymCleavageProjection`, `HenselJetKernel`, `BoundedHeightLiftKernel`, `RationalSurfaceMWKernel`) and canonical `transfer_field_deg` (`1` for pure $\mathbb{F}_p$, `2` for quadratic Graeffe / genus-2 $(2,2)$ cover, `3` for $\mathbb{Z}/p^3\mathbb{Z}$ jet or genus-3 $(2,2,2)$ Ciani cover, `0` for char-0 / $\mathbb{F}_p(t)$ lift).
2. **`64` Raw Proposals Across All Campaign Families:**
   - `P01..P18` (`18` proposals): Unsymmetrized Semaev $S_3 \dots S_7$ across Short Weierstrass, Weierstrass rescaled, affine-shifted Weierstrass, Montgomery $X_M$, Twisted Edwards $v_E$, Jacobi quartic $(u_J, v_J)$, Hesse inflection $z_H$, and left-associated vs balanced-tree homogenized resultants.
   - `P19..P26` (`8` proposals): Symmetrized Semaev $m \in \{3, 4\}$ in elementary symmetric $(e_1 \dots e_{m-1})$, Newton power-sum $(p_1 \dots p_{m-1})$, affine-shifted symmetric, Chebyshev symmetric, and Montgomery symmetric coordinates.
   - `P27..P35` (`9` proposals): Split-graph two-line secant $(\lambda, \nu, x, y)$, dense ordinate-eliminated Vandermonde/Brill–Noether secant determinant, Cauchy barycentric secant, Jacobi signed addition chain, and $L(4\mathcal{O}) / L(5\mathcal{O})$ Riemann–Roch Padé rational interpolation ($m = 4$ ordered and $m = 5$ $S_4$-symmetrized).
   - `P36..P39` (`4` proposals): Shared quotient-ring $M_B(X) \bmod U(X)$ membership (Horner remainder, Newton/Barrett reciprocal remainder, subproduct-tree polynomial GCD, Montgomery remainder).
   - `P40..P42` (`3` proposals): Graeffe root-squaring membership tower (Dandelin even/odd split, quadratic resultant $\mathrm{Res}_x(f, x^2 - y)$, rescaled Weierstrass Graeffe).
   - `P43..P46` (`4` proposals): $k$-split MITM $(3+2)$ / $(2+3)$ collision tables (left hash-join, transposed sorted-merge, Twisted Edwards projective split, affine-shifted $x$-tag+$y$-sign split).
   - `P47..P52` (`6` proposals): $2$-core + $1\mathrm{LP}$ (`P47..P49`: star-hub collision, spanning-tree cycle basis, signed incidence left-kernel) and $2$-core + $2\mathrm{LP}$ (`P50..P52`: iterative leaf-peeling $2$-core, DFS signed gain-graph cycles, Montgomery $2\mathrm{LP}$).
   - `P53..P58` (`6` proposals): Same-field $\mathbb{F}_p$ higher-genus projections — HLP $(2,2)$ genus-2 Mumford / Legendre-Prym / Richelot (`P53..P55`) and Ciani $(2,2,2)$ genus-3 quartic / Klein-permuted / diagonal-rescaled (`P56..P58`).
   - `P59..P60` (`2` proposals): $p$-adic $\mathbb{Z}/p^3\mathbb{Z}$ Hensel Weierstrass lift vs Greenberg length-3 Witt jet formal logarithm kernel.
   - `P61..P62` (`2` proposals): Characteristic-0 rational bounded-height lift vs imaginary-quadratic CM $\mathcal{O}_D$ norm-bounded specialization.
   - `P63..P64` (`2` proposals): Shioda–Tate $E_8$ $k = 9$ rational elliptic surface Cayley–Bacharach cubic pencil vs 2D Möbius-fixed Nagell–Weierstrass surface.
3. **Exact Finite-Field Solution-Set Verification (`F_{101}` and `F_{257}`, `Stream A` + `Stream A'`):**
   On universal 5-chart curves over $\mathbb{F}_{101}$ (`mu = 30` for `Stream A`, `mu = 32` for `Stream A'`, `#E = 84 = 12 * 7`) and $\mathbb{F}_{257}$ (`mu = 22, #E = 228 = 12 * 19` for `Stream A`; `mu = 4, #E = 264 = 24 * 11` for `Stream A'`), with `4` target elements $T$ per `(p, stream)` cell (`16` fixtures $\times$ `64` raw native chart/equation solvers = `1,024` exact evaluations), every proposal solves its **raw** formulation natively and projects solutions to canonical group-element relation fingerprints on $E(\mathbb{F}_p)$, checking `100%` intra-fiber solution-set and solution-count equality across all pairs in the same normal-form fiber.

## 3. Part B Specification: `8..28`-Bit Prime Ladder & `4` Exponent Estimators

1. **Sealed `8..28`-Bit Prime-Order Curve Ladder (`11` Primes):**
   $p \in \{251, 1021, 4093, 16381, 65521, 262139, 1048573, 4194301, 16777213, 67108859, 268435399\}$ (`b = 8, 10, ..., 28` bits), each paired with a verified prime-order Short Weierstrass curve $E_b/\mathbb{F}_{p_b}$ ($|E_b(\mathbb{F}_{p_b})| = n_b$ prime).
2. **`6` Ground-Truth Campaign & Oracle Work Models (`16` Replicate Series/Stream $\times$ `2` Streams = `32` Series/Model, `192` Series Total):**
   - `M1_pure_pollard_rho` (`alpha_true = 0.500`, zero setup): Mean steps of `8` real distinguished-point / cycle-free Pollard-$\rho$ ECDLP solves per replicate on $E_b(\mathbb{F}_{p_b})$ ($\mathbb{E}[\text{ops}] = \sqrt{\pi n_b / 2}$).
   - `M2_cold_setup_rho_w16_r32` (`alpha_true = 0.500`, logarithmic setup): Cold $W = 16, R = 32$ staged $\rho$ cost $96 \ln p_b + \mathrm{walk\_ops}(p_b)$ (reproducing the `0.12..0.22` apparent narrow-window slopes over `12..20`b).
   - `M3_batch_simd_rho` (`alpha_true = 0.500`, amortized sub-unit prefactor + setup): Word-packed / batch-inversion $\rho$ cost $18.0 + 0.18 \cdot \mathrm{walk\_ops}(p_b)$ ($c_1 = 0.18 < 1$, exposing single-cell $\log(\text{ops})/\log(p) < \alpha$ negative bias).
   - `M4_m5_mitm_turnover` (`alpha_true = 0.600`, two-exponent crossover + setup): `#3357 -> #3360 / #3383` $m = 5$ $(3+2)$-split MITM work $4.5 + 0.42 p_b^{0.40} + 0.019 p_b^{0.60}$ with stochastic collision replicates (apparent `~0.416` sub-$\rho$ slope over `12..20`b before turning upward past `0.52` at `24..28`b toward `0.600`).
   - `M5_same_field_genus23_proj` (`alpha_true = 1.000`, linear $O(p)$ + setup): Same-field $\mathbb{F}_p$ HLP $(2,2)$ / Ciani $(2,2,2)$ / $E_8$ projection probe cost $800.0 + 0.30 p_b$ with geometric hit-count replicates.
   - `M6_planted_subrho_gttd_040` (`alpha_true = 0.400`, positive-control sub-$\rho$ oracle): Planted sub-$\rho$ GTTD oracle $15.0 + 1.60 p_b^{0.40}$ with matched stochastic replicates.
3. **`4` Evaluated Exponent Estimators & False-Sub-$\rho$ Criterion (`alpha_hat < 0.48`):**
   - `est_single_cell`: Single-prime ratio $\hat{\alpha} = \ln \mathrm{ops}(p_{20}) / \ln p_{20}$ at the standard `20`-bit screen prime $p_{20} = 1048573$ (plus full `8..28`b cell sweep diagnostic).
   - `est_narrow_ols_12_20`: Narrow-window 5-point log-log OLS slope across $b \in \{12, 14, 16, 18, 20\}$ bits (plus 4-point `12..18`b diagnostic).
   - `est_top_diff_24_28`: 2-point high-bit secant slope $(\ln \mathrm{ops}(p_{28}) - \ln \mathrm{ops}(p_{24})) / (\ln p_{28} - \ln p_{24})$.
   - `est_aic_two_term_debiased`: $\mathrm{AIC}_c$-selected non-negative asymptotic model over $\{c_1 p^\alpha,\; c_0 + c_1 p^\alpha,\; c_{\log}\ln p + c_1 p^\alpha,\; c_0 + c_1 p^{\alpha_1} + c_2 p^{\alpha_2}\}$ ($\alpha_2 \ge \alpha_1 + 0.15$, leading term $\ge 25\%$ share at $p_{\max}$) fitted by relative-error NNLS + log-space likelihood over `8..28` bits, with $B = 64$ bootstrap replicates for $\hat{\sigma}_{\mathrm{boot}}$ and mandatory **calibration gate** requiring `dynamic_ratio = ops(p_max)/ops(p_min) >= 16.0` and $(0.50 - \hat{\alpha}) / \hat{\sigma}_{\mathrm{boot}} > 4.0$ before certifying sub-$\rho$.

## 4. Correctness Gates & Frozen Numeric Falsifier

- **Exactness Gates:**
  1. `0` intra-fiber solution-set or solution-count mismatches across all `16` $(\mathbb{F}_{101}, \mathbb{F}_{257}) \times (\text{Stream } A, A')$ fixtures (`100%` fiber equivalence).
  2. `100%` of real Pollard-$\rho$ walks across `8..28` bits recover the exact planted discrete logarithm $x^* G_b = Q_b$ on $E_b(\mathbb{F}_{p_b})$.
  3. Zero `sorry` and standard axioms only (`[propext, Classical.choice, Quot.sound]`) in Lean 4 (`leanprover/lean4:v4.34.1`).
- **Frozen Numeric Falsifier / Decision Criterion:**
  - **Uncalibrated-Estimator & Duplicate-Proposal Null Falsified (`MECHANISM-CONFIRMED-NF-QUOTIENT-AND-CALIBRATED-ESTIMATOR`):** `est_single_cell` or `est_narrow_ols_12_20` exhibits `> 25%` false-sub-$\rho$ trigger rate (`alpha_hat < 0.48`) across the additive-overhead `alpha_true >= 0.50` work models (`M2..M5`), WHILE `est_aic_two_term_debiased` achieves `0%` false-sub-$\rho$ rate across all `alpha_true >= 0.50` models (`M1..M5`) and `100%` sub-$\rho$ recovery (`alpha_hat < 0.48`, `dynamic_ratio >= 16x`, separation `> 4 sigma` from `0.50`) on the planted `alpha_true = 0.400` oracle (`M6`), AND `NF(sys)` compresses the `64` proposals by `>= 2.5x` (`K_nf <= 25`) with `0` solution-set mismatches on $\mathbb{F}_{101}, \mathbb{F}_{257}$.
  - **Lead Mechanism Falsifier (`FALSIFIER-LEAD-MECHANISM-REFUTED`):** Triggered if `NF(sys)` has `>= 1` intra-fiber solution-set mismatch or compression `< 2.5x`, OR neither `est_single_cell` nor `est_narrow_ols_12_20` exceeds `25%` false-sub-$\rho$ rate on `M2..M5`, OR `est_aic_two_term_debiased` has `> 0%` false-sub-$\rho$ rate or `< 100%` recovery on `M6`.

## 5. Governance & Freeze Discipline

Strict 3-commit protocol: Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and top `docs/ACTIVE.md` bullet (`PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are never modified after Commit 1); Commit 2 implements zero-dep `#![forbid(unsafe_code)]` Rust in `native/` + zero-dep core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`) in `lean/`; Commit 3 records `results/measurements.json`, closed `tools/benchrec.py` record, Otto audit (`otto audit --reverify` exit `0`), `REPORT.{md,svg,pdf}` (`< 64 KiB`), and `tools/prepush_research_gate.py` (`STATUS: OK`), tagging every empirical claim `[pcc:unverified]` and minting zero `PCC-*` IDs.
