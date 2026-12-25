# Protocol — Prime-Field Isogeny-Volcano O-Ideal Norm Decomposition & Elliptic AG Code Syndrome Decoding

Frozen before code or timing outcomes: 2026-12-25. Study `PRIME-VOLCANO-NORM-AG-CODE-20261225`.
Seed manifest: `SEEDS.json` (immutable after Commit 1). Predictions: `PREDICTIONS.md`.
Public synthetic prime-order `E(F_p)` toy curves only; zero private keys or external targets.
All empirical findings and pre-registered claims in this study carry `[pcc:unverified]`.

## Research Question

We investigate two distinct non-Semaev prime-field `E(F_p)` relation-discovery mechanisms to determine whether either mechanism breaks the `O(sqrt(N))` Pollard-rho barrier `[pcc:unverified]`:

1. **Arm A — Small-`|D|` Isogeny-Volcano Endomorphism-Ring `O`-Ideal Norm-Equation Decomposition:**
   Can small CM discriminant `|D|` ordinary curves (and curves on a crater or floor of an `ell`-isogeny volcano with explicit small-degree endomorphisms `phi_i in End(E)`) compress discrete-logarithm relations in `O / I_N` below `O(sqrt(N))`, either via 2D `O`-ideal lattice reduction, higher-rank `r`-tuple (`r in {3, 4}`) commuting-endomorphism lattice lifts, or `O`-ideal norm-`<= B` volcano factor-base search `[pcc:unverified]`?

2. **Arm B — High-Degree Riemann-Roch `L(mO)` & Elliptic AG Goppa Code `C_L(D, mO)` Syndrome / Key-Equation Decoding:**
   Can encoding a factor base `D = P_1 + ... + P_n` on `E(F_p)` as an elliptic AG evaluation code `C_L(D, mO)` (dual residue code `C_Omega(D, mO)`) allow polynomial-time syndrome / error-locator key-equation decoding (`O(m^3)`) to discover weight-`t` point decompositions (`sum_{i in S} P_i = Q` or `sum_{i in S} c_i P_i = Q`) at sub-rho complexity `[pcc:unverified]`?

## Experimental Matrix & Curve Construction

All curves are public synthetic ordinary elliptic curves `E / F_p: y^2 = x^3 + a x + b` with prime group order `N = #E(F_p) = p + 1 - t` (`2^{b-1} < N < 2^b`, exact point counting via deterministic order verification and Hasse-interval prime check).

### Arm A Matrix (`b in {14, 16, 18, 20, 22}` bits)

- **Small-`|D|` maximal CM crater curves (`v >= 1`, `End(E) = O_K`):**
  Constructed via exact Cornacchia `4p = t^2 + |D| v^2` and exact Hilbert class polynomials `H_D(X)`:
  - `|D| = 3` (`j = 0`, `|Aut| = 6`, `omega^2 - omega + 1 = 0`),
  - `|D| = 4` (`j = 1728`, `|Aut| = 4`, `omega^2 + 1 = 0`),
  - `|D| = 7` (`j = -3375`, `|Aut| = 2`, `omega^2 - omega + 2 = 0`),
  - `|D| = 8` (`j = 8000`, `|Aut| = 2`, `omega^2 + 2 = 0`),
  - `|D| = 11` (`j = -32768`, `|Aut| = 2`, `omega^2 - omega + 3 = 0`),
  - `|D| = 19` (`j = -884736`, `|Aut| = 2`, `omega^2 - omega + 5 = 0`),
  - `|D| = 20` (`h(-20) = 2`, `H_{-20}(X) = (X - 632000)^2 - 5 * 282880^2`, `omega^2 + 5 = 0`).
- **Non-maximal `3`-isogeny volcano floor curves (`v > 1`, `3 | v`, `End(E_1) = Z + 3 O_K`):**
  For `D_K in {-3, -4}` with `3 | v` (`4p = t^2 + |D_K| (3 v_0)^2`), construct crater `E_0` and descend to floor `E_1` (`D = -27` and `D = -36`, prime order `N`) via an explicit `F_p`-rational Vélu `3`-isogeny `phi: E_0 -> E_1` from a non-horizontal root `x_0 in F_p` of the `3`-division polynomial `psi_3(x) = 3x^4 + 6ax^2 + 12bx - a^2`, checking `j(E_1) != j(E_0)` and dual isogeny `phi_hat(phi(P)) = [3] P`.
- **Matched generic large-`|D|` controls:**
  Random prime-order curves `E(F_p)` at each bit size `b in {14, 16, 18, 20, 22}` with `|D_Frob| = 4p - t^2 > 2^{b-2}` and `v = 1`.
- **Measurements per Arm A curve:**
  1. Exact endomorphism eigenvalue `lambda mod N` satisfying `lambda^2 - s lambda + q == 0 (mod N)` (plus explicit curve-map check on `D in {-3, -4}` and volcano floor `E_1`).
  2. Exact 2D Gauss-Lagrange reduction of `L_N = {(a, b) in Z^2 : a + b lambda == 0 (mod N)}` in both Euclidean norm `||(a, b)||_2` and algebraic norm `Q_D(a, b) = a^2 + s a b + q b^2`, plus exact 2D Babai/Voronoi CVP norm across `30` deterministic targets `k in Z/NZ`.
  3. Higher-rank `r`-tuple (`r in {3, 4}`) LLL lattice reduction on `L_N^{(r)} = {c in Z^r : sum c_j lambda_j == 0 (mod N)}` for distinct small-norm commuting endomorphisms `{phi_1, ..., phi_r} subset End(E)`: count exact `Z`-kernel vectors (`Phi(c) = 0 in End(E)`), record kernel norm vs first non-kernel vector norm and Babai CVP residual norm.
  4. `O`-ideal norm-`<= B` volcano factor-base `F_O(B)` coverage and meet-in-the-middle search, plus `O^*`-orbit-reduced cycle-free Pollard rho vs matched generic cycle-free Pollard rho over `30` independent targets (`ops30` = mean group operations across 30 independent targets, plus median, 95% bootstrap CI, and wall time).

### Arm B Matrix (`b in {12, 14, 16, 18, 20}` bits)

- **Riemann-Roch spaces and AG codes:**
  For prime-order curves at `b in {12, 14, 16, 18, 20}` and pole orders `m in {4, 6, 8, 12}`:
  - Construct explicit basis `L(m O) = {f_1, ..., f_m}` ordered by pole order `0, 2, 3, ..., m` (`1, x, y, x^2, x y, ...`), exact multiplication tensor `M_{a,b,k}` modulo `y^2 = x^3 + a x + b`, and `m x n` evaluation matrix `H` on factor base `D = P_1 + ... + P_n`.
- **Sub-arm B1 (Exact Elliptic AG Syndrome / Locator-Function Decoder):**
  Solve the `(m - r) x r` error-locator key equation `S c = 0` (`r = t + 1`, `t = floor((m - 2)/2)`) via exact `F_p` Gaussian elimination (`O(m^3)`), evaluate `Lambda(P_i)` across `D`, and solve `H_S e_S = s` for error values `e_S`.
- **Sub-arm B2 (Positive Control vs Cryptographic Target & Threshold Regimes):**
  - **Positive control:** `30` planted weight-`t` AG error syndromes `s = H e` (`t <= floor((m - 2)/2)`) per `(b, m)` cell; require `100%` exact recovery of `(S, e_S)` in polynomial time.
  - **Cryptographic target (`Q = [k] G not in D`):** Feed `s(Q)` and `s(-Q)` across `30` independent targets per `(b, m)` cell to the same AG decoder; additionally measure exact overconstraint survival probability `Pr[exists weight-t solution H e = s(-Q)]` across regimes `t <= m - 2`, threshold `t = m - 1` (planted and random `t = m - 1` group relations `sum_{i in S} P_i = Q` vs non-relations), and over-threshold `t = m` (linear-algebra solutions vs group-law hit rate `sum [e_i] P_i == Q`).
  - **End-to-end scaling vs matched cycle-free Pollard rho (`14..20b`):** Compare `m = 4` (`t = 3`) AG-rank relation search and `m = 3` (`t = 2`) collinearity search against matched cycle-free Pollard rho on identical curves and `30` targets (`ops30`, wall time, and OLS log-log scaling exponents with 95% bootstrap CIs).

## Core Lean 4 Formalization

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) in `lean/VolcanoNormAgCode.lean` formalizing `28+` algebraic theorems on rank-2 `Z[omega]` collapse, norm multiplicativity, `sqrt(N)` lattice norm lower bounds, Riemann-Roch dimension, divisor-degree conservation, and the AG-code codimension/distance obstruction `[pcc:unverified]`.

## Engineering & Runtime Guardrails

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`), `cargo test --release`, `cargo clippy --all-targets -- -D warnings`.
- Strict bounded loop caps on every search/walk/solver routine; total `benchrec` wall time `< 45 s` (target `< 25 s`).
- Strict 3-commit protocol; `SEEDS.json` immutable after Commit 1; clean-tree `benchrec` (`commit_dirty: false`); `otto audit --reverify` and `otto lint-prose` pass; `REPORT.md`, `REPORT.svg`, `REPORT.pdf` (`< 64 KiB` each); `tools/prepush_research_gate.py --base origin/main` passes.
