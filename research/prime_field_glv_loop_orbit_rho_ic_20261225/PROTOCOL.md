# Protocol: Prime-Field GLV/GLS Isogeny-Loop Orbit Explosion, Incremental IC Sampling, and `a = -3` Neighbour Routing (`PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225`)

- **Study ID:** `PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225`
- **Experiment Spec:** `EXP-GLV-ORBIT-001` (`schema: crypto.experiment/v1`)
- **Lead / Goal / Frontier:** `LEAD-STR-glv-gls-isogeny-loop-scalar-mult`, `GOAL-ENDO-001`, `KR-RHO-0528e7`
- **Date Frozen:** `2026-12-25`
- **Status:** Preregistered before implementation and measurement. Every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`; zero `PCC-*` claims are minted.

## 1. Scientific Question & Scope

Resolve the remaining open `revisit_when` of **`LEAD-STR-glv-gls-isogeny-loop-scalar-mult`** on prime-order subgroups of ordinary prime-field elliptic curves `E(F_p)` (`14..24` bits):

1. **Panel 1 (Unit Automorphism vs Non-Unit Endomorphism Orbit-Size Dichotomy):**
   Why do unit automorphisms (`omega` on `j = 0`, `i` on `j = 1728`, `-1` on all curves) yield `O(1)` equivalence classes for Pollard rho (`sqrt(|Aut|)` speedup), whereas every non-unit endomorphism `phi in End(E) \ Z` with `deg(phi) = N(phi) >= 2` — including non-unit elements of `Z[omega]` and `Z[i]`, small-CM generators `omega_D` for `D in {-7, -8, -11, -19}`, and explicit Vélu `ell`-isogeny loops `c_loop` on generic prime-order curves — produces a multiplicative order `ord_N(lambda) >> sqrt(N)` in `(Z / N Z)^*`, making orbit canonicalization cost `Omega(ord_N(lambda)) >> sqrt(N)`?
2. **Panel 2A (Positive Control — Live GLV-2 `k*P` Speedup):**
   Verify our GLV-2 machinery is genuinely effective where theory predicts a speedup: known-scalar multiplication `k*P` on `j = 0` and `j = 1728` curves (`16..24b`) via Half-GCD balanced decomposition `k = k_1 + k_2 * lambda (mod N)` and simultaneous Shamir/JSF evaluation versus plain binary double-and-add and `4`-NAF (`100%` exact point parity, target `1.35x–1.60x+` speedup).
3. **Panel 2B (Cold ECDLP `revisit_when` Audit — IC Sampling & `a = -3` Neighbour Routing vs `W = 16` Pollard Rho):**
   - Test whether GLV-2 fast scalar multiplication (`aP + bQ` from scratch per candidate, `ic_fresh_glv2_sample`) can accelerate prime-field `m = 2` index-calculus relation sampling relative to incremental `1`-addition stepping (`R_{t+1} = R_t + step`, `ic_incremental_1add`) and matched `W = 16` cycle-free Pollard rho (`rho_w16_matched`) across `14..20b` (`100%` verified cold solves).
   - Test whether routing generic prime-order curves to an explicit isogenous/isomorphic `a = -3` neighbour model (`rho_a_minus_3_neighbour`) reduces Pollard rho cost on either pure adding walks (`0%` doublings) or doubling-mixed walks (`25%` doublings upper-bound stress test), and verify invariance of the `Omega(sqrt(N))` birthday floor.
4. **Panel 3 (Core Lean 4 Formalization):**
   Certify `35+` constructive/algebraic theorems in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `lake build < 5 s`) covering exact unit-group classification (`|Aut| in {2, 4, 6}`), non-unit non-torsion (`N(phi) >= 2 -> phi^m != 1`), exact modular order lower bound (`d >= 2, m >= 1, d^m % N = 1 -> d^m >= N + 1`), GLV-2 soundness, incremental-vs-fresh IC dominance (`1 < k_glv(b)` for all `b >= 4`), zero `a = -3` savings on pure adding walks, and `Omega(sqrt(N))` birthday-floor invariance.

## 2. Exact Curve & Endomorphism Constructions

All curves are generated deterministically from `SEEDS.json` (`splitmix64-v1`). Every group order `#E(F_p) = h * N` has prime subgroup order `N` verified by deterministic Miller-Rabin primality testing, Hasse-bound uniqueness (`|p + 1 - h*N| <= 2 sqrt(p)`), and explicit generator checks `[N]P = O`, `P != O`.

### 2.1 Panel 1 Corpus (`32` Curves, `14..24b`)
- **`8` curves with `j = 0` (`D = -3`, `E: y^2 = x^3 + B`, `p ≡ 1 mod 3`, `h = 1`, prime order `N`):**
  Bit-lengths `[14, 15, 16, 17, 18, 20, 22, 24]`.
  - Units: `-1` (order `2`), `omega: (x, y) -> (beta * x, y)` where `beta^2 + beta + 1 = 0` in `F_p` (norm `1`, order `3`), and `zeta_6 = 1 + omega = -omega^2` (norm `1`, order `6`). Note algebraically: for `omega` of order `3` (`omega^2 + omega + 1 = 0`), `N(a + b*omega) = a^2 - ab + b^2`, so `1 + omega` is a unit of norm `1` (order `6`), whereas `1 - omega` (`= -omega(1 + zeta_6)`) has norm `3` and `2 - omega` (`= 1 + (1 - omega)`) has norm `7` (matching `1 + zeta_6` norm `3` and `2 + zeta_6` norm `7` for the primitive 6th root `zeta_6 = (1 + sqrt(-3))/2`).
  - Non-units explicitly evaluated and verified on `E(F_p)`: `phi_3 = 1 - omega` (norm `3`), `phi_7 = 2 - omega` (norm `7`).
- **`8` curves with `j = 1728` (`D = -4`, `E: y^2 = x^3 + A*x`, `p ≡ 1 mod 4`, minimal cofactor `h = 2` from rational 2-torsion `(0, 0)`, prime subgroup order `N`):**
  Bit-lengths `[14, 15, 16, 17, 18, 20, 22, 24]`.
  - Units: `-1` (order `2`), `i: (x, y) -> (-x, i_p * y)` where `i_p^2 = -1` in `F_p` (norm `1`, order `4`).
  - Non-units explicitly evaluated and verified on `E(F_p)[N]`: `1 + i` (norm `2`), `2 + i` (norm `5`).
- **`8` small-CM curves (`D in {-7, -8, -11, -19}`, class number `h(D) = 1`, `2` curves per discriminant across `14..24b`):**
  - `D = -7` (`j = -3375`, `14b, 20b`, minimal cofactor `h = 4` since `2` splits in `O_K`; `omega_{-7} = (1+sqrt(-7))/2`, norm `2`, explicit degree-2 Vélu self-isogeny).
  - `D = -8` (`j = 8000`, `15b, 22b`, minimal cofactor `h = 2` since `2` ramifies in `O_K`; `omega_{-8} = sqrt(-2)`, norm `2`, explicit degree-2 Vélu self-isogeny).
  - `D = -11` (`j = -32768`, `16b, 24b`, `h = 1` prime order `N`; `omega_{-11} = (1+sqrt(-11))/2`, norm `3`, explicit degree-3 Vélu self-isogeny).
  - `D = -19` (`j = -884736`, `18b, 22b`, `h = 1` prime order `N`; `omega_{-19} = (1+sqrt(-19))/2`, norm `5`, explicit degree-5 Kohel/Vélu self-isogeny from quadratic factor of `psi_5(x)`).
  - Units: `±1` only (`|Aut| = 2`).
- **`8` generic prime-order curves (`h = 1`, `|D| >= 100`, `j notin {0, 1728, -3375, 8000, -32768, -884736}`, `14..24b`):**
  Bit-lengths `[14, 15, 16, 17, 18, 20, 22, 24]`, chosen with `t^2 - 4p ≡ 1 (mod 3)` so the 3-isogeny volcano has depth `0` (pure horizontal cycle). We explicitly walk the non-backtracking horizontal 3-isogeny crater `E = E_0 -> E_1 -> ... -> E_L ≅ E` via exact degree-3 Vélu formulas, compose `c_loop` on `P` and on an independent point `Q`, recover the exact eigenvalue `lambda_loop mod N` via BSGS, and verify `c_loop(Q) == [lambda_loop] Q`.

For every unit and non-unit endomorphism (`88` unit checks + `48` non-unit endomorphisms across `32` curves), we factor `N - 1` exactly and compute the exact multiplicative order `ord_N(lambda)` in `(Z / N Z)^*`, the index `c = (N - 1) / ord_N(lambda)`, and the ratio `ord_N(lambda) / sqrt(N)`.

### 2.2 Panel 2A Positive Control (`k*P` Known-Scalar Multiplication)
On all `12` `j = 0` and `j = 1728` curves at `16..24b` (`6` of `j = 0`, `6` of `j = 1728`), draw `4096` random scalars `k in [1, N-1]` per curve (`49,152` scalars total) and benchmark three Jacobian-coordinate algorithms with `100%` exact affine point parity:
1. `binary_da`: plain binary double-and-add (`dbl` + `madd`).
2. `wnaf_4`: `4`-NAF with precomputed `{P, 3P, 5P, 7P}`.
3. `glv2_shamir`: Half-GCD balanced decomposition `k ≡ k_1 + k_2 * lambda (mod N)` (`|k_1|, |k_2| = O(sqrt(N))`) followed by Solinas Joint Sparse Form (JSF) / Shamir simultaneous scalar multiplication on `(P', phi(P'))` with precomputed `{P'+Q', P'-Q'}`.

Count exact field multiplications/squarings (`M + S`), group operations (`dbl + add`), and wall-clock time (`ns/scalar`), verifying `100%` exact point equality across all three methods and exact `k_1 + k_2 * lambda ≡ k (mod N)` decomposition.

### 2.3 Panel 2B Cold ECDLP `revisit_when` Audit (`14..20b`)
Across bit-lengths `[14, 16, 18, 20]`:
- **GLV-capable curves (`8` curves: `1` `j = 0` + `1` `j = 1728` per bit-length, `6` random cold targets `Q = [x]P` per curve = `48` cold ECDLP instances):**
  Run `4` complete cold ECDLP solvers (all verifying `[x_rec] P == Q`):
  1. `ic_fresh_plain_sample`: `m = 2` IC with symmetric factor base `F` of size `B in {24, 36, 60, 96}` (smallest `x`-coordinates, unknown discrete logs), generating each candidate `R_t = [a_t] P + [b_t] Q` freshly via plain binary simultaneous double-and-add, plus exact mod-`N` Gaussian elimination.
  2. `ic_fresh_glv2_sample`: identical `m = 2` IC and identical candidate stream `(a_t, b_t)`, generating each candidate `R_t = [a_t] P + [b_t] Q` via optimal 4D GLV-2 Shamir `a_1 P + a_2 phi(P) + b_1 Q + b_2 phi(Q)` with precomputed 16-entry comb table `{0,1}^4`.
  3. `ic_incremental_1add`: identical `m = 2` IC factor base `F`, generating candidates incrementally via `R_{t+1} = R_t + step_k` (`1` mixed Jacobian addition per candidate!).
  4. `rho_w16_matched`: cycle-free `W = 16` adding-walk Pollard rho (`R_{t+1} = R_t + M_{h(R_t)}`, Brent/Floyd/hash collision detection on `x`-coordinate with negation map or full point) on the exact same `(P, Q)` target.
- **Generic `a = -3` neighbour-routed curves (`8` curves: `2` generic `h = 1` prime-order curves per bit-length, `6` cold targets per curve = `48` instances):**
  Construct an explicit degree-1 isomorphism or degree-3 Vélu isogeny `psi: E -> E_{-3}` onto an `a = -3` curve (`A' = p - 3`), verify `psi(P), psi(Q) in E_{-3}(F_p)`, and compare:
  1. `rho_w16_matched` on `E` (pure adding walk, `0%` doublings, Jacobian `madd` + affine `fmul` count).
  2. `rho_a_minus_3_neighbour` on `E_{-3}` (identical `W = 16` adding walk + transport cost `psi(P), psi(Q)`).
  3. `rho_mixed_dbl_orig` vs `rho_mixed_dbl_am3` (upper-bound stress test: `W = 16` walk with `25%` Jacobian doubling branches, comparing general `dbl-2007-bl` `4M + 6S` vs `a = -3` `dbl-2001-b` `3M + 5S`, `1M + 1S` saving per doubling).
  4. `ic_incremental_1add` on `E` (cross-check against matched `W = 16` rho on generic curves).

## 3. Controls & Invalidation Criteria

The run is declared **INVALID** if any of the following fail:
1. Any curve fails primality of `N`, Hasse bound, generator order check `[N]P = O`, or cofactor check.
2. Any Panel 1 unit or non-unit endomorphism fails live point verification `phi(P) == [lambda] P` and `phi(Q) == [lambda] Q`, or fails exact multiplicative-order certification (`lambda^ord ≡ 1 mod N` and `lambda^{ord/q} != 1 mod N` for all prime `q | ord`).
3. Any Panel 2A scalar multiplication (`49,152` scalars x `3` methods) fails exact point parity or GLV-2 decomposition identity `k_1 + k_2 * lambda ≡ k (mod N)`.
4. Any Panel 2B cold ECDLP solve (`432` solves across all arms) fails `[x_rec] P == Q`, or any `a = -3` curve fails `A' == p - 3`.
5. Lean 4 `lake build` fails, contains any `sorry`/`axiom`/`native_decide`, or proves `< 35` theorems.

## 4. Reporting & Reproducibility

- Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (immutable thereafter), `EXP-GLV-ORBIT-001.yaml` / `experiment.yaml`, and `docs/ACTIVE.md`.
- Commit 2 lands zero-dep Rust crate `native/` (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` 0 warnings, `cargo test --release < 3 s`) and zero-dep Lean 4 formalization `lean/GlvLoopOrbitRhoIc.lean` (`leanprover/lean4:v4.34.1`, `lake build < 5 s`).
- Commit 3 runs clean-tree `tools/benchrec.py` (`commit_dirty: false`, `< 45 s`), Otto certificate audit (`otto audit --reverify` exit `0`, `otto lint-prose`), generates `REPORT.md`, `REPORT.svg`, `REPORT.pdf` (`< 64 KiB` each), deletes `native/target/` and `lean/.lake/`, and passes `tools/prepush_research_gate.py --base 90d8b167a9`.
