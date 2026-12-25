# Protocol: Quotient-Dixon Resultants, Bezoutian Elimination, and Linearization-Excess Factor-Base Priors (`DIXON-BEZOUT-AND-LINEARIZATION-EXCESS-20261221`)

- **Study ID:** `DIXON-BEZOUT-AND-LINEARIZATION-EXCESS-20261221`
- **Branch:** `research/prime-dixon-bezout-linexcess-20261221`
- **Origins:** Unifies `LEAD-ICE-resultant-dixon-bezout` (`G33-002`) and `LEAD-ICE-linearization-excess-fb-prior` (`open_unexamined`).
- **Standing:** Public synthetic prime-order curves over `F_p` (`p in {101, 1009, 65537}`) `[pcc:unverified]`. Every empirical measurement, ratio, rank, count, and finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted (no coordinate-input ECDLP solver claim is made) `[pcc:unverified]`.

## 1. Scientific Questions

1. **Part A (`LEAD-ICE-resultant-dixon-bezout` / `G33-002`):** On prime-field Semaev `S_3` (`m = 3`) and `S_4` (`m = 4`) point-decomposition systems `(S_m(x_1, ..., x_{m-1}, x_T) = 0, L_V(x_i) = 0)`, does replacing Macaulay/F4 Gröbner elimination (`msolve 0.11.0 -v 2 -t 1`) with structured **quotient-Dixon resultant matrices** `D_{quot}` (`|V|^{m-1} x |V|^{m-1}` modulo `(L_V(x_i), L_V(alpha_i))`), **univariate/bivariate Bezoutian elimination** `B(h, L_V)`, or **Euclidean/Half-GCD polynomial join** `gcd(h(X) mod L_V(X), L_V(X))` beat both `msolve_f4` and `poly_gcd_join` in charged `F_p` operations, wall CPU time, or effective elimination rank outside the split-grid diagonal-congruence class `[pcc:unverified]`?
2. **Part B (`LEAD-ICE-linearization-excess-fb-prior`):** Binary-field PDP heuristics fitted closure degree `D = 2 + [e < -3.5] + [e < -8.5]` `[pcc:unverified]` in the quadratic linearization excess `e = N_{eq, 2} - N_{mon, 2} = -rank(Eval_2(V))` `[pcc:unverified]`. Across prime-order curves `E(F_p)` (`p in {1009, 65537}`), arities `m in {3, 4}`, and equal-size factor bases `|V| in {8, 12, 16}` (`64` structured and random candidate bases per cell `[pcc:unverified]`), does ranking factor bases by Boolean/bit-sliced and native `F_p` quadratic/cubic linearization excess `e(V)` (`top_e` vs `median_e` vs `random_control`) lower `msolve 0.11.0` F4 `D_wall` or max Gröbner-basis columns at equal relation yield (`hit_rate` across `2,000` random curve points `[pcc:unverified]`) and beat the `poly_gcd_join` / MITM charged-op floor `[pcc:unverified]`?

## 2. Pre-Derived Algebraic Structure (Before Measurement)

- **Split-grid Lagrange diagonal congruence (`C1–C3`):** For `k = m - 1` unknowns `x_1, ..., x_k` constrained by `L_V(x_j) = prod_{v in V} (x_j - v) = 0`, the `(k + 1) x (k + 1)` Cayley–Dixon divided-difference determinant of `(S_m(x_1..x_k, x_T), L_V(x_1), ..., L_V(x_k))` reduces modulo `(L_V(x_j), L_V(alpha_j))` to `S_m(x, x_T) * prod_{j=1}^k ((L_V(x_j) - L_V(alpha_j))/(x_j - alpha_j))`. Under the `|V|^k x |V|^k` Vandermonde evaluation matrix `P_V` and dual-scaled `P_R = P_V * diag(prod_j L_V'(v_j))^-1`, `P_V^T D_{quot} P_R = diag_{v in V^k}(S_m(v, x_T))` diagonalizes over `F_p` with `0` off-diagonal entries `[pcc:unverified]` and exact rank `|V|^{m-1} - |W(T)|` (`|V|^{m-1}` on UNSAT targets, zero rank compression) `[pcc:unverified]`.
- **Non-split and symmetric-tower `C4` ideals:**
  - `C4a` (`p = 65537, m = 3, |V| = 8` Sidon symmetric-sum `(e_1, e_2) = (x_1 + x_2, x_1 x_2)` coupled tower `(tilde{S}_3(e_1, e_2; x_T), f_1(e_1), e_2 - Phi(e_1))`): `S_2` quotient compression reduces quotient dimension from `|V|^2 = 64` to `C(|V| + 1, 2) = 36 < |V|^2` `[pcc:unverified]`, providing a non-Cartesian coupled tower with effective elimination rank `< |V|^{m-1}` `[pcc:unverified]`, yet dense `36 x 36` Dixon/Bezoutian elimination remains `O(d^3)` against `O(d)` polynomial GCD `[pcc:unverified]`.
  - `C4b` (`p = 65537, m = 3, |V| = 6` rational points embedded in degree-`10` non-split `L^{(ns)}(X) = L_V(X)(X^2 - c_1)(X^2 - c_2)` with non-squares `c_1, c_2`): `F_p[X]/(L^{(ns)}) ~= F_p^6 x F_{p^2}^2` is genuinely non-split over `F_p` (`100 x 100` `D_{quot}` has irreducible `F_{p^2}` blocks and cannot diagonalize over `F_p`), while rational Stetter–Mourrain pencil projection recovers the exact rational witnesses in `V^2` `[pcc:unverified]`.
- **Cartesian Nullstellensatz obstruction to native `F_p` `e(V)` (`Part B`):** For any subset `V subset F_p` with `|V| >= 8`, `I(V^{m-1}) subset F_p[x_1..x_{m-1}]` contains `0` nonzero polynomials of degree `< |V|` `[pcc:unverified]`; even when `V` has high Boolean (`GF(2)^b`) or lifted curve-jet/radix-`B` (`F_p^6`) quadratic excess `e(V)` or lacunary `L_V(X)`, native coordinate complete-intersection regularity depends on generator degrees `(2^{m-2}, |V|, ..., |V|)` rather than subset geometry `[pcc:unverified]`.

## 3. Experimental Design & Matched Arms

### Part A: Guarded `C1–C4` Matched-Input Benchmark (`16` Frozen Cohorts, `320` Systems)

- **Cohorts (`16` frozen draws, `2` independent seeded A/A draws `d0, d1` per regime cell `[pcc:unverified]`):**
  - `C1` (`2` cohorts): `p = 101`, `m = 3` (`S_3`), `|V| = 8` (`D_{quot}` `64 x 64`) `[pcc:unverified]`.
  - `C2` (`6` cohorts): `p = 1009`, `m = 3` (`S_3`), `|V| in {8, 12, 16}` (`2` draws each; `D_{quot}` `64^2`..`256 x 256`) `[pcc:unverified]`.
  - `C3` (`6` cohorts): `p = 65537`, `m = 4` (`S_4`), `|V| in {6, 8, 10}` (`2` draws each; `D_{quot}` `216 x 216`, `512 x 512`, `1000 x 1000`) `[pcc:unverified]`.
  - `C4` (`2` cohorts): `C4a-sym-tower` (`p = 65537, m = 3, |V| = 8`, coupled Sidon symmetric-sum `(e_1, e_2)` tower of quotient dim `36 < 64`) and `C4b-nonsplit-ideal` (`p = 65537, m = 3, |V| = 6` rational + `2` irreducible quadratics, deg `10`, quotient dim `100`) `[pcc:unverified]`.
- **Targets per cohort:** `10` planted SAT targets (`x_T = x(P_{i_1} + ... + P_{i_{m-1}})` with `P_{i_j} in V`) + `10` verified UNSAT curve points (`W(T) = empty`) = `20` targets per cohort (`320` systems, `1,280` solver runs) `[pcc:unverified]`.
- **Four matched exact arms:**
  1. `quotient_dixon`: exact multivariate Cayley–Dixon matrix `D_{quot}` over `F_p`, Gaussian elimination + Stetter–Mourrain multiplication-pencil witness extraction, charged `F_p` op count (`add + mul + inv`), CPU wall time, effective rank, and explicit Lagrange diagonal-congruence check `P_V^T D_{quot} P_R = diag(S_m(v, x_T))` `[pcc:unverified]`.
  2. `bezoutian_elim`: exact univariate Bezoutian matrix `B(h, L)` (`(L(X) h(Y) - h(X) L(Y))/(X - Y)`) across fixed `(m - 2)`-coordinate slices (or univariate tower substitution on `C4a`), Gaussian kernel + Vandermonde root extraction, and exact `F_p` op counting `[pcc:unverified]`.
  3. `poly_gcd_join`: exact Euclidean polynomial remainder + `gcd(h(X) mod L(X), L(X))` + Cantor–Zassenhaus/factor root extraction across symmetry-reduced `(m - 2)`-coordinate slices with exact `F_p` op counting `[pcc:unverified]`.
  4. `msolve_f4`: pinned release `~/.local/bin/msolve -v 2 -t 1` (`0.11.0`) single-threaded F4 Gröbner/RUR solver, recording wall time, child peak RSS (`getrusage` / `/usr/bin/time` KiB), first-GB max matrix columns, `D_wall` (max first-GB F4 step degree), and exact parsed witness set `[pcc:unverified]`.

### Part B: Linearization Excess `e(V)` Factor-Base Design Prior (`12` Cells, `768` Candidate Bases)

- **Grid:** `p in {1009, 65537}` x `m in {3, 4}` x `|V| in {8, 12, 16}` (`12` cells) `[pcc:unverified]`.
- **Candidate pool per cell (`64` equal-size valid curve subsets `V subset x(E(F_p))` `[pcc:unverified]`):** `16` binary-affine/quadratic-Boolean subspace slices, `12` multiplicative-coset intersections `g H cap x(E(F_p))`, `12` small-stride/radix-`B` affine progressions, `12` quadratic-image/curve-conic slices, and `12` uniform random subsets `[pcc:unverified]`.
- **Exact `e(V)` scorers:**
  - Boolean bit-sliced (`GF(2)^b`, `b = ceil(log_2 p)`): `e_2^{(Bool)}(V) = -rank_{GF(2)}(Eval_2^{(Bool)}(V))`, excess `Delta e_2^{(Bool)}(V) = |V| - rank_{GF(2)}(Eval_2^{(Bool)}(V))`, and cubic `e_3^{(Bool)}(V)` `[pcc:unverified]`.
  - Native `F_p`: Cartesian `F_p[x_1..x_{m-1}]` excess `Delta e_2^{(F_p\text{-cart})}(V)` and lifted curve-jet/radix-`B` excess `e_2^{(F_p\text{-lift})}(V) = -rank_{F_p}(Eval_2^{(F_p\text{-lift})}(V))` (`Phi(v) = (v, y_v, x(2 P_v), d_0, d_1, d_2) in F_p^6`, `B = ceil(p^{1/3})`) `[pcc:unverified]`.
- **Strata & Measurements per cell:** Rank structured bases by composite excess `Delta e_{comp}(V) = Delta e_2^{(Bool)}(V) + Delta e_2^{(F_p\text{-lift})}(V)` (ties broken by `Delta e_3^{(Bool)}` and `L_V` sparsity) into `top_e` (`3` bases), `median_e` (`3` bases), and `random_control` (`3` uniform random bases) `[pcc:unverified]`. Measure:
  1. `msolve 0.11.0 -v 2 -t 1` `D_wall` and first-GB max columns on `20` targets (`10` SAT + `10` UNSAT) per ranked base (`2,160` F4 solves across `108` bases) `[pcc:unverified]`,
  2. Exact relation yield (`hit_rate` across `2,000` random curve points) `[pcc:unverified]`,
  3. Charged `F_p` ops per yielded relation (`msolve` estimated F4 dense/sparse linear-algebra floor vs exact `poly_gcd_join` and hash-MITM `|V|^{ceil((m-1)/2)}` floor) `[pcc:unverified]`.

## 4. Controls & Formal Obligations

- **Exact parity gate:** `100%` witness-set parity (`0` mismatches across all `4` arms on all `320` `C1–C4` target systems) `[pcc:unverified]`.
- **Planted low-degree structured-variety positive control:** Non-Cartesian quadratic variety `W_{pos} subset F_p^{m-1}` verifying that genuine native-variable quadratic excess `Delta e_2^{(F_p)} >= 2` is detected and strictly lowers `msolve` `D_wall` and max GB columns relative to a degree-`|V|` grid `[pcc:unverified]`.
- **A/A replicate control:** Paired draws `d0` vs `d1` across `C1–C3` verifying zero `D_wall` / rank drift and bounded timing/op stability `[pcc:unverified]`.
- **Core Lean 4 formalization (`lean/DixonBezoutCongruence.lean`):** Zero-dependency Lean `4.34.1` (`0 sorry`, standard axioms only) proving: (a) explicit degree-`2` and degree-`3` univariate Bezoutian divided-difference identity `(f(x)g(y) - f(y)g(x)) = (x - y) B_{f,g}(x, y)` and common-root Vandermonde kernel annihilation `f(r) = 0 /\ g(r) = 0 => B_{f,g} * v(r) = 0` (`B_{f,g}(r, y) = 0`), and (b) split-grid orthogonal-idempotent diagonal congruence of quotient-Dixon bilinear forms with zero rank compression below `|V|^{m-1}` on non-vanishing grids `[pcc:unverified]`.

## 5. Pre-Registered Falsifier

The falsifier fires (reopening `LEAD-ICE-resultant-dixon-bezout` or `LEAD-ICE-linearization-excess-fb-prior`) if and only if, with all parity and positive/A/A controls passing:
- Either `quotient_dixon` or `bezoutian_elim` beats **both** `msolve_f4` AND `poly_gcd_join` in charged `F_p` operations or CPU wall time on any `C1–C4` cohort with `< |V|^{m-1}` effective elimination rank (`C4a`), **OR**
- `top_e` linearization-excess factor bases strictly lower `msolve` `D_wall` at equal relation yield (`>= 0.95x` `random_control` hit rate) **AND** beat the `poly_gcd_join` / MITM charged-op floor per relation on prime-field `m in {3, 4}` `[pcc:unverified]`.
