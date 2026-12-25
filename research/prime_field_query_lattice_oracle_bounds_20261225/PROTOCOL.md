# Protocol: QUERY-LATTICE-ORACLE-BOUNDS-20261225

Date: 2026-12-25
Branch: `research/prime-query-lattice-oracle-bounds-20261225`
Directory: `research/prime_field_query_lattice_oracle_bounds_20261225/`
Atlas Leads:
- `LEAD-EXO-coordinate-revealing-oracles`
- `LEAD-EXO-low-degree-query-lower-bound`
- `LEAD-EXO-lattice-query-lower-bound` (`SA-13c`)
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.

## 1. Scientific Question

Three interconnected exotic-oracle leads in the prime-field ECDLP lead atlas probe whether giving an algorithm access to point coordinates, low-degree polynomial zero-tests on coordinates, or coordinate-built lattice-reduction oracles (LLL/BKZ) can beat the generic `Omega(sqrt(N))` Pollard-rho barrier on ordinary prime-order elliptic curves `E(F_p)`:

1. **Coordinate-revealing oracles (`LEAD-EXO-coordinate-revealing-oracles`):** Pure information-theoretic Generic Group Model (GGM) arguments fail vacuously once coordinates are exposed because two `x`-coordinate queries `(x(P), x(Q))` already determine `k mod N` up to sign `±k`, and adding `y(Q)` or `x(P + Q)` pins `k` uniquely (`O(1)` queries). Yet computing `k` from those `2–3` revealed coordinates still requires `Omega(sqrt(N))` local computational work.
2. **Description-length-charged degree-`D` algebraic queries (`LEAD-EXO-low-degree-query-lower-bound`):** In a query model where each query submits a degree-`D` polynomial predicate `P(x_1, ..., x_t) == 0 (mod p)` and is charged description length `D` (plus evaluation cost `>= D`), Bézout / univariate root bounds cap each degree-`D` query at `<= D` covered equations. Direct zero-tests have hit rate `<= D / N` (`Q * D >= Omega(N)`), while collision-aided tests across `Q` queries cover at most `Q^2 * D` pairs (`Q >= Omega(sqrt(N / D))`), forcing total description-length-charged work `Q * D >= Omega(sqrt(N * D)) >= Omega(sqrt(N))` for every `D >= 1`.
3. **Lattice-query model level-`2` (`SA-13c`, `Omega(p^{13/15})`) and higher-arity `m >= 3` barrier (`LEAD-EXO-lattice-query-lower-bound`):** When a solver submits coordinate-built Semaev/Coppersmith or congruence-lift lattices for arity `m in {2, 3, 4}` to an LLL / BKZ-4 oracle with factor-base bound `B = p^beta`, once factor-base decomposition success `(B / p)^m` (or `C(B, m) / p ~ p^{m beta - 1}`) is charged alongside the lattice-oracle submission cost (`SA-13c`), level-`2` (`m = 2`) work scales at `Omega(p^{13/15})` (`0.8667`) and higher-arity `m >= 3` scales at `>= Omega(p^{3/5})` (`0.6000` at `m = 3`; `>= p^{m/(2m-1)} > p^{1/2}` universally), strictly above matched `W = 16` `cyclefree_pollard_rho` (`p^{0.5000}`).

## 2. Three-Panel Experimental & Formal Design

### 2.1 Panel 1 — Coordinate-Oracle Separation & Description-Length-Charged Degree-`D` Query Game

- **Panel 1A — Coordinate-Oracle Uniqueness vs Computational Cost (`12b..18b` exhaustive + `12b..20b` rho):**
  - Deterministically generate `12` distinct ordinary prime-order Short Weierstrass curves `E(F_p): y^2 = x^3 + ax + b` per bit-size rung `b in {12, 14, 16, 18}` (**`48` curves `>= 40`**), each verified for prime `p`, prime group order `N = #E(F_p)`, ordinary (`j != 0, 1728`, `t = p + 1 - N != 0`), generator `P` of exact order `N`, and uniformly sampled secret `k in [2, N - 2]` (`Q = [k]P`).
  - For every curve (`48 / 48`), exhaustively scan all `k' in [1, N - 1]` to measure exact preimage counts:
    1. `2` `x`-coordinate queries `(x(P), x(Q))`: count `|{k' in [1, N-1] : x([k']P) == x(Q)}|` (expected exact `2`, i.e., `{k, N - k}`, `0` non-sign collisions across `48 / 48` curves).
    2. Adding `1` `y`-coordinate query `(x(P), x(Q), y(Q))`: count `|{k' in [1, N-1] : [k']P == Q}|` (expected exact `1`, `100%` unique `k`).
    3. Adding `1` `x(P + Q)` query `(x(P), x(Q), x(P + Q))`: count `|{k' in [1, N-1] : x([k']P) == x(Q) && x([k'+1]P) == x(P+Q)}|` (expected exact `1`, `100%` unique `k`).
  - Run a matched `W = 16` batched cycle-free Pollard rho solver (`cyclefree_pollard_rho`) from the exact same revealed coordinates across all `48` curves (`12b..18b`) plus `12` curves at `20b` (`60` verified `[k]P == Q` solves total), recording exact group ops, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`, and the OLS log-log scaling slope of local work vs `N` alongside the constant `2–3` oracle query count.

- **Panel 1B — Description-Length-Charged Degree-`D` Algebraic Query Game (`D in {1, 2, 4, 8, 16, 32}`, `14b..20b`):**
  - Across `4` rungs `b in {14, 16, 18, 20}`, `6` degrees `D in {1, 2, 4, 8, 16, 32}`, and `16` ordinary prime-order instances per `(b, D)` cell (`384` cells per arm):
    1. **Planted Algebraic-Relation Positive Control (`384` runs):** Construct an exact degree-`D` monic polynomial `f_planted(x) in F_p[x]` having `x(Q)` as one of its `D` roots; evaluate via Horner's rule (`D` field multiplications, description length `D`) and verify `100%` hit in `1` query (`Q = 1`, `W_DL = D`).
    2. **Blind Prime-Order Direct Zero-Test Arm (`384` runs × `256` random degree-`D` polynomials = `98,304` polynomial queries):** Submit random nonzero monic degree-`D` polynomials `f_j(x) in F_p[x]` against `x(Q)` and measure empirical hit rate `p_hit(D, N)` vs the Bézout bound `D / p` (`<= 2D / N`), plus implied direct charged work `Q * D >= Omega(N)`.
    3. **Blind Prime-Order Collision-Aided Degree-`D` Solver (`384` verified `[k]P == Q` solves):** Each query `i` samples a linear combination `X_i = [u_i]P + [v_i]Q`, inserts `x(X_i)` into the query history, and checks `D` distinct algebraic collision branches `{X_i + [c]P : c = 1..D}` (modeling the maximum Bézout-allowed `D` collision equations per pair `(i, j)` of queried elements, charging description length `D` per query). Record exact query count `Q` (scaling `~sqrt(N / D)`), description-length-charged work `W_DL = Q * D` (scaling `~sqrt(N * D) >= sqrt(N)`), and verify `[k_rec]P == Q` on `100%` of runs.

### 2.2 Panel 2 — Lattice-Query Model Level-`2` (`SA-13c`) & `m >= 3` Barrier (`14b..22b`)

- **Zero-Dependency Rust LLL + BKZ-4 Lattice-Reduction Oracle:**
  - Exact `i128` basis arithmetic with `f64` Gram–Schmidt orthogonalization, LLL (`delta = 0.99`, bounded swap cap `20_000`) followed by BKZ-4 (`beta = 4`, bounded Schnorr–Euchner / integer-box 4D enumeration cap `16_384` nodes, `8` tours).
- **Planted Coppersmith Small-Root Positive Control (`14b..22b`, `32` instances/rung = `160` controls):**
  - On `b`-bit primes `p` (`b in {14, 16, 18, 20, 22}`), plant a secret root `x_0 in [1, floor(p^{0.20})]` of a monic degree-`2` congruence `f(x) ≡ 0 (mod p)`. Construct the standard `dim = 5` level-`2` (modulus `p^2`) Howgrave-Graham shift lattice `{p^2, p^2 x, p f(x), p x f(x), f(x)^2}` scaled by `X = floor(p^{0.22})`, run LLL + BKZ-4, extract exact integer roots of the shortest reduced polynomial `h(x)` over `Z`, and verify `100%` (`160 / 160`) exact recovery of `x_0`.
- **Blind Prime-Order `E(F_p)` Coordinate-Built Lattices (`m in {2, 3, 4}`, `14b..22b`, `32` instances/rung, `beta in {1/5, 1/4, 1/3, 2/5}` = `1,920` LLL+BKZ-4 reductions):**
  - For each rung `b in {14, 16, 18, 20, 22}` (`32` ordinary prime-order instances per rung), arity `m in {2, 3, 4}`, and factor-base exponent `beta in {0.20, 0.25, 0.3333, 0.40}` (`B = max(2, floor(p^beta))`):
    - **`m = 2` (Level-`2` `SA-13c` Semaev `S_3` Congruence-Lift Lattice, `dim = 6`):** Build the weighted coordinate lattice for `S_3(s, t; x_R) ≡ 0 (mod p)` (exact symmetric Semaev summation polynomial in `s = x_1 + x_2`, `t = x_1 x_2`) lifted to level `2` (`mod p^2`) on `(1, s, t, s^2, st, t^2)` scaled by `(1, B, B^2, B^2, B^3, B^4)`.
    - **`m = 3, 4` (`m`-Tuple Coordinate Congruence-Lift Lattices, `dim = m + 2`):** Build the weighted `m`-tuple congruence-lift coordinate lattice on `(1, x_1, ..., x_m, x_R)` scaled by `B = floor(p^beta)` enforcing coordinate-built modular relations modulo `p` and `p^2`.
    - Run LLL + BKZ-4 on every lattice (`1,920` runs) and record:
      1. Exact root-determinant `det(L)^{1/d}` and reduced shortest vector norm `||b_1||` (Minkowski ratio `gamma_1 = ||b_1|| / det(L)^{1/d}`), verifying `0%` non-trivial short-vector excess over Minkowski's `det(L)^{1/d}` floor (unlike the planted Coppersmith positive control).
      2. Exact empirical short-vector factor-base hit probability `p_hit(m, B)` and theoretical `(B / p)^m` / `C(B, m) / p` factor-base success probability.
      3. `SA-13c`-charged total lattice-query work `W_lat(m, beta, p)` combining oracle submission cost with factor-base success probability and relation-collection count `B`, comparing the fitted log-log scaling exponents against `SA-13c` level-`2` `13/15 = 0.8667` (`m = 2`), `3/5 = 0.6000` (`m = 3`), `>= 0.5714` (`m = 4`), and the matched `W = 16` `cyclefree_pollard_rho` baseline (`160` verified solves across `14b..22b`, scaling `~0.5000`).

### 2.3 Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/QueryLatticeOracleBounds.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 26` theorems, `0 sorry`, standard axioms only) formally proving:
1. **Coordinate-Oracle Uniqueness vs Sign Symmetry (`LEAD-EXO-coordinate-revealing-oracles`):** `x([k]P) = x([k']P)` on an odd prime-order subgroup forces `k' = k` or `k' = N - k` (`<= 2` preimages), while adding `y(Q)` or `x(P + Q)` forces unique `k` (`1` preimage), formally establishing the `O(1)`-query vs `Omega(sqrt(N))`-work separation.
2. **Description-Length-Charged Degree-`D` Query Lower Bound (`LEAD-EXO-low-degree-query-lower-bound`):** Under Bézout's `<= D` root/equation cap and `>= D` description-length charge, direct tests require `Q * D >= N` and collision-aided tests require `Q^2 * D >= N`, hence `(Q * D)^2 >= N * D >= N` for all `D >= 1` (monotonically worsening with `D`).
3. **Lattice-Query `SA-13c` Exponent Floor & `m >= 3` Barrier (`LEAD-EXO-lattice-query-lower-bound`):** Exact rational/cleared-denominator proofs of `13/15 > 1/2` (`26 > 15`), `7/9 > 1/2`, `3/4 > 1/2`, `SA-13c` weight sum `4+4+0+4+2+1 = 15`, `m = 3` reach `beta <= 1/5 => 1 - 2*beta >= 3/5 > 1/2`, general `m >= 2` reach `beta <= 1/(2m-1) => beta + (1 - m*beta) >= m/(2m-1) > 1/2`, Coppersmith threshold `beta <= 1/6`, and the unconditional minimax bound `max(1 - (m - 1)*beta, m*beta) >= m/(2m - 1) > 1/2` for ALL `m >= 2` and ALL `beta >= 0`.

## 3. Pre-registered Numeric Falsifier (`FALSIFIER-EXOTIC-QUERY-LATTICE-WIN`)

The obstruction claim across the three leads is **falsified** (`falsifier_triggered = true`) if **any** of the following holds:
1. **Panel 1A failure:** Any of the `48` prime-order curves shows `!= 2` preimages for `(x(P), x(Q))`, or `!= 1` preimage for `(x(P), x(Q), y(Q))` or `(x(P), x(Q), x(P+Q))`, or `cyclefree_pollard_rho` fails `[k]P == Q` or exhibits scaling slope `< 0.42`.
2. **Panel 1B failure:** The planted degree-`D` control fails `< 100%` 1-query hit rate, OR blind collision-aided description-length-charged work `Q * D` beats `D = 1` by `> 10%` (`W_DL(D) < 0.90 * W_DL(1)`) at any `D >= 2` across `>= 2` rungs, OR blind direct zero-test empirical hit rate exceeds `4 * D / p + 0.01`.
3. **Panel 2 failure:** The planted Coppersmith control (`|x_0| < p^{0.20}`) fails `< 100%` recovery, OR blind prime-order `E(F_p)` coordinate lattices exhibit `> 0%` non-trivial short-vector excess yielding `SA-13c`-charged scaling slope `<= 0.50` (beating `cyclefree_pollard_rho`) for any `m in {2, 3, 4}`.
4. **Panel 3 failure:** `lean/QueryLatticeOracleBounds.lean` has `< 26` theorems, any `sorry`, or any non-standard axiom.
