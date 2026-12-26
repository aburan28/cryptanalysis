# Protocol: FQ2-FQ3-DESCENT-VS-RHO-20261222

- **Experiment ID:** `FQ2-FQ3-DESCENT-VS-RHO-20261222`
- **Branch:** `research/prime-fq2-fq3-descent-rho-20261222`
- **Follow-up to:** PR `#3230` (`GLUING-LEVEL3-AND-KUHN-EXTENSION`)
- **Status:** Frozen prior to any Rust/Lean implementation or measurement.

## 1. Scientific Question

Does either:
1. **Arm 1 (`F_{q^2}` `(2,2)` Weil-restricted `S_3` descent):** Weil restriction of the Semaev `S_3` equation to `F_q` (eliminating `e_1^2` to a degree-4 univariate polynomial over `F_q`, zero `F_q` scan) with streaming `2`-core / union-find `col_G`-pivot stopping, or
2. **Arm 2 (`F_{q^3}` fast `Phi_2`/2-torsion-routed Ciani `(2,2,2)` descent):** exact `O(log q)` 2-division polynomial root finding (`x^3 + a x + b = 0` over `F_{q^3}`) followed by Vélu's 2-isogeny `E -> E_Ciani` and `F_q`-factor-base descent with `2`-core `col_G`-pivot extraction,

beat **cycle-free distinguished-point Pollard rho** (`stateless 1-step doubling escape`) in **total cold base-field `F_q` multiplications (`FPM`)** AND achieve an OLS scaling exponent `log_2(FPM)` vs `log_2(r)` whose **upper 95% confidence interval is strictly below `0.50`**?

## 2. Experimental Design

### Arm 1: `F_{q^2}` Lattice
- Base primes: `q in {31, 61, 101, 151, 251, 331}`.
- Extension field: `F_{q^2} = F_q[t] / (t^2 - delta)` with smallest non-square `delta in F_q`.
- Curve selection: deterministic non-subfield elliptic curves `E: y^2 = x^3 + A x + B` over `F_{q^2}` (`A` or `B` has nonzero `t`-component) with a large prime-order subgroup of order `r` (largest prime factor of `#E(F_{q^2})`, selected deterministically from `SEEDS.json`).
- Methods compared on the **exact same** `(E, G, Q, r)` challenge instance:
  1. `weil_descent_fq2`: `F_q` factor base `F = { x(P) in F_q }`, Weil-restricted `S_3(e_1, e_2; x_3) = 0` solved via exact `O(log q)` univariate degree-4 root finding over `F_q`, streaming `2`-core signed-graph `col_G`-pivot extraction over `Z/rZ`.
  2. `native_s3_fq2`: Same factor base, native `S_3` scan over `x_1 in F_q` solving the quadratic for `x_2`, streaming `2`-core `col_G`-pivot extraction.
  3. `cyclefree_pollard_rho`: Distinguished-point Pollard rho on `E(F_{q^2})` with `M = 16` pseudo-random walk branches and stateless 1-step doubling escape on identity/degenerate steps, affine/projective ops counted in exact base-field `F_q` multiplications (`FPM`).
- Blindness: `x_secret` is hidden from all solvers; success requires exact `[x_recovered]G == Q`.

### Arm 2: `F_{q^3}` Lattice
- Base primes: `q in {11, 17, 23, 31, 41, 47}`.
- Extension field: `F_{q^3} = F_q[z] / (z^3 - c_1 z - c_0)` with deterministic irreducible cubic over `F_q`.
- Curve selection: deterministic non-subfield elliptic curves `E: y^2 = x^3 + a x + b` over `F_{q^3}` that possess an `F_{q^3}`-rational 2-torsion point `T = (x_0, 0)` (so a Vélu 2-isogeny `E -> E_Ciani` exists), with a large prime-order subgroup of order `r`.
- Methods compared on the **exact same** `(E, G, Q, r)` challenge instance:
  1. `ciani_fast_route_fq3`: Exact `O(log q)` 2-division polynomial root finding (`gcd(x^3 + a x + b, x^{q^3} - x)`) to locate `T = (x_0, 0)`, Vélu 2-isogeny `phi: E -> E_Ciani` mapping `(G, Q) -> (G', Q')`, followed by `F_q`-factor-base descent on `E_Ciani` using `S_3` Weil-restriction / pair elimination and `2`-core `col_G`-pivot extraction over `Z/rZ`. **All** routing `FPM` (root finding + Vélu) are included in cold total `FPM`.
  2. `native_s3_fq3`: Same `F_q`-factor-base descent without the Vélu routing optimization (direct `S_3` scan over `E`), with `2`-core `col_G`-pivot extraction.
  3. `cyclefree_pollard_rho`: Distinguished-point Pollard rho on `E(F_{q^3})` with `M = 16` branches and stateless 1-step doubling escape.

## 3. Controls & Verification Gates
- **Exact recovery gate:** 100% of measured solves must recover `x_recovered == x_secret (mod r)` and satisfy `[x_recovered]G == Q`.
- **A/A replicate control:** Re-run identical `(curve, seed)` cells across two replicate slots; deterministic solvers must match exact `FPM` and recovered scalar bit-for-bit.
- **Planted positive control:** Known small-`x_secret` (`x_secret = 7`) and planted-relation sanity tests verifying the 2-core pivot extractor and Vélu 2-isogeny homomorphism `phi(P + Q) == phi(P) + phi(Q)` and `phi(T) == O`.
- **Routing cost audit:** Report Arm 2 routing `FPM` separately from solve `FPM` to confirm `< 200` `FPM` for the `O(log q)` 2-torsion root finder vs PR `#3230`'s `O(q^3)` scan (`~13.7M` at `q = 31`).

## 4. Accounting Rules
- Every `F_q` multiplication is counted once (`FPM`), including inside `F_{q^2}` (Karatsuba/schoolbook: 4 `F_q` muls per `F_{q^2}` mul, 2 per square) and `F_{q^3}` (schoolbook: 9 `F_q` muls per `F_{q^3}` mul, or 6 for squaring; same exact field implementation shared by all methods within each arm).
- Field inversions are counted explicitly as the `F_q` multiplications performed by Fermat/Euclid inversion (measured dynamically, not assumed constant).
- **OLS slope estimation:** Fit `log_2(total_cold_FPM) = alpha + beta * log_2(r)` with 95% t-interval CI for `beta` across the 6 primes per arm.

## 5. Pre-registered Falsifier
- **Falsifier F1:** Neither `weil_descent_fq2` nor `ciani_fast_route_fq3` achieves both:
  1. strictly lower total cold `FPM` than `cyclefree_pollard_rho` on the largest measured primes, AND
  2. an OLS scaling exponent `beta` upper 95% CI strictly `< 0.50`.
- Note on theory: `F_{q^2}` Weil descent is `O(q) = O(r^{1/2})` (`beta ~ 0.50`), and balanced `F_{q^3}` Diem descent is `O(q^{4/3}) = O(r^{4/9})` (`4/9 = 0.444... < 0.50`), so empirical exponents at small `q` (`r <= 17` bits) may reflect `log q` factors, finite-size overhead, and linear algebra costs.

## 6. Lean 4 Formalization Scope
Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib):
1. Exact rational exponent comparison proving `4/9 < 1/2` (`8 < 9` in common denominator `18`), so `F_{q^3}` Diem exponent beats `F_{q^2}` / Pollard rho exponent asymptotically.
2. Exact commutative-ring / algebraic identity for the 2-torsion kernel (`x_0^3 + a x_0 + b = 0` implies `y = 0` lies on the curve and `2 * (x_0, 0) = O`) and the Vélu 2-isogeny codomain curve identity (`A' = a - 5 t`, `B' = b - 7 x_0 t`, `t = 3 x_0^2 + a`, `V^2 = U^3 + A' U + B'`).
