# Protocol: Explicit Non-Galois Degree-3 Genus-2 Cover `pi: C -> E` (`NON-GALOIS-DEG3-COVER-20261220`)

- **Study ID:** `NON-GALOIS-DEG3-COVER-20261220`
- **Branch:** `research/prime-deg3-genus2-cover-20261220`
- **Origin:** Explicit open item in `research/prime_ecdlp_random_math_ideas_20261218/twist-covers/SOURCE_REVIEW.md` §3 and §5.3 ("Non-Galois degree-3 genus-2 covers" and "Covers used to change polynomial-system structure or decomposition solving").
- **Standing:** Public synthetic toy prime fields only (`p in {131, 257, 509, 1009}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

`twist-covers/SOURCE_REVIEW.md` §3 leaves two concrete questions open for prime-field ECDLP covers:

1. **Part 1 (Relation-harvest yield & Prym tax):** For an explicit **strictly non-Galois** degree-3 genus-2 cover `pi: C -> E` of a `(3, 3)`-split Jacobian `J(C) ~ E x E'` over `F_p`, does pushing forward principal-divisor relations from `C` via `pi_*` reduce charged field operations per independent `E(F_p)` relation compared to direct `E(F_p)` forcing and matched `(2, 2)` bielliptic covers, or does the Prym kernel `E' = ker(pi_*)^0` impose a `>= 10x` suppression tax for `p >= 257`?
2. **Part 2 (Polynomial-system structure via `msolve` 0.11.0):** Does pulling back an `m = 2` Semaev decomposition system for a factor base `V subset E(F_p)` (`|V| in {4, 8, 16}`) along `pi: C -> E` lower `msolve` first-GB solving degree `D_max` or max F4 matrix columns relative to direct `E`?

## 2. Explicit mathematical construction (Kuhn non-Galois degree-3 genus-2 cover)

For any prime `p >= 5` and parameters `(w, s) in F_p^* x F_p`:

- **Target elliptic curve `E_{w, s}`:**
  `E_{w, s}: V^2 = g(U) := (U - s)(U^2 + (2w + 4) U + w(4w^2 - 11w + 16))`
- **Genus-2 hyperelliptic cover `C_{w, s}`:**
  `C_{w, s}: y^2 = f_5(x) := w (w x^2 + (4 - 2w) x + w)(w x^3 - s x^2 + w(4 - w) x + w^2)`
- **Degree-3 rational morphism `pi: C_{w, s} -> E_{w, s}`:**
  - For `x != 0`: `U(x) = w (x^3 + (4 - w) x + w) / x^2`, `V(x, y) = y (x^2 + 2x + w) / x^3`.
  - Above `O_E`: `pi(inf_C) = pi(0, w^2) = pi(0, -w^2) = O_E` (three unramified rational points).
  - **Ramification:** `U'(x) = w (x - 2)(x^2 + 2x + w) / x^3`. The quadratic factor maps to the 2-torsion points of `E` (unramified on `C -> E` by Abhyankar's lemma), leaving exactly the two points `(2, +-y_2)` as ramification points (`deg(R_pi) = 2`, satisfying Riemann–Hurwitz `2*2 - 2 = 3*(2*1 - 2) + 2`).
  - **Strictly non-Galois:** The cubic `w x^3 - U x^2 + w(4 - w) x + w^2 = 0` has discriminant `4 w^2 U^3 + O(U^2)` of odd degree 3 in `U`, never a square in `F_p(U)`. Thus `Gal(F_p(C)/F_p(E)) = S_3` and `Aut(C/E) = {id}`.
  - **`(3, 3)`-split Jacobian certification:** For every selected curve `(p, w, s)`, we verify `#C(F_p)`, `#C(F_{p^2})`, and `#E(F_p)` directly and check the exact Weil polynomial splitting `a_2(C) == 2p + a_E * a_{E'}` where `a_E = p + 1 - #E(F_p)` and `a_{E'} = #E(F_p) - #C(F_p)`, confirming `#J(C)(F_p) = #E(F_p) * #E'(F_p)`.

## 3. Part 1 protocol: Relation-harvest yield & Prym tax

- **Primes:** `p in {131, 257, 509, 1009}`.
- **Curve admissibility:** For each `p`, select deterministically from `SEEDS.json` the first `(w, s)` such that `E_{w, s}` is smooth ordinary with `#E(F_p) = 2 * ell` (`ell` odd prime, `gcd(3, ell) = 1`), `C_{w, s}` is smooth of genus 2 (`disc(f_5) != 0`), `#E'(F_p) >= p/2`, and `f_5` admits no extra Möbius involution fixing its Weierstrass set.
- **Factor base:** `F_E subset E(F_p)` of size `B in {16, 20, 28, 40}` for `p in {131, 257, 509, 1009}` (non-identity, non-2-torsion points closed under `+-`), and its rational preimage `F_C = pi^{-1}(F_E) subset C(F_p)`.
- **Trial budget:** `T = 20000` trials per seed across 2 independent seeds per prime (plus disjoint A/A seed check).
- **Three matched arms:**
  1. **Arm E (`direct-E`):** Sample 4 points `P_1..P_4 in F_E`, compute `P_5 = -(P_1 + P_2 + P_3 + P_4)` on `E(F_p)`, accept if `P_5 in F_E` (weight-5 relation).
  2. **Arm C (`deg3-cover`):** Sample 3 points `Q_1, Q_2, Q_3 in F_C` with distinct `x`-coordinates, interpolate the unique quadratic `q(x) = c_2 x^2 + c_1 x + c_0`, divide `f_5(x) - q(x)^2` by `(x - x_1)(x - x_2)(x - x_3)` to obtain the residual quadratic `r(x)`, test if `r(x)` splits into two `F_p`-roots `x_4, x_5` with `pi(Q_4), pi(Q_5) in F_E`, and push forward `sum_{i=1}^5 pi(Q_i) = O_E` (weight-5 relation).
  3. **Arm B (`bielliptic-22`):** Matched `(2, 2)` bielliptic genus-2 cover `C_2: y^2 = f_3(x^2)` (`pi_2(x, y) = (x^2, y)`) over the same prime `p` and matched factor-base size `B` — sample 4 points on `C_2` with distinct `x`-coordinates, interpolate the unique cubic `q_3(x)` through them, divide `f_3(x^2) - q_3(x)^2` to get the residual quadratic `r(x)` (same genus-2 Prym codimension 1), test if `r(x)` splits in `pi_2^{-1}(F_E)`, and push forward via `pi_{2*}`.
- **Cost accounting:** Count every `F_p` multiplication (`mul`), squaring (`sqr`), inversion (`inv`), and addition (`add`) across ALL trials (including failed trials, interpolation, polynomial division, square roots, `pi` evaluation, and verification). Report exact `mul_equiv = mul + sqr + 10 * inv` per independent relation (linear independence checked by exact Gaussian elimination mod `ell`) `[pcc:unverified]`.

## 4. Part 2 protocol: `msolve` 0.11.0 polynomial-system comparison

- **Tool:** `/home/adamburan/.local/bin/msolve` (version 0.11.0), invoked with `-g 2 -v 2` (DRL Gröbner basis, single-threaded, exact F4 matrix dimensions logged).
- **Grid:** `p in {131, 257}`, factor-base sizes `|V| in {4, 8, 16}` (`V subset E(F_p)` chosen from points with rational `pi`-preimages, 2 independent targets `R` per cell).
- **Systems compared on identical `(E, V, R)`:**
  1. **Direct `E` (`direct-E`):** Semaev `m = 2` system `S_3(X_1, X_2, X_R) = 0`, `V_E(X_1) = 0`, `V_E(X_2) = 0` in `(X_1, X_2)` over `F_p`.
  2. **Pulled-back coupled rational-preimage (`deg3-coupled-rat`):** Variables `(x_1, x_2, X_1, X_2)` with `S_3(X_1, X_2, X_R) = 0`, `w(x_i^3 + (4-w) x_i + w) - X_i x_i^2 = 0` (`i = 1, 2`), and `V_C^{rat}(x_i) = 0` (`i = 1, 2`, degree `|pi^{-1}(V)(F_p)|`).
  3. **Pulled-back direct rational-preimage (`deg3-direct-rat`):** Eliminated `(x_1, x_2)` system `x_1^4 x_2^4 S_3(U(x_1), U(x_2), X_R) = 0`, `V_C^{rat}(x_1) = 0`, `V_C^{rat}(x_2) = 0`.
  4. **Pulled-back coupled algebraic (`deg3-coupled-alg`):** Full algebraic pullback `V_C^{alg}(x_i) = x_i^{2|V|} V_E(U(x_i)) = 0` (degree `3|V|`) with `S_3(X_1, X_2, X_R) = 0` and `U_num(x_i) - X_i x_i^2 = 0`.
- **Metrics:** First-GB max solving degree `D_max`, max F4 matrix columns `max_cols`, max F4 matrix rows `max_rows`, and total `#rows reduced`.

## 5. Controls & formal verification

1. **Exhaustive morphism check:** Verify `pi(P) in E(F_p)` for EVERY point `P in C(F_p)` at all four primes (`0` exceptions).
2. **Norm-identity check:** Every pushed-forward relation from `C` must satisfy `sum_{i=1}^5 pi(Q_i) = O_E` in `E(F_p)` (`0` violations).
3. **Planted positive & non-principal negative controls:** A planted function `y - q(x)` always pushes forward to `O_E`; random non-principal 5-tuples on `C` almost never push forward to `O_E`.
4. **Coordinate-only evaluator:** Verify `eval_point(E, G, Q)` receives only curve coefficients and affine coordinates of `G, Q` and recovers `log_G(Q)` via `[a]G + [b]Q` without scalar leakage.
5. **Lean 4 formal proof (`lean/Deg3Cover.lean`):** Zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, proving the exact universal polynomial identity behind `pi(x, y) = (U(x), V(x, y))` mapping `C_{w, s}` onto `E_{w, s}`.

## 6. Decision rule

- **Negative local evidence for this explicit non-Galois degree-3 cover:** Both P1 and P2 hold, all controls pass, Otto audit passes, and `Deg3Cover.lean` compiles with `0 sorry` and standard axioms only.
- **OPEN BREAKTHROUGH LEAD (falsifier fired):** Either `pi_*` beats direct `E(F_p)` in charged field ops per independent relation by `>= 2x`, OR any pulled-back `msolve` system has `>= 25%` fewer max columns than direct `E` at `|V| = 8, 16` with all controls passing `[pcc:unverified]`.
