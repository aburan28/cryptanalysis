# Protocol: Function-Field Xedni Prescribed-Fibre Lift Exponents (`XEDNI-FF-DEG2-20261220`)

- **Study ID:** `XEDNI-FF-DEG2-20261220`
- **Branch:** `research/prime-xedni-ff-deg2-20261220`
- **Origin:** `LEAD-TRF-function-field-xedni-lift` (`XEDNI-FF-DEG2`, registry `research/prime_field_open_leads_registry_20261217/EXPERIMENTS/XEDNI-FF-DEG2.md`).
- **Standing:** Public synthetic toy curves only (`p <= 29`). Every empirical count and fitted exponent carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

The atlas records exact prescribed-fibre lift probability `P_lift(p) = (1 - 2/p + p^-3) / (2 p^3)` (`alpha = 3.0`) for the frozen linear section family on `y^2 = x^3 + a(t) x + b(t)` over `F_p(t)`, with revisit condition: a degree-2 or dimension-surplus section family with prescribed-fibre lift probability `p^-alpha` and **`alpha < 1/2` derived before measuring**.

We test five exact-count section families over `F_p(t)` (and `F_p(t, s)`) to determine whether nonlinear degree-2 constraints, two-section Xedni lifts of a target pair `(P_0, Q_0)`, or two-parameter dimension surplus lower `alpha` below `1/2`.

## 2. Pre-derived analytical exponents (before any run)

Fix a prime `p >= 5`, a nonsingular curve `E_0: y^2 = x^3 + A_0 x + B_0` over `F_p` (`4 A_0^3 + 27 B_0^2 != 0`), and distinct non-2-torsion points `P_0 = (x_0, y_0)` and `Q_0 = (u_0, v_0)` on `E_0(F_p)` (`P_0 != +-Q_0`, `y_0 != 0`, `v_0 != 0`).

1. **Arm A (`linear-prescribed` & `linear-existential`, baseline control):**
   - Family: `a(t) = a_0 + a_1 t`, `x(t) = x_0 + x_1 t`, `y(t) = y_0 + y_1 t` over `F_p^6`, with `b(t) := y(t)^2 - x(t)^3 - a(t) x(t)` (cubic).
   - Prescribed fibre (`t_0 = 0`): `(a(0), x(0), y(0)) = (A_0, x_0, y_0)`. Exact `P = p^-3`, derived **`alpha = 3.0`**.
   - Existential fibre (`exists t_0 in F_p`): union bound `P <= p * p^-3 = p^-2`, derived **`alpha = 2.0`**.
   - Primes: `p in {5, 7, 11, 13}`.

2. **Arm B (`deg2-bounded-b`, nonlinear degree-2 variety):**
   - Family: `deg(a) <= 2`, `deg(x) <= 2`, `deg(y) <= 3` with `b(t) := y(t)^2 - x(t)^3 - a(t) x(t)` constrained to **`deg(b) <= 3`** (three nonlinear equations `b_6 = b_5 = b_4 = 0`).
   - Analytical decomposition: `[t^6]: y_3^2 = x_2^3` splits into `(x_2, y_3) = (0, 0)` (forcing `y_2 = 0`, size `p^7`) and `x_2 = s^2, y_3 = s^3` (`s in F_p^*`), where `[t^5]` and `[t^4]` uniquely solve `(y_2, y_1)` from `(a_2, x_0, x_1, s)` (size `(p - 1) p^6`). Total variety size `(2p - 1) p^6`.
   - Prescribed fibre (`t_0 = 0`): exact `P = p^-3`, derived **`alpha = 3.0`**.
   - Existential fibre (`exists t_0 in F_p` on the non-degenerate branch `s in F_p^*`): union bound `P <= p^-2`, derived **`alpha = 2.0`**.
   - Primes: `p in {5, 7, 11, 13}`.

3. **Arm C (`two-section-deg1`, two-point Xedni lift with linear second section):**
   - Space: all `p^3` linear surfaces `E(t)` lifting `(E_0, P_0)` at `t = 0` (`(a_1, x_1, y_1) in F_p^3`, `b(t) := y_1(t)^2 - x_1(t)^3 - a(t) x_1(t)`).
   - Event: `E(t)` also admits a linear section `S_2(t) = (u_0 + u_1 t, v_0 + v_1 t)` specializing to `Q_0` at `t = 0` (`3` polynomial equations `[t^1], [t^2], [t^3]` in `2` unknowns `(u_1, v_1)`).
   - Derived codimension `3 - 2 = 1`, **`alpha = 1.0`**.
   - Primes: `p in {5, 7, 11, 13, 17, 19, 23, 29}` (cross-checked against brute-force `(u_1, v_1) in F_p^2` at `p <= 13`).

4. **Arm D (`two-section-deg2`, two-point Xedni lift with degree-2 second section):**
   - Space: the same `p^3` linear surfaces `E(t)` lifting `(E_0, P_0)` at `t = 0`.
   - Event: `E(t)` admits a non-degenerate degree-2 section `S_2(t) = (u_0 + u_1 t + u_2 t^2, v_0 + v_1 t + v_2 t^2 + v_3 t^3)` with `(u_2, v_3) = (s^2, s^3)`, `s in F_p^*`, specializing to `Q_0` at `t = 0` (`6` equations `[t^1..t^6]` in `5` unknowns `(u_1, u_2, v_1, v_2, v_3)`).
   - Derived codimension `6 - 5 = 1`, **`alpha = 1.0`** (and in general height `2k` gives `6k - 5k = k >= 1`).
   - Primes: `p in {5, 7, 11, 13, 17, 19, 23}` (cross-checked against brute-force `(u_1, u_2, v_1, v_2, v_3)` at `p in {5, 7}`).

5. **Arm E (`two-param-surplus`, two-parameter surface `E(t, s)`):**
   - Family: `a(t, s), x(t, s), y(t, s)` linear in `(t, s)` (`p^9` tuples), `b(t, s) := y^2 - x^3 - a x`.
   - Prescribed `(t_0, s_0) = (0, 0)`: exact `P = p^-3`, derived **`alpha = 3.0`**.
   - Existential `(t_0, s_0) in F_p^2`: for fixed slopes `(a_1, a_2, x_1, x_2, y_1, y_2) in F_p^6`, the image has size `p^rank` (`rank <= 2`), so exact average hit probability is `sum_{slopes} p^(rank - 3) / p^6 = p^-1 (1 - O(p^-1))`, derived **`alpha = 1.0`** (cross-checked against full `p^9` brute-force at `p = 5` is `5^9 = 1.95M` tuples, fast and exact!).
   - Primes: `p in {5, 7, 11, 13}`.

## 3. Controls

- **Positive control (planted `y_0` given `(A_0, x_0)` in Arm A):** exact `P = p^-1`, `alpha = 1.0`.
- **Identity null control:** every counted lift in every arm is checked by evaluating `y^2 - x^3 - a x - b` at `t in {0, 1, 2, 3}` (and `(t, s) in {(0,0), (1,0), (0,1), (1,1)}` in Arm E); `0` violations required.
- **A/A control:** two independent seeded ordinary curves/target pairs per prime (`target_set = 0, 1`).
- **Brute-force cross-check:** parameterized enumerators in Arms B, C, D, E must match naive exhaustive enumeration with `0` count mismatches on small primes (`p = 5`, plus `p = 7` for C, D).

## 4. Decision rule

- **Closure for tested families:** every arm satisfies `alpha_hat >= 0.85` (consistent with its derived integer `alpha in {1, 2, 3}`), all controls pass, and `SectionFibre.lean` compiles with `0 sorry` and standard axioms only.
- **Open lead (falsifier fired):** any arm achieves `alpha_hat < 0.5` with all controls passing; stop and report the exact family and counts.

## 5. Lean obligation

`lean/SectionFibre.lean` (core Lean 4, zero external dependencies, `0 sorry`, standard axioms only):
1. Polynomial evaluation `eval` is a ring homomorphism over any commutative ring `R`.
2. Rational section evaluation `evalRat` is well-defined away from poles (`denom(t_0) != 0`), and any rational section of `y^2 = x^3 + a(t) x + b(t)` specializes to a point on the fibre curve `E_{t_0}` at every non-pole `t_0`.
3. Constant-shift bijection for arbitrary polynomial degree `d >= 1`: shifting `(a_0, x_0, y_0)` by `(da, dx, dy)` is an exact bijection preserving the defining relation `b := y^2 - x^3 - a x`, establishing target-symmetry and exact `1 / p^3` prescribed-fibre fraction for all `d >= 1`.
