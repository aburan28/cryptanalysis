# Protocol: Box Transport by Translation (`L5-BOX-TRANSPORT-20261220`)

- **Study ID:** `L5-BOX-TRANSPORT-20261220`
- **Branch:** `research/prime-l5-box-transport-20261220`
- **Experiment:** L5 (Box transport by translation: is the small-`x` factor base interval-like under any group translation `V + S`?)
- **Standing:** Public synthetic toy prime-order curves only (`p in {100003, 131071, 199999}`). Every empirical measurement carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

Let `E: y^2 = x^3 + 3x + b` over `F_p` be an ordinary prime-order elliptic curve (`j(E) != 0, 1728`, `r = #E(F_p)` prime) for `p in {100003, 131071, 199999}`. Define the small-`x` factor base
`V = { P = (x, y) in E(F_p) : 0 <= x < floor(p^{1/3}) }`
of size `B = |V|`.

For any non-identity group translation `S in E(F_p) \ {O}`, let `X(S) = { x(P + S) : P in V, P + S != O }` be the set of affine abscissae of the translated factor base `V + S`. Is `X(S)` ever interval-like (coverable by a small number of `F_p`-intervals of width `<= W`), or does group translation shatter `V` into a pseudorandom subset of `F_p` whose cyclic interval cover number matches a size-matched random subset?

## 2. Curve selection and factor-base parameters

For each prime `p in {100003, 131071, 199999}`:
- Scan `b = 1, 2, 3, ...` deterministically and select the first `b` such that:
  1. `4 * 3^3 + 27 * b^2 != 0 (mod p)` (nonsingular),
  2. `j(E) != 0, 1728 (mod p)` (ordinary non-special; automatically `b != 0` and `a = 3 != 0`),
  3. `#E(F_p) = r` is prime (exact point count via deterministic Schoof/BSGS/Legendre-sum verification), and
  4. `#E(F_p) != p` (non-anomalous).
- Width parameter: `W_1 = floor(p^{1/3})` (`46`, `50`, `58` respectively) and secondary width `W_2 = 2 * W_1` (`92`, `100`, `116`).
- Factor base: `V = { (x, y) in E(F_p) : 0 <= x < W_1 }`, including both signs `(x, y)` and `(x, p - y)` for every quadratic residue `x^3 + 3x + b` (since `r` is an odd prime, no 2-torsion point `y = 0` exists, so `B = |V|` is even and `V = -V`).

## 3. Exact cyclic interval cover metrics

Given a nonempty subset `X subset Z/pZ` sorted in `[0, p - 1]` and an interval width `W >= 1` (covering `W` consecutive residues `[a, a + W - 1] mod p`, i.e., cyclic span `<= W - 1`):
- **Exact cyclic minimum interval cover `cov(X, W)`:** For every element `x_i in X`, run the greedy cover starting at `x_i` around the circle `Z/pZ` and take `min_i greedy_from(x_i)`. Because every optimal cyclic cover can be shifted to start on some element of `X`, this returns the exact global minimum over all cyclic interval covers.
- **Normalized cover ratios:**
  - `c_1(S) = cov(X(S), W_1) / B` (primary metric),
  - `c_2(S) = cov(X(S), W_2) / B` (doubled-width metric),
  - `c_gap(S) = comp(X(S), W_1) / B` (gap-based cover: number of cyclic gaps strictly greater than `W_1 - 1`, with minimum `1` when all gaps are `<= W_1 - 1`).

## 4. Arms and controls

For each prime `p in {100003, 131071, 199999}`:
1. **Random translations arm (`random`, `N = 200`):** 200 deterministic seeded random non-identity points `S in E(F_p) \ {O}` (drawn via SplitMix64 from `SEEDS.json`, deduplicated up to negation `+-S` since `V = -V` implies `X(S) = X(-S)`).
2. **Structured small-`x` translations arm (`small_x`, `N = 20`):** The 20 canonical points `S = (x, y)` (`y < p / 2`) with smallest `x` on `E(F_p)` targeting `x(S) < 40` (if fewer than 20 `x < 40` lie on `E(F_p)`, extended monotonically to the next smallest `x` on `E(F_p)`, recording the exact count with `x(S) < 40`).
3. **Size-matched random-subset null control (`null`, `N = 200`):** 200 independent random subsets of `F_p` of size `B` drawn uniformly without replacement, evaluated with the identical exact cyclic interval cover routines (`c_1`, `c_2`, `c_gap`).
4. **A/A null stability control (`null_aa`, `N = 200`):** A second independent 200-trial random-subset null seed to verify median stability within `+-0.02`.
5. **Positive control (`identity`, `S = O`):** `X(O)` lies inside `[0, W_1 - 1]`, so `cov(X(O), W_1) = 1` and `c_1(O) = 1 / B <= 0.05`, confirming the cover instrument detects interval-like structure when present.
6. **Negation-symmetry control:** Assert `X(S) == X(-S)` (exact set equality) for all `220` tested translations per prime (`0` violations required).

## 5. Decision rule and falsifier

- **Null/closure outcome:** Across all 3 primes and all `220` non-identity translations per prime, `min_S c_1(S) >= 0.50`, median `c_1(S)` matches the size-matched random-subset null within `+-5%` (`|median_arm - median_null| <= 0.05 * median_null`), all controls pass, and `lean/BoxTransport.lean` compiles with `0 sorry` and standard axioms only.
- **Falsifier (OPEN BREAKTHROUGH LEAD):** If ANY `S != O` achieves `c_1(S) <= 0.10` (with all controls passing), flag immediately as **OPEN BREAKTHROUGH LEAD**, record the exact `(p, b, S, c_1(S))`, and run iterated transport `V + kS` for `k = 1..10` `[pcc:unverified]`.

## 6. Lean 4 obligation

`lean/BoxTransport.lean` (core Lean 4, zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only):
1. Short-Weierstrass addition abscissa formula: `x(P + S) * (x_P - x_S)^2 = (y_P - y_S)^2 - (x_P + x_S) * (x_P - x_S)^2`.
2. Sign-flip sum relation eliminating `y_P` (and `y_S`): `(x(P + S) + x((-P) + S)) * (x_P - x_S)^2 = 2 * ((x_P + x_S) * (x_P * x_S + a) + 2 * b)` as a rational function of `x_P` alone (for fixed `S`).
