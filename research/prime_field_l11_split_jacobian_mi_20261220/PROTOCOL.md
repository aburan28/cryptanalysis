# Protocol: Split-Jacobian Pair Representation Mutual-Information Screen (`L11-SPLIT-JACOBIAN-MI-20261220`)

- **Study ID:** `L11-SPLIT-JACOBIAN-MI-20261220`
- **Branch:** `research/prime-l11-split-jacobian-mi-20261220`
- **Origin:** `L11` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/L11.md`): does arity-3 decomposability `1_{S_3}(R)` on a `(2,2)`-split genus-2 Jacobian leak into Richelot / Mumford 2-descent theta-null patterns or `3`/`5`-divisibility vectors?
- **Standing:** Public synthetic toy curves over `F_p` at `p in {100003, 131071, 199999}`. Every empirical count, mutual-information value, and null quantile carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

For a `(2,2)`-split bielliptic genus-2 curve
`C: y^2 = (x^2 - a_1)(x^2 - a_2)(x^2 - a_3)`
over `F_p` (`p in {100003, 131071, 199999}`), with distinct nonzero squares `a_i = s_i^2 in F_p^*` so all six Weierstrass points `(+-s_i, 0)` of `C` are `F_p`-rational, the bielliptic quotient maps `pi_1(x, y) = (x^2, y)` and `pi_2(x, y) = (x^2, x y)` induce a `(2,2)`-isogeny `Jac(C) -> E_1 x E_2` with
- `E_1: Y^2 = (X - a_1)(X - a_2)(X - a_3)` (full rational 2-torsion `E_1[2](F_p) = {O, (a_1,0), (a_2,0), (a_3,0)}`, so `4 | #E_1(F_p)`),
- `E_2: Y^2 = X(X - a_1)(X - a_2)(X - a_3)`.

We select deterministic curves with `#E_1(F_p) = 4 * r` where `r` is prime, `n = 4 * r != p`, and `j(E_1) not in {0, 1728}`.

Given a factor base `V subset E_1(F_p)` of size `B = ceil((6 * r)^(1/3))` (scaling `B ~ r^(1/3)` so `binom(B + 2, 3) ~ r`), let `S_3(V) = { P_1 + P_2 + P_3 : P_i in V }` be the exact arity-3 sumset on `E_1(F_p)` (tested exactly via a pair-sum table over `V`). For target pairs `(P, Q) in C(F_p)^2` with projected sum `R = pi_1(P) + pi_1(Q) in E_1(F_p)` and Mumford divisor polynomial `u(x) = (x - x_P)(x - x_Q)`, does the binary indicator `1_{S_3}(R)` have discrete mutual information `I(1_{S_3}(R); feature)` exceeding the 200-permutation null 99th percentile (`null_p99`) with:
1. **Arm 1a (`theta_e1`):** the Richelot / 2-descent quadratic-character vector on `E_1`, `(chi(X_R - a_1), chi(X_R - a_2), chi(X_R - a_3)) in {-1, 0, +1}^3`.
2. **Arm 1b (`theta_mumford`):** the paired Mumford divisor Weierstrass evaluation character vector on `C`, `(chi(u(s_1)), chi(u(-s_1)), chi(u(s_2)), chi(u(-s_2)), chi(u(s_3)), chi(u(-s_3))) in {-1, 0, +1}^6`.
3. **Arm 2 (`div35`):** the `3`- and `5`-division-polynomial Legendre/divisibility vector on the short Weierstrass model `E_1^{sw}: Y^2 = X_sw^3 + A X_sw + B` (`X_sw = X_R - (a_1 + a_2 + a_3)/3`), `(chi(psi_3(X_sw)), chi(psi_5(X_sw)), psi_3(X_sw) == 0, psi_5(X_sw) == 0)`.

## 2. Factor-base regimes and targets

For each prime `p in {100003, 131071, 199999}` and each of `10` deterministic seeds (`SEEDS.json`), we sample `N = 4000` target pairs `(P, Q) in C(F_p)^2` (with `R = pi_1(P) + pi_1(Q)` affine and non-2-torsion) and evaluate four factor-base regimes of identical size `B = ceil((6 * r)^(1/3))`:

1. **`random` (full-group random-abscissa factor base):** `B` distinct points sampled deterministically from `E_1(F_p) \ E_1[2]`, evaluated on full-group targets `R = pi_1(P) + pi_1(Q)`.
2. **`smallx` (full-group small-`x` factor base):** the `B` points of `E_1(F_p) \ E_1[2]` with smallest non-negative `X in F_p` (one canonical `Y` per `X`, `Y <= p - 1 - Y`), evaluated on the same full-group targets.
3. **`subgroup_rand` (prime-order subgroup `G_r = 2 E_1(F_p)`):** `B` distinct points sampled deterministically from `G_r \ {O}`, evaluated on `N = 4000` target pairs `(P, Q) in C(F_p)^2` conditioned on `R = pi_1(P) + pi_1(Q) in G_r`. (On `G_r`, `theta_e1` is identically `(+1, +1, +1)`, while `theta_mumford` and `div35` remain non-degenerate.)
4. **`planted_coset` (positive control):** `B` distinct points restricted to a single 2-descent coset (`V subset G_r`), evaluated on full-group targets `R = pi_1(P) + pi_1(Q) in E_1(F_p)`. Because `G_r` is a subgroup, `S_3(V) subset G_r`, so `1_{S_3}(R) = 0` outside `G_r` and `I(1_{S_3}; theta_e1)` is analytically `h_2(q / 4) - (1/4) h_2(q) > 0.20` bits when `q = P(R in S_3 | R in G_r) >= 0.40`.

## 3. Estimator, null distribution, and controls

- **Exact discrete MI (in bits):** `I(Y; F) = sum_{y, f} p(y, f) log_2(p(y, f) / (p(y) p(f)))`.
- **200-permutation null:** for each `(prime, seed, regime, arm)`, permute the binary label vector `1_{S_3}` 200 times with a deterministic SplitMix64 PRNG and compute `null_mean` and `null_p99` (the 99th percentile, index `ceil(0.99 * 200) - 1 = 197` of sorted null MIs).
- **Unbiased MI:** `MI_unbiased = max(0, MI_raw - null_mean)`.
- **Controls:**
  - **Positive control (`planted_coset`):** must achieve `MI_raw > 0.20` bits and `MI_unbiased > 0.20` bits on every prime for both `theta_e1` and `theta_mumford`, confirming the estimator detects real 2-descent structure.
  - **Exactness check:** every curve point `P, Q in C(F_p)`, projected point `pi_1(P), pi_1(Q), R in E_1(F_p)`, and division polynomial root test (`psi_3 == 0 <-> 3R == O`, `psi_5 == 0 <-> 5R == O`) must have `0` violations.
  - **A/A null control:** permutation-shuffled labels on the `random` regime must match `null_p99` within sampling noise (`MI_unbiased < 0.01` bits).
  - **Cost accounting:** field multiplications, field inversions, and group additions are counted in the same binary for every arm.

## 4. Decision rule

- **Closure (negative for L11):** across `random`, `smallx`, and `subgroup_rand`, median `MI_raw <= null_p99` and `MI_unbiased < 0.05` bits on all three primes for both Arm 1 (`theta_e1`, `theta_mumford`) and Arm 2 (`div35`), while `planted_coset` exceeds `0.20` bits on all three primes, all exactness checks pass, `otto audit` passes, and `SplitJacobian.lean` compiles with `0 sorry` and standard axioms only.
- **Open breakthrough lead (falsifier fired):** unbiased `MI >= 0.05` bits exceeding `null_p99` on `>= 2` primes in any non-planted regime (`random`, `smallx`, or `subgroup_rand`) with all controls passing; stop and flag as an **OPEN BREAKTHROUGH LEAD** for a divisor-level decoder `[pcc:unverified]`.

## 5. Lean obligation

`lean/SplitJacobian.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. Establish that over any commutative ring `R`, the bielliptic morphism `pi_1(x, y) = (x^2, y)` maps every point `(x, y)` of `C: y^2 = (x^2 - a_1)(x^2 - a_2)(x^2 - a_3)` onto `E_1: Y^2 = (X - a_1)(X - a_2)(X - a_3)` `[pcc:unverified]`.
2. Establish that `pi_2(x, y) = (x^2, x y)` maps every point `(x, y)` of `C` onto `E_2: Y^2 = X(X - a_1)(X - a_2)(X - a_3)` `[pcc:unverified]`.
3. Establish that the product of the three Richelot factors `(x^2 - a_1)(x^2 - a_2)(x^2 - a_3)` is a square `y^2` on `C` (and likewise for `E_1`), and that the bielliptic involution `iota(x, y) = (-x, y)` preserves `C`, leaves `pi_1` invariant, and negates the `Y`-coordinate of `pi_2` `[pcc:unverified]`.
