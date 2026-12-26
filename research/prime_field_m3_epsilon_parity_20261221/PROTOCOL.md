# Protocol: Global-Lift Root Numbers and 2-Descent Ranks vs Hardcore Bits of `k` (`M3-EPSILON-PARITY-20261221`)

- **Study ID:** `M3-EPSILON-PARITY-20261221`
- **Branch:** `research/prime-m3-epsilon-parity-20261221`
- **Origin:** Mythos 5.1 Lead 3 (`M3-EPSILON-PARITY`: global Weierstrass two-point lifts `E_0 / Q` of `(G, Q = [k]G)` on `E / F_p`, testing whether the global root number `w(E_0) in {-1, +1}`, rational 2-torsion, or algebraic 2-descent rank parity leaks any hardcore predicate of `k`).
- **Standing:** Public synthetic toy prime-order curves only (`p in {4099, 16411, 65537}`). Every empirical statistic and count carries `[pcc:unverified]`. No `PCC-*` claim identifier is minted.

## 1. Research question

Given a discrete-logarithm challenge `(G, Q = [k]G)` on an ordinary prime-order elliptic curve `E: y^2 = x^3 + a x + b` over `F_p`, any integer lift `(X_G, Y_G), (X_Q, Y_Q) in Z^2` of the affine coordinates `(x_G, y_G), (x_Q, y_Q)` with `X_G != X_Q` uniquely determines a rational short-Weierstrass curve `y^2 = x^3 + A_lift x + B_lift` over `Q` passing through both lifted points. Clearing the denominator `d = X_G - X_Q` yields an exact integral Weierstrass curve `E_0 / Z` containing two explicit integral points `P_G, P_Q in E_0(Z)` and reducing modulo `p` to a `d`-scaled isomorphic copy of `E / F_p`.

Mythos 5.1 Lead 3 asks whether the global root number `w(E_0) in {-1, +1}` (the sign of the functional equation of `L(E_0 / Q, s)`, governing the parity of `rank(E_0(Q))` and the 2-Selmer rank parity `(-1)^{r_max}`), rational 2-torsion, or 2-descent rank bounds correlate with `LSB(k)`, `MSB(k)`, the Legendre symbol `(k / r)`, or `Z/2`-linear parity masks of `k`. Because `w(E_0) = -prod_{q | N(E_0)} w_q(E_0)` depends on the global prime factorization of `disc(E_0)` over `Z`, any non-vanishing correlation preserved under `randomized_lift` (`+ m_i p` coordinate shifts) would violate random-reduction independence and constitute a bit-security distinguisher on ECDLP.

## 2. Curve panel and exact integral two-point lift

### 2.1 Canonical 6-curve ordinary prime-order panel

For each prime `p in {4099, 16411, 65537}`, we select the lexicographically first two non-isomorphic curves `E: y^2 = x^3 + a x + b` over `F_p` (`a >= 1`, `b >= 1`, `4 a^3 + 27 b^2 != 0 mod p`, distinct `j(E) not in {0, 1728}`) whose group order `r = #E(F_p)` is prime and `r != p` (ordinary, non-anomalous) `[pcc:unverified]`:

1. `p4099-c0`: `p = 4099`, `a = 1, b = 34`, prime order `r = 4049` (`t = +51`, `j = 4053`) `[pcc:unverified]`.
2. `p4099-c1`: `p = 4099`, `a = 1, b = 35`, prime order `r = 4157` (`t = -57`, `j = 1538`) `[pcc:unverified]`.
3. `p16411-c0`: `p = 16411`, `a = 1, b = 36`, prime order `r = 16657` (`t = -245`, `j = 2917`) `[pcc:unverified]`.
4. `p16411-c1`: `p = 16411`, `a = 1, b = 45`, prime order `r = 16381` (`t = +31`, `j = 6685`) `[pcc:unverified]`.
5. `p65537-c0`: `p = 65537`, `a = 2, b = 25`, prime order `r = 65371` (`t = +167`, `j = 45709`) `[pcc:unverified]`.
6. `p65537-c1`: `p = 65537`, `a = 2, b = 31`, prime order `r = 65419` (`t = +119`, `j = 53796`) `[pcc:unverified]`.

On each curve, the generator `G = (x_G, y_G)` is the point with smallest `x_G in [1, p)` such that `x_G^3 + a x_G + b` is a non-zero quadratic residue mod `p` and `1 <= y_G <= (p - 1)/2` (`G != O` and `[r]G = O` certify `ord(G) = r`).

### 2.2 Lift rules and denominator-cleared Weierstrass equation

Sample `k` uniformly from `{2, 3, ..., r - 2}` so `Q = [k]G = (x_Q, y_Q)` satisfies `Q not in {O, G, -G}` and hence `x_G != x_Q (mod p)`.

- **Rule 1 (`minimal_lift`):** `(X_G, Y_G) = (x_G, y_G) in [0, p)^2` and `(X_Q, Y_Q) = (x_Q, y_Q) in [0, p)^2`.
- **Rule 2 (`randomized_lift`):** `(X_G, Y_G) = (x_G + m_1 p, y_G + m_2 p)` and `(X_Q, Y_Q) = (x_Q + m_3 p, y_Q + m_4 p)` with independent seeded shifts `m_1, m_2, m_3, m_4` drawn uniformly from `{-2, -1, 0, 1, 2}`.

Let `d := X_G - X_Q`, `R_G := Y_G^2 - X_G^3`, and `R_Q := Y_Q^2 - X_Q^3`. Because `x_G != x_Q (mod p)`, `d != 0` in `Z` and `gcd(d, p) = 1` unconditionally. Scaling `(X, Y) = (d^2 x, d^3 y)` clears the denominator `d` of `A_lift = (R_G - R_Q)/d` and `B_lift = (X_G R_Q - X_Q R_G)/d`, producing the exact integral curve:

`E_0 : Y^2 = X^3 + A_4 X + A_6`, with `A_4 = d^3 (R_G - R_Q)` and `A_6 = d^5 (X_G R_Q - X_Q R_G)`.

Both `P_G = (d^2 X_G, d^3 Y_G)` and `P_Q = (d^2 X_Q, d^3 Y_Q)` lie on `E_0(Z)`, and modulo `p` we have `A_4 == d^4 a (mod p)`, `A_6 == d^6 b (mod p)`, and `4 A_4^3 + 27 A_6^2 == d^12 (4 a^3 + 27 b^2) != 0 (mod p)`. Thus every constructed `E_0` is nonsingular over `Q` with good reduction at `p`. All integer checks use exact 512-bit signed arithmetic in Rust (`I512`, zero overflow at `|A_6| <= 2^163` and `|4 A_4^3 + 27 A_6^2| <= 2^339`).

## 3. Observables, predicates, and two-stage replication

### 3.1 PARI/GP batch root-number and 2-descent panel

- **Primary root-number screen (`12,000` global lifts):** `N_screen = 1,000` random scalars `k` per `(curve, lift_rule)` (`6 x 2 x 1,000 = 12,000` lifts), evaluated in `500`-curve batches via `/usr/bin/gp -q` calling `ellrootno(ellinit([0,0,0,A4,A6])) in {-1, +1}`.
- **2-descent, 2-torsion, and parity panel (`200` lifts on `p4099-c0`):** On the first `100` `minimal_lift` and `100` `randomized_lift` samples of `p4099-c0`, `/usr/bin/gp -q -s 128M` computes the minimal model `Em = ellminimalmodel(E_0, &urst)`, maps `[P_G, P_Q]` to `Em`, and measures:
  1. Rational 2-torsion root count `#nfroots(, x^3 + A_4 x + A_6) in {0, 1, 3}` (`dim_2 E_0(Q)[2] in {0, 1, 2}`) and full torsion order `elltors(Em)[1]`.
  2. Canonical-height Gram determinant `det(ellheightmatrix(Em, [P_G, P_Q])) > 10^-6` (certifying `rank(E_0(Q)) >= 2`).
  3. Algebraic 2-descent rank bounds `[r_min, r_max]` via `ellrank(Em, 0, [P_G, P_Q])` under a `1 s` per-curve alarm, testing exact 2-Selmer parity `(-1)^{r_max} == w(E_0)` on every converged lift and correlating `(-1)^{r_max}` and 2-torsion indicator against all `19` predicates of `k`.
  4. Direct `ellanalyticrank` conductor check on `p4099-c0` (documenting the `N(E_0) ~ p^9 ~ 2^108` `O(sqrt(N))` L-series barrier) paired with a `cargo test` cross-check verifying `(-1)^{ellanalyticrank(E)} == ellrootno(E)` on small-conductor two-point lifts at `p in {5, 7}`.

### 3.2 Nineteen hardcore bit predicates of `k`

Each predicate maps `k in {2, ..., r - 2}` to `{-1, +1}`:
1. `LSB(k) = 2 (k mod 2) - 1`.
2. `MSB(k) = +1` if `2 k > r` else `-1` (balanced half-order MSB threshold on `Z/rZ`).
3. `Legendre(k / r) = k^{(r - 1)/2} mod r in {-1, +1}`.
4. `GL_0(k), ..., GL_15(k)`: `16` distinct seeded `Z/2`-linear parity masks `mask_j in {2, ..., 2^{bit_length(r - 1)} - 1}` (`mask_j != 1` so none duplicates `LSB`), evaluated as `2 (popcount(k & mask_j) mod 2) - 1`.

### 3.3 Two-stage confirmation for `|rho| > 0.05`

At `N_screen = 1,000`, the null standard error of Pearson `rho` is `1 / sqrt(1000) = 0.03162`: `0.12` is the `3.79 sigma` Bonferroni ceiling across all `228` `(curve, rule, predicate)` cells, whereas `0.05` is `1.58 sigma` (`11.4%` single-cell exceedance under coin flips, which produces `>= 2` of `6` curve exceedances across `19` predicates `> 80%` of the time by binomial chance). To separate a genuine `|rho_true| > 0.05` leak from `1.58 sigma` screen noise without inflating the threshold:

- **Stage 1 (`N_screen = 1,000` per cell):** identify every predicate achieving `|rho| > 0.05` with **consistent sign** on `>= 2` curves under `randomized_lift`.
- **Stage 2 (`N_confirm = 3,000` fresh scalars per flagged curve from `confirm_root_seed`):** re-evaluate `w(E_0)` under `randomized_lift` on the flagged curves (`sigma = 0.01826`, `0.05 = 2.74 sigma`, two-curve same-sign false-positive rate `< 5e-5`). A predicate counts as **replicated at `|rho| > 0.05`** iff it achieves `|rho| > 0.05` with the same sign on `>= 2` curves in Stage 1 and on `>= 2` of those curves in Stage 2.

## 4. Controls and Otto lab

- **Algebraic identity control (P1):** exact 512-bit verification of `P_G, P_Q in E_0(Z)`, `A_4 == d^4 a (mod p)`, `A_6 == d^6 b (mod p)`, and `disc(E_0) != 0` on `100%` of constructed lifts (`0` mismatches required).
- **Positive control A (true `E_0` arithmetic invariant):** independent algebraic 2-Selmer parity `(-1)^{r_max(E_0)}` from `ellrank` correlated against `w(E_0)` on converged `p4099-c0` 2-descent lifts (`rho = +1.0000 > 0.50`).
- **Positive control B (planted parity bias across all `12,000` lifts):** seeded synthetic channel `w_planted(k)` matching `LSB(k)` with probability `0.85` (`E[rho] = 0.70 > 0.50` on `6/6` curves), verifying correlation and replication sensitivity.
- **Archimedean diagnostic (`sign(disc(E_0))`):** `corr(w(E_0), sign(disc(E_0)))` measured across all `12,000` lifts; because `w_infty(E_0) = -1` identically over `R` regardless of `sign(disc(E_0))`, this diagnostic is predicted to lie in `[-0.12, +0.12]`.
- **Otto harness (`otto_lab/`):** preregister the question and multi-seed A/B hypothesis comparing `randomized_lift` root-number bit-correlation energy against the planted parity-bias positive control and a shuffled-label negative control, execute `otto run`, `otto judge`, and verify `otto audit` exits `0`.

## 5. Lean 4 formalization obligation

`lean/EpsilonParity.lean` (core Lean 4 `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. Over any commutative ring `R`, for any `(x1, y1), (x2, y2) in R^2` with `d = x1 - x2`, `A4 = d^3 * ((y1^2 - x1^3) - (y2^2 - x2^3))`, and `A6 = d^5 * (x1 * (y2^2 - x2^3) - x2 * (y1^2 - x1^3))`, both `(d^2 * x1, d^3 * y1)` and `(d^2 * x2, d^3 * y2)` satisfy `Y^2 = X^3 + A4 * X + A6`.
2. If `y1^2 = x1^3 + a * x1 + b` and `y2^2 = x2^3 + a * x2 + b` in `R`, then `A4 = d^4 * a`, `A6 = d^6 * b`, and `4 * A4^3 + 27 * A6^2 = d^12 * (4 * a^3 + 27 * b^2)`.
