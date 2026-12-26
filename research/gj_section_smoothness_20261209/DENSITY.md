# The smoothness-density question: exact answer for the canonical section

## Question

The generalized-Jacobian lead claimed that a canonical section of `J_{m[O]}`
produces smooth divisors with the `1/d!` density. Earlier notes recorded that
the source's exact section and sampling law were unavailable, so the density
question was left open. This note answers it for the section that can be
defined explicitly, and shows why the source version cannot have a
representative-independent answer.

## Setup

`E/F_q : y^2 = x^3 - x`, `q` prime, `t = x/y`, `d = m-1`.  For a truncated unit

```
u = 1 + u_1 t + ... + u_d t^d
```

the canonical representative used in this repository is

```
D = P + Z - T1 - T2 + div(U_u),      U_u = sum_{k=0}^d u_k t^k = P_u(t),
```

with `Z=(0,0)`, `T1=(1,0)`, `T2=(-1,0)`.  This is a degree-zero divisor
supported away from `O` representing `(P,u)`.

## Reduction to a pullback

`U_u = P_u(t)`, so

```
div(U_u) = t^* div(P_u).
```

The map `t : E -> P^1` has degree 2: over a root `tau != 0` of `P_u`, the two
points satisfy `x = tau y` and

```
tau^3 y^2 - y - tau = 0,
```

whose discriminant is `1 + 4 tau^4`.  Hence a root of degree `e` contributes a
closed point of degree `e` when `1 + 4 tau^4` is a square in `F_{q^e}`, and
degree `2e` otherwise.  For `tau = 0` the fiber is `{O, Z}`, both rational;
but `P_u(0) = 1`, so `0` is never a root.

## Exact 1-smooth count

The representative is 1-smooth iff every root of `P_u` is rational and every
nonzero root has a split fiber.  Define

```
G = { tau in F_q^* : 1 + 4 tau^4 is a square in F_q }.
```

`P_u` is determined by the multiset of its roots, has constant term 1 and
degree at most `d`; allowing repeated roots, the number of such multisets of
size at most `d` from `G` is

```
sum_{k=0}^d C(|G|+k-1, k) = C(|G|+d, d).
```

Therefore, over the `q^d` units,

```
#1-smooth = C(|G|+d, d),
P(1-smooth) = C(|G|+d, d) / q^d.
```

This is exact, not a heuristic.

## Verification

`density_answer.py` brute-forces every unit for `q in {5,...,37}` and
`d in {1,2,3}` and checks the formula against direct divisor factorization.
All 30 cells match. Selected rows:

| q | d | \|G\| | 1-smooth (exact) | fraction | complete-split fraction |
|---:|---:|---:|---:|---:|---:|
| 5 | 3 | 4 | 35 / 125 | 0.2800 | 0.2800 |
| 7 | 3 | 2 | 10 / 343 | 0.0292 | 0.2449 |
| 11 | 3 | 4 | 35 / 1331 | 0.0263 | 0.2149 |
| 17 | 3 | 8 | 165 / 4913 | 0.0336 | 0.1972 |
| 29 | 3 | 20 | 1771 / 24389 | 0.0726 | 0.1843 |
| 37 | 3 | 20 | 1771 / 50653 | 0.0350 | 0.1804 |

The complete-splitting column is `C(q+d-1,d)/q^d`, the count of monic
degree-`d` polynomials with all roots in `F_q`.  It is **not** the 1-smooth
count except at `q = 5`.

## General smoothness bound `B`

For an irreducible factor `g` of `P_u` of degree `e`, define

```
fiber_degree(g) = e   if 1 + 4 t^4 is a square (or zero) modulo g,
                = 2e  otherwise.
```

The representative is `B`-smooth iff every irreducible factor of `P_u` has
`fiber_degree(g) <= B`.  `P_u` has constant term 1 and is a scalar multiple of
a monic polynomial `Q` not divisible by `t`; the scalar is fixed by the
constant term.  Therefore the exact count is the coefficient sum

```
N_B(d,q) = sum_{k=0}^{d} [z^k] prod_{g != t, fiber_degree(g) <= B} (1 - z^{deg g})^{-1}.
```

For `B = 1` this collapses to `C(|G|+d, d)`, because only the degree-1 factors
with split fibers contribute.  For `d = 3`:

| q | B=1 | B=2 | B=3 |
|---:|---:|---:|---:|
| 5 | 0.2800 | 0.5200 | 0.6480 |
| 7 | 0.0292 | 0.5102 | 0.6735 |
| 11 | 0.0263 | 0.4711 | 0.6364 |
| 13 | 0.0159 | 0.4083 | 0.5758 |
| 17 | 0.0336 | 0.4464 | 0.6157 |

`density_b_smooth.py` checks the product against brute-force factorization of
every unit for `q in {5,7,11,13,17}`, `d in {1,2,3}`, `B in {1,2,3}`: all 45
cells match.  The `B`-smooth probabilities are larger than the 1-smooth ones,
but they are not the unweighted polynomial smoothness law either; the
fiber-degree condition is part of the density at every bound.

## Why `q = 5` looked like `1/d!`

For `q = 5`, every nonzero `tau` satisfies `tau^4 = 1`, so
`1 + 4 tau^4 = 0`; every fiber is ramified and therefore rational.  Thus
`|G| = q-1 = 4` and `C(4+d,d) = C(q+d-1,d)`.  The earlier toy census found
`35/125` 1-smooth at `m=4`, which is exactly the complete-splitting count.
That agreement is a small-field coincidence, not the general law.

## Asymptotic density

By the Weil bound for the degree-4 character sum,
`|G| = (q-1)/2 + O(sqrt(q))`.  Hence, for fixed `d` and `q -> infinity`,

```
P(1-smooth) = C(|G|+d, d) / q^d = (1/2)^d / d! * (1 + O(q^{-1/2})).
```

The claimed `1/d!` is off by the factor `2^d`: it counts complete splitting of
`P_u` but ignores whether the degree-2 map `t` splits over each root.

The convergence is visible directly from the formula (`d = 3`, limit `1/48`):

| q | \|G\|/q | P(1-smooth) | 1/48 |
|---:|---:|---:|---:|
| 1,009 | 0.515362 | 0.02307731 | 0.02083333 |
| 10,007 | 0.499850 | 0.02083958 | 0.02083333 |
| 100,003 | 0.499985 | 0.02083396 | 0.02083333 |
| 1,000,003 | 0.499999 | 0.02083340 | 0.02083333 |

## The density is not a class invariant

Two representatives of the same class can differ.  On `F_5`, at modulus `m=4`,
the class `(P,1)` has the 1-smooth representative `U = 1` (empty zero divisor)
and the representative `U = 1 + t^4` (same class, since `1+t^4 = 1 mod t^4`),
whose zero divisor has four closed points of degree 2:

```
zero_divisor_degrees([1,0,0,0])   = []
zero_divisor_degrees([1,0,0,0,1]) = [2,2,2,2]
```

So a smoothness density can only be stated after fixing the representative
rule or the sampling law.  No class-invariant `1/d!` statement follows from
the group-theoretic section alone.

## Curve dependence and the 2-torsion floor

For `E : y^2 = x^3 + a x + b` and `t = x/y`,

```
div(t) = O + (zeros of x) - (2-torsion),
```

and the canonical representative is `D = P - O + div(t * U_u)`.  Its support
therefore contains the 2-torsion closed points.  If `x^3 + a x + b` has an
irreducible factor of degree `e`, every nonzero representative has a closed
point of degree `e`, so it is not `B`-smooth for `B < e`, for every `u` and
every `P`.  Only the zero divisor is exempt.

This is a floor set by the curve, not by the section.  Full rational 2-torsion
is rare:

| q | (1,1,1) | (1,2) | (3) | total curves |
|---:|---:|---:|---:|---:|
| 5 | 2 | 10 | 8 | 20 |
| 7 | 5 | 21 | 16 | 42 |
| 11 | 15 | 55 | 40 | 110 |
| 13 | 22 | 78 | 56 | 156 |

`y^2 = x^3 - x` over `F_5` has `(1,1,1)`, which is why the toy census could
reach degree 1 and 2.  On `y^2 = x^3 + x + 1` over `F_5` the 2-torsion is a
single degree-3 closed point, so no nonzero representative is even 2-smooth.
On `y^2 = x^3 + 6` over `F_7` the 2-torsion is `(1,1,1)` with `b != 0`, so
full rational 2-torsion is not exclusive to `b = 0`.

Consequently the `1/d!` question has no curve-independent answer: the density
is zero below the 2-torsion degree, and the toy curve is a special curve where
that degree is 1.  The `(1,1,1)` fraction tends to `1/6`, the complete-splitting
density of a random cubic, so on most curves the 1-smooth density of this
representative is exactly zero.  A different representative rule could avoid
the 2-torsion support, but then it is a different representative and the
density must be recomputed for it. [pcc:unverified]

## Source attribution

The lab ledger's `1/d!` line is not a generalized-Jacobian claim. The checked
source is Nagao, ePrint 2013/548, Section 7 (pages 4-5, footnote 3): a disjoint
coset-shifted factor base whose disjointness removes the `1/d!` yield term at
the cost of a `d`-times larger final linear algebra. The paper credits the
idea to Diem (2009) and Matsuo (2005/2006, unpublished); the lab records are
`KN-LIT-ebd657`, `DEC-20260913-8d19e5` and `CORR-20260916-273589`.

That construction is separate from the canonical generalized-Jacobian section
measured here. The exact density above applies to the section, not to Nagao's
coset-shifted base, and the two should not be conflated.

## Conclusion

For the explicit canonical rule `U_u = sum u_k t^k` with a uniform kernel
sample on `y^2 = x^3 - x`, the 1-smooth density is exactly
`C(|G|+d,d)/q^d`, asymptotic to `(1/2)^d/d!`, not `1/d!`.  The `1/d!` count is
the complete-splitting density of `P_u`, and it coincides with 1-smoothness on
this curve only at `q=5`.  The curve is special: it has full rational
2-torsion, and on a curve with irreducible 2-torsion the canonical
representative is never 1-smooth, so the density is zero rather than `1/d!`.
For any other section the density is representative-dependent; the source's
missing rule is therefore not a gap in the mathematics but a necessary input,
and the claimed `1/d!` cannot be a class invariant. [pcc:unverified]

## Reproduce

```
python3 density_answer.py density_results.json
```

`density_results.json` is the exact table.  No third-party packages.
