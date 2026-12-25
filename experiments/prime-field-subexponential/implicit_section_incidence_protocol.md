# Implicit section-incidence operator protocol

## Question

Can the genus-two arity-four section family be queried against a known seed in
`p^o(1)` work without enumerating its `p^2` section parameters, and does that
compression provide enough coverage for individual-log descent?

## Frozen algebraic operator

For a target `T=(a,b)` and a candidate child `P=(x,y)`, define

`z_T(P) = (y+b)/(x-a)`

when `x != a`.  At the conjugate point `(a,-b)` with `b != 0`, use the regular
limit

`z_T(a,-b) = -f'(a)/(2*b)`.

The target itself is a pole and the Weierstrass case `b=0, x=a` has no finite
value.  A zero of the normalized section

`(y+b)/(x-a) + c*x + d`

satisfies `z_T(P)=-c*x-d`.  Therefore four distinct-abscissa seed points form
an accepted split section exactly when their transformed pairs `(x,z_T(P))`
lie on one affine line.  The frozen evaluator hashes the line determined by
every seed-point pair, then checks only line buckets containing four distinct
abscissae.  Its explicit state and field-operation count are `O(B^2)` for a
seed of `B` points; it does not scan `(c,d) in F_p^2`.

The exact control independently enumerates all normalized `(c,d)` sections,
then requires equality of relation sets for every affine target and every
retained height seed in `p=11,31,53,61`.  Tangent-limit relations and
Weierstrass targets are included, not discarded.

## Charged coverage calculation

The operator compresses a query, not the number of possible seed divisors.
There are at most `Theta(B^4)` distinct-abscissa four-words.  Their Abel sums
live in a genus-two Jacobian of size `Theta(p^2)`, so the frozen mixing
reference for a fixed target is

`lambda = Theta(B^4/p^2)`.

For `B=p^alpha`, constant or `p^-o(1)` success requires
`4*alpha-2 >= -o(1)`, hence `alpha >= 1/2-o(1)`.  Sparse seed-log linear
algebra then has the standard charged exponent `2*alpha >= 1-o(1)`.  This is
a capacity/mixing calculation, not an unconditional lower bound on correlated
curve relations.

## Frozen prediction and falsifier

Prediction: pair-line hashing exactly reproduces every accepted seed-contained
section while using `O(B^2)` query state.  It is a genuine implicit evaluator,
but a `p^o(1)` seed has capacity `p^{-2+o(1)}` and therefore cannot supply the
required individual-target success in the mixing model.

The route is promoted only if both conditions hold:

1. the implicit evaluator agrees with exhaustive sections on every target and
   seed panel; and
2. an exact algebraic correlation raises typical target coverage to
   `p^-o(1)` for `B=p^o(1)` without materializing a polynomial-size seed-log
   table.

Failure of condition 1 is an implementation defect.  Failure of condition 2
closes explicit small-seed collinearity as the missing end-to-end inverter,
while retaining the evaluator as a valid exact primitive.

## Sources checked

- `arity_four_height_control.py`, for the normalized section family and exact
  Jacobian replay.
- `arity_four_height_limit.md`, for the finite first-bridge cascades.
- `bootstrap_percolation_limit.md`, for the charged alternative-count barrier.
- `prime_field_subexponential.md`, for the end-to-end inversion and seed-log
  requirements.
- `research-kb` remains unavailable in this executor; repository prior work is
  the fallback source set.

## Scope and stop conditions

All fields are public toy primes.  The run is exhaustive and untimed.  It
makes no asymptotic independence theorem, performance claim, or faster-DLP
claim.  Stop on any mismatch with direct section enumeration.  If exactness
passes but the charged coverage exponent stays positive, record the bounded
primitive and move to an operator acting on a compressed large logged set or
a different decreasing invariant. [pcc:unverified]
