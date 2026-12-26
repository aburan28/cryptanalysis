# Arity-four coordinate-height descent protocol

## Question

The genus-two arity-three control is exactly degenerate.  Does the first
nondegenerate rewrite preferentially express a degree-one target in terms of
strictly smaller-coordinate degree-one points, strongly enough to create a
recursive descent?

## Exact section family

Use the public genus-two curve

`C: y^2 = x^5 + 16*x^4 + 20*x^3 + 14*x^2 + 12*x + 4`

over `F_p`, for `p` in `{11,31,53,61}`, with its rational Weierstrass point at
infinity.  For each affine target `T=(a,b)`, Riemann--Roch gives the
three-dimensional space `L(T+3*infinity)`.  Its nondegenerate projective
sections have the unique normalization

`s_(c,d) = (y+b)/(x-a) + c*x + d`,  `(c,d) in F_p^2`.

The zeros satisfy

`y = -b - (x-a)(c*x+d)`.

After substituting into the curve equation, divide the resulting polynomial
exactly by `x-a`.  Accept a section only when the monic quotient is a
squarefree quartic with four distinct roots in `F_p`.  Reconstruct all four
points and require their exact Jacobian sum to equal `[T-infinity]`.  Sections
with zero coefficient on `(y+b)/(x-a)` contain only target reuse and a
hyperelliptic fiber and are excluded by the normalization.

## Height and recursive closure

For an abscissa represented in `[0,p)`, set `h(x)=min(x,p-x)`.  Enumerate all
`p^2` normalized sections for every rational affine target and record:

- the minimum possible maximum child height;
- whether all four children can have height strictly below the target;
- every accepted four-child relation, for an exact least-fixed-point closure.

For every seed threshold `H=1,...,floor(p/2)`, start with all rational points
whose abscissa height is at most `H`.  Repeatedly add a target when one of its
accepted relations has all four children already present.  Record the closure
size and the first threshold that generates every rational point.

The exact capacity reference at threshold `H` is the number of unordered
four-point choices with distinct abscissae, divided by `#J(F_p)`.  The matched
mixing reference for a fixed group target is `1-exp(-capacity_load)`.  It is a
comparison model, not a distribution theorem.

## Frozen prediction and falsifier

Prediction: arity four creates genuine relations, but the least seed height
for full recursive closure remains on the fixed-arity scale `Theta(sqrt(p))`.
Strict contraction may hold for large-height targets, but the recursion stalls
at a field-size-dependent floor rather than reaching a `p^o(1)` base.

Falsifier: on both independent larger fixtures (`p=53,61`), every rational
point lies in the least recursive closure from a seed threshold below
`0.5*sqrt(p)`.  Such an outcome promotes the height graph to larger primes and
requires an explicit asymptotic explanation before rejection.

## Sources checked

- `small_coordinate_descent_limit.md`, which closes arity three and leaves
  growing arity open.
- `prime_field_subexponential.md`, for the complete fixed-genus inversion
  requirement and the `L_p(1/2)` endpoint scale.
- `interpolation_projection_control.py` and related notes, which study a
  different section-signing representation and do not test this target-point
  height closure.
- Repository search found no existing `L(T+3*infinity)` arity-four control.
- The `research-kb` CLI fallback was attempted but no executable is installed
  in this environment.

## Scope and stop conditions

The run is deterministic, exhaustive on the four stated fields, untimed, and
uses only public toy inputs.  A finite height pattern is not an asymptotic
algorithm.  If the frozen falsifier fails, close coordinate height as a
self-similar arity-four invariant and retain growing-arity circuit inversion
as the open route.  If it passes, do not claim a faster DLP: first reproduce
on larger primes, prove the contraction law, charge relation discovery and
linear algebra, and verify the final logarithm. [pcc:unverified]
