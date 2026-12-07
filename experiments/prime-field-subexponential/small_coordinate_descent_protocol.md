# Small-coordinate long-sum descent protocol

## Question

Can least-residue coordinate height provide the decreasing invariant missing
from degree-one-to-degree-one descent over a growing prime field?

The already-tested two-variable Coppersmith/Semaev proposal is not repeated.
Its recorded Jochemsz--May reach is below the factor-base exponent required by
the prime-field relation yield.  This control instead separates two cases:

1. fixed-arity rewrites, where a small-coordinate set would need an unexpected
   bias under Jacobian addition to contract recursively; and
2. growing-arity rewrites, where counting permits a subexponential base but a
   complete bounded-degree small-root circuit inverter is still required.

## Frozen exact control

Use the existing public genus-two curve

`y^2 = x^5 + 16*x^4 + 20*x^3 + 14*x^2 + 12*x + 4`

over `F_p` for `p` in `{11, 31, 53, 61}`.  For a rational affine point let
`h(x) = min(x, p-x)`.  At every integer threshold `1 <= H <= floor(p/2)`,
enumerate all unordered triples of rational points with pairwise distinct
abscissae and `h(x) <= H`.  Add the corresponding divisor classes exactly in
the Jacobian and count which degree-one target classes are reached.  Report
coverage separately for targets outside the child set so that the tautology
`T = T + P - P` cannot look like contraction.

The matched mixing reference is

`1 - exp(-M / #J(F_p))`,

where `M` is the exact number of admitted triples.  It is a reference model,
not a theorem about the interval set.  The run is exhaustive, deterministic,
untimed, and contains no hidden target or scalar.

Prediction: outside-base coverage becomes substantial only when the admitted
triple load `M/#J` is constant scale.  A stable coverage excess of at least
two over the mixing reference while `M/#J <= 0.1` on both independent larger
fixtures (`p=53,61`) falsifies this prediction and promotes coordinate-height
contraction to a larger-field test.

## Frozen asymptotic ledger

For fixed genus `g` and a degree-one base of size `B=p^alpha`, length-`k`
words number at most `B^k`.  Positive-density coverage of a group of size
`p^(g+o(1))` therefore requires `k*alpha >= g-o(1)`, independently of a
solver.  Record this capacity floor for genera 2--7 and arities 3, 4, 8, 16.

Also set

`alpha = sqrt(log log p / log p)` and `k = ceil(g/alpha)`.

This is the natural `L_p(1/2)` endpoint scale.  Record the `p`-exponents of
hypothetical solver costs `exp(k)`, `exp(k^2)`, and `exp(k^3)`.  These are
complexity requirements, not claims that such solvers exist.  The lane stays
open only if it can supply a complete inverter with success `p^-o(1)` and
cost `exp(O(k^2))` (or better) on the underdetermined modular addition
circuit; capacity alone is not an algorithm.

## Sources checked

- `prime_field_subexponential.md`, especially the fixed-genus inversion
  reduction and its open Macaulay solving-degree condition.
- `flat_descent_limit.md`, which leaves a genuinely decreasing invariant open.
- `research/handbook-ff-ic-ideas-20261103/pool.json`, item P8-6, marked
  tried-closed for the two-variable Semaev small-root construction.
- `research/sat-pdp-leads-20261118/README.md`, which records prime-field S3
  reach at most `1/6` against a need of `1/2` in that normalization.
- Repository `research-kb` fallback was attempted but no executable is
  installed in this environment.

## Stop and claim limits

The finite census can reject or motivate this coordinate choice; it cannot
prove an asymptotic distribution.  The capacity inequality is exact up to the
usual `#J=p^(g+o(1))` fixed-genus estimate, but it is not a solver lower bound.
No subexponential algorithm is claimed unless the growing-arity inverter,
relation collection, linear algebra, and target verification are all supplied
and charged. [pcc:unverified]
