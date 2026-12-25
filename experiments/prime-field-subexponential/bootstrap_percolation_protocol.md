# Relation-hypergraph bootstrap protocol

## Question

Can many cheap `k`-child rewrites bootstrap an individual degree-one target
from a `p^o(1)` seed without constructing the full `Theta(p)` table of point
logarithms?

## Frozen model

The degree-one universe has `Theta(p)` atoms.  Let the known seed contain
`B=p^alpha` atoms, so its density is `b=p^(alpha-1)`.  Give every nonseed atom
`d` independently mixed alternative relations, each with `k` children.  If a
fraction `x_t` is currently known, density evolution is

`x_(t+1) = b + (1-b) * (1 - (1-x_t^k)^d)`.

The least fixed point is obtained from `x_0=b`.  At small `b`, write
`x=b*y` and `d=delta*b^(-(k-1))`.  The small fixed point obeys

`y = 1 + delta*y^k`.

The maximum of `(y-1)/y^k` occurs at `y=k/(k-1)`, giving the critical constant

`delta_k = (k-1)^(k-1) / k^k`.

Thus escaping the small fixed point in this model requires

`d = Omega(b^(-(k-1))) = p^((k-1)(1-alpha)-o(1))`.

Record three charged exponents:

- root-only alternatives: `(k-1)(1-alpha)`;
- a global table on `Theta(p)` atoms: `k-(k-1)alpha`;
- sparse seed-log linear algebra: `2alpha`.

Balancing the latter two gives `alpha=k/(k+1)` and total exponent
`2k/(k+1)`.  This is a model calculation, not an unconditional lower bound.

## Exact finite calibration

Read the retained arity-four control.  For every field and height threshold,
use the measured average number of accepted split relations per target as
`d`, iterate the density recursion to its least fixed point, and compare the
predicted closure fraction with the exact curve-derived closure.  This checks
whether the independence model explains the observed first-bridge cascades;
disagreement is reported rather than fitted away.

## Frozen prediction and falsifier

Prediction: the model requires a positive power of `p` alternatives for every
fixed arity when `alpha=o(1)`.  Charging either root-only generation or global
edge construction therefore prevents `p^o(1)` total work.  Optimizing a global
table plus seed linear algebra retains exponent `2k/(k+1)>0`.

Falsifier: an algebraic relation family supplies the effect of
`d=b^(-(k-1)+o(1))` independent alternatives through a representation of
size and evaluation cost `p^o(1)`, without enumerating those alternatives or
the `Theta(p)` atom universe.  Such a compressed family is outside the model
and would become the next constructive obligation.

## Sources checked

- `arity_four_height_limit.md`, for the exact section family and finite
  closure cascades.
- `flat_descent_limit.md`, for constant-branching target and birthday scales.
- `prime_field_subexponential.md`, for the end-to-end seed-log and inversion
  requirements.
- The handbook density-evolution notes concern peeling sparse relation
  matrices after rows have been collected; they do not analyze recursive
  value bootstrap from a known seed.
- `research-kb` was attempted but no executable is installed.

## Scope and stop conditions

The independent-child law is an explicit heuristic model.  The critical
constant and exponent algebra are exact within that model; they do not rule
out correlated curve relations, compressed implicit edges, or a different
decreasing invariant.  No subexponential or performance claim is made.  Close
plain explicit bootstrap if all charged exponents stay positive; promote only
a concrete compressed relation representation meeting the falsifier.
[pcc:unverified]
