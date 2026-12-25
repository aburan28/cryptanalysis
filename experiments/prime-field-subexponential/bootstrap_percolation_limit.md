# Explicit relation bootstrap retains a polynomial charge

The arity-four section family gives many exact four-child rewrites, and some
finite fixtures close after only one or two relations cross the initial seed.
This note charges the relation supply needed for that cascade.  In the frozen
independent-child model, a seed of density `b` and `d` alternatives of arity
`k` per nonseed atom evolves by

`x_next = b + (1-b) * (1-(1-x^k)^d)`.

Writing `x=b*y` and `d=delta*b^(-(k-1))` at small `b` gives
`y=1+delta*y^k`.  The maximum of `(y-1)/y^k` is attained at
`y=k/(k-1)`, so the exact transition constant is

`delta_k = (k-1)^(k-1)/k^k`.

Consequently an explicit bootstrap from `B=p^alpha` known atoms needs
`p^((k-1)(1-alpha)-o(1))` alternatives for an on-demand root.  Materializing
those alternatives over the `Theta(p)` point universe costs exponent
`k-(k-1)alpha`; sparse linear algebra on the seed costs exponent `2*alpha`.
Balancing the last two terms gives

`alpha=k/(k+1)` and charged exponent `2k/(k+1)`.

For arity four the critical constant is `27/256`, and the best charged
balance is `alpha=4/5` with exponent `8/5`.  With a `p^o(1)` seed, root-only
generation has exponent three and a global explicit edge table has exponent
four.  A global cascade therefore does not make its setup free.
[pcc:unverified]

## Genus 2--7 comparison

The following rows set `k=g+2`, extrapolating the first nondegenerate
genus-two pattern only to expose the accounting trend.  They are not claims
that such relation families exist for every curve model.

| genus `g` | comparison arity `k` | optimal seed exponent | charged exponent |
| ---: | ---: | ---: | ---: |
| 2 | 4 | `4/5` | `8/5` |
| 3 | 5 | `5/6` | `5/3` |
| 4 | 6 | `6/7` | `12/7` |
| 5 | 7 | `7/8` | `7/4` |
| 6 | 8 | `8/9` | `16/9` |
| 7 | 9 | `9/10` | `9/5` |

Every exponent remains positive.  Increasing fixed arity drives the charged
exponent toward two rather than toward zero.  Growing arity is worse for an
explicit enumeration unless a separate compressed representation avoids the
listed charge.

## Exact finite calibration

The ledger feeds the measured mean arity-four relation count into the frozen
independence recursion and compares its least fixed point with the exact
curve-derived closure.

| `p` | atoms | mean alternatives | largest absolute error | first exact full closure `H` |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 18 | 9.889 | 0.667 | 2 |
| 31 | 38 | 51.789 | 0.842 | 2 |
| 53 | 50 | 74.520 | 0.880 | 7 |
| 61 | 67 | 170.776 | 0.910 | 3 |

At `p=53`, for example, the model predicts full closure already at `H=2`
while the exact closure remains the seed fraction `0.12`; exact full closure
does not occur until `H=7`.  At `p=61` the same model predicts full closure
at `H=2`, while the exact closure remains `0.0896` and then jumps to one at
`H=3`.  Thus the mean-field calculation describes a possible scale but not
the geometric first-bridge event.  The mismatch is retained, not fitted
away; it is further evidence that curve relations are highly correlated.
[pcc:unverified]

## Boundary and surviving obligation

This is an exact exponent identity inside a stated heuristic model, not an
unconditional lower bound for curve DLP.  It closes only explicit
fixed-arity bootstrap as a route to `p^o(1)` total work.  The precise escape
hatch is now constructive: exhibit an implicit algebraic relation operator
with `p^o(1)` representation and evaluation cost that supplies the effect of
`b^(-(k-1)+o(1))` alternatives without enumerating them or the `Theta(p)`
atom universe.  The operator must also expose enough information to compute
an individual logarithm, not merely certify that a global closure exists.
This missing construction is tracked explicitly in the
[implicit-relation-operator problem](../../problems/fixed-genus-implicit-relation-operator.md).

No such operator is provided here, and no faster DLP algorithm is claimed.
The end-to-end fixed-genus subexponential goal therefore remains open.
[pcc:unverified]
