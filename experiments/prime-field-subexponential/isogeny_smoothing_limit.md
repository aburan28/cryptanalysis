# Isogeny-model smoothing cannot amplify away a fixed exponent

Let a target relation have success probability at most `p^-beta` on every
model visited in an isogeny class. Searching `M` models succeeds with
probability at most `M p^-beta` by the union bound; no independence assumption
is needed. If the graph has fixed branching bound `b` and search depth `h`,
then `M<=b^h` and the residual exponent is at least

`beta - h log_p(b)`.

For `h=o(log p)`, both the number of visited models and the degree of a
composition of fixed-degree isogenies are `p^o(1)`. The exponent improvement is
also only `o(1)`, so a polynomially rare relation event remains polynomially
rare. Cancelling a fixed `beta` requires

`h >= beta log(p)/log(b)`

and already visits `p^beta` models. If each edge has degree `d>1`, the
composite isogeny degree is then at least

`p^(beta log_b(d))`.

For the genus-two `(2,2)` graph, the 15 maximal isotropic subgroups give the
generous envelope `b=15`, while each edge has degree four. The ledger compares
depth `sqrt(log_2 p)` with the minimum depth needed to cancel relation
exponents `1/4`, `1/2`, and `1`.

This does not rule out a theorem that every isogeny class contains an
efficiently recognizable exceptional model with a fundamentally larger
decomposition probability. Such a theorem would be the new mechanism; blind
graph expansion alone cannot provide it. Rational isogenies also preserve the
Frobenius polynomial, group order, and embedding degree, so navigation cannot
repair the pairing obstruction. [pcc:unverified]
