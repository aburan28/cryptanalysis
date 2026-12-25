# Kummer merge incidence

The Kummer quotient `J/{+1,-1}` has an exact two-valued addition
correspondence: Kummer images of `P` and `Q` determine the unordered pair of
Kummer images of `P+Q` and `P-Q`. This supplies constant forward ambiguity at
full Kummer resolution, but full resolution has about `N/2` labels on a
prime-order component of size `N`. Wagner lists have length much smaller than
`N`, so almost every full-resolution label is absent from a list.

A useful coarse level needs more than low forward ambiguity. For `B` balanced
labels, let `A` be the maximum number of output labels compatible with one
input-label pair, and let `D` be the maximum number of input-label pairs
compatible with one output label. A list with `L` uniformly distributed
elements has about

`D (L/B)^2`

candidate element pairs for a requested output label. The quotient-like regime
is therefore `A=O(1)`, `D=O(B)`, with `B` comparable to the intended list
length and with the reverse neighbors efficiently enumerable. Full Kummer
equality has the first two properties but not the required granularity.

The finite control exhausts the order-179 subgroup. It compares full scalar
Kummer orbits, oracle scalar and Kummer intervals, a balanced random labeling,
and negation-invariant Mumford `u` coefficient buckets at `B=8,16`. The
prediction is that full Kummer equality has `A<=2,D<=2B` at `B=90`; oracle
intervals keep constant-scale incidence after coarsening; and natural Mumford
buckets have `A` comparable to `B` and `D` comparable to `B^2`. The prediction
is falsified if a natural family has both `A<=4` and `D/B<=4` at 8 and 16
buckets. This is an exact finite census, not an asymptotic lower bound.
