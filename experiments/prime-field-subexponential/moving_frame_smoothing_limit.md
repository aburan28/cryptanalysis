# Moving frames make targets smooth only in unlogged bases

For a coordinate change `tau` and a factor base `F`, membership is covariant:

`tau(T) subset tau(F)  iff  T subset F`.

Therefore transporting a precomputed log table together with the curve cannot
change whether a target divisor is smooth. Holding a displayed factor base
fixed while choosing `tau` adaptively can change membership, but the relevant
source base is then `tau^-1(F)`, whose atoms depend on the target and have no
precomputed logarithms.

This distinction is especially sharp for low-genus hyperelliptic divisors.
`PGL_2` is three-transitive on the projective line. A moving frame can send the
two abscissae of a split genus-two divisor, or the three abscissae of a split
genus-three divisor, to fixed displayed positions. This proves coordinate
smoothness but creates a separate pullback base for each target. Computing the
logs of those target atoms is the original DLP decomposition problem, not a
free relation.

The exact control works over `F_31` with a four-abscissa logged base. It
exhausts all 465 unordered pairs and 4,495 unordered triples. The prediction is
that adaptive frames hit the fixed displayed base for every target and create
one target-dependent pullback base per target. Co-transforming the logged base
must preserve exactly the original `C(4,2)=6` pair hits and `C(4,3)=4` triple
hits. A mismatch would falsify the implementation or the covariance claim.

Actual curve points add square-root signs and branch constraints but cannot
invalidate the covariance identity. Curve automorphisms are the only frames
that may transport extra algebraic structure without changing the abstract
instance; the isogeny structural ledger already bounds that finite symmetry
route on generic absolutely simple inputs. [pcc:unverified]
