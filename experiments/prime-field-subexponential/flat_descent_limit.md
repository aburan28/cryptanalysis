# Recursive degree-one rewrites are not a descent

The moving-frame construction can replace a target by a relation involving a
small target-dependent set of rational points. Without their logarithms, one
might recursively apply the same construction to each point. Every unresolved
object is still a degree-one point, however: divisor degree, field degree, and
the size of its ambient rational-point universe do not decrease. There is no
descent parameter.

If one rewrite exposes at most `g` new atoms, a tree of depth `h` visits at
most `O(g^h)` atoms. For `h=o(log p)` this is `p^o(1)`. Under the ordinary
mixing model in a `Theta(p)`-point universe, its chance of reaching any fixed
seed set remains `p^(-1+o(1))`. A birthday cycle first appears after about
`p^(1/2)` visited atoms, and coverage requires `Theta(p)`.

The executable ledger records the depth-`sqrt(log_2 p)` frontier plus the
birthday and full-coverage depths for genera two through seven and base-field
sizes 128--4096 bits. The mixing interpretation is a model, not a lower bound:
an algebraically structured recursion with a new monotone invariant could
behave differently. Merely reapplying target-adaptive moving frames supplies
no such invariant, so it is a flat relation-hypergraph search rather than an
individual-logarithm descent. [pcc:unverified]
