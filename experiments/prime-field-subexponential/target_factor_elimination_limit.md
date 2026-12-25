# Target conditioning shrinks one toy factor system, with no cost theorem

The [frozen protocol](target_factor_elimination_protocol.md) takes the
first admissible normalized degree-four target from the `p=31, B=15`
[parent factor census](compact_root_factor_selector_limit.md). The selected
target's negative Mumford class is `((30,30,1),(8,3))`; its split pool has
nine abscissae. The parent has 126 monic degree-four factors and 2,016
signed four-point choices. [pcc:unverified]

For this target write `f=v^2+uw` and normalize the section to
`F=b(y-v)-u(c+x)`. Its monic norm-root polynomial is

`U(b,c)=-(w*b^2-2*v*b*(c+x)-u*(c+x)^2)`.

The condition `U|G_split` becomes four polynomial remainder equations in
`b,c` over `F_31`. Their largest total degree is 12. Exact lexicographic
Groebner reduction gives the two-polynomial basis

`b+6c+6 = 0,    c^2-6c+5 = 0`.

It has two solutions in the normalized chart: `(b,c)=(19,1)` and `(26,5)`.
They select signed root tuples `(1,2,7,9)` with `y=(6,6,12,12)` and
`(1,2,16,28)` with `y=(6,25,7,7)`. Both replay to the requested Jacobian
class. The [raw output](target_factor_elimination.json) retains all four
remainder equations, the basis, and both signed solutions. A complete
`30*31=930`-pair field grid independently agreed on the remainder and
Groebner zero sets; the recovered signings exactly matched the parent
exhaustive census in this chart. A rerun matched the output byte-for-byte.
[pcc:unverified]

This is a positive **solution-count** observation: target conditioning
reduced 126 possible factors and 2,016 signings to two chart solutions on
this selected small target. It is not a work bound. The implementation used
general-purpose symbolic elimination and a full field-grid check; neither
is charged as a proposed `p^o(1)` algorithm. The high-degree input equations
could require large intermediate bases as the pool and section dimensions
grow. The chart also excludes solutions with leading `C` coefficient zero
or degenerate `B`, and the target was selected as the first admissible one,
not sampled from a uniform DLP workload.

The next substantive obligation is a family-uniform bound on constructing
and solving the target-conditioned remainder ideal at long-sum occupancy,
including all normalization charts, split-pool setup, relation extraction,
seed-log linear algebra, and verification. No such bound or faster generic
fixed-genus DLP algorithm is established. [pcc:unverified]
