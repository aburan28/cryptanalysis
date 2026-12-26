# Compact scalar progressions have small fixed sumsets

One proposed way to avoid a table of point logarithms is to use a large set
whose logarithms follow from a few known group generators. Let `H` be an
abelian group, let `A_0,A_1,...,A_d` have known logarithms in the target
subgroup, and set

`S = { A_0 + n_1 A_1 + ... + n_d A_d : 0 <= n_i < L_i }`.

The description has `d+1` group elements and `d` bounds, while the parameter
grid has `M=prod_i L_i` entries. The map from parameters to points need not be
injective. A supplied parameter tuple gives the point's logarithm as the
same linear combination of the seed logs. Recovering a tuple from an
unlabelled point is a separate inversion task.

For a genus-`g>=2` Jacobian, a group element in this grid is generally not
the class of one rational curve point. The arity-four section evaluator needs
four such degree-one point classes. Intersecting the grid with the Abel image
can only shrink its sumset and preserves the bound below, but finding a large
intersection is an additional sourcing obligation. The finite section
controls do not construct such a progression inside the curve image.
[pcc:unverified]

## Exact sumset bound

For fixed arity `k`, adding `k` members of `S` gives a coefficient of `A_i`
between zero and `k(L_i-1)` and the fixed term `k A_0`. Therefore

`|kS| <= prod_i (k(L_i-1)+1) <= k^d M`.

This holds even when the group has torsion or the grid map collides. If every
nontrivial side has `L_i >= 2`, then `d <= log_2 M`, giving
`|kS| <= M^(1+log_2 k)`. For a fixed known offset `C` and a uniform target
`U` in a subgroup of order `r`, translation preserves this count, so

`Pr[U in C+kS] <= min(1,k^d M/r)`.

The bound needs neither random mixing nor independence of curve sections.
[pcc:unverified]

For the arity-four genus-two query, a rank-one interval of `M` known multiples
has `|4S| <= 4M-3`, despite its `M^4` formal four-words. Even a grid with
`M=p^o(1)` and growing rank has `|4S|=p^o(1)`. When the target is uniform in
a subgroup of order `p^(g+o(1))` for fixed `g>=2`, its success probability is
at most `p^(-g+o(1))`. A grid with `M=p^alpha` cannot reach a constant
fraction through this bound unless `alpha >= g/3` at arity four; fixed rank
requires `M=p^(g-o(1))` up to `4^d`. These are necessary size conditions,
not attainable algorithms. [pcc:unverified]

The argument covers generalized arithmetic progressions built from known
group generators. It does not cover an algebraic point set whose fourfold
sumset grows rapidly, a target-dependent set, or a compressed functional
that assigns logs without a scalar parameter tuple. It does not bound the
finite controls conditioned on degree-one curve targets. The next question
is whether a compact logged set can have a large fourfold sumset and an
efficient target relation extractor and log evaluator. [pcc:unverified]

Sources checked: `implicit_section_incidence_limit.md`,
`bootstrap_percolation_limit.md`, and `prime_field_subexponential.md` in this
repository. The shared research KB executable was unavailable on this host.
