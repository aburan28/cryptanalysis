# Frozen compact root-factor selector control

The proposed witness is a monic degree-`m` polynomial `U` whose roots are
chosen split abscissae from a compactly described large set. A signed
degree-`m` divisor is then given by one square-root choice over each root.
For a multiplicative subgroup `H` of order `B` in `F_p^*`, every such `U`
divides `X^B-1`. Let `G_split` be the product of `X-x` over subgroup elements
with rational curve fibers. The exact admissibility condition is `U|G_split`;
`U|X^B-1` is a weaker compact prefilter. The target class is checked by
direct Jacobian addition. This is a new coefficient encoding of the same
long-sum inversion problem, not an inverter.

Freeze the public genus-two quintic in `toy_jacobian.py`. Use precisely
`(p,B)=(31,15),(53,26),(61,20)`, the smallest integer of exact order `B`
as subgroup generator, and `m=2,3,4` whenever the split pool has at least
`m` abscissae. Enumerate every monic `U` formed from a distinct `m`-subset
of split roots and every rational `y` signing, retaining all factor and
target rows. Check both polynomial divisibilities directly. Enumerate the
toy Jacobian to report target coverage. Charge one `U` test against each
of `G_split` and `X^B-1`, plus `m` Jacobian additions per signing. No random
sampling or timed benchmark is involved.

Hypothesis: coefficient witnesses use only `m` coefficients, but the full
coordinate algebra of degree-`m` factors of a squarefree split polynomial
of degree `s` has dimension `binom(s,m)`. Its points are the factor subsets;
target conditioning may reduce the answer set but does not supply a way to
find that answer without materializing the factor algebra. A mismatch between
the factor count and `binom(s,m)`, either divisibility check, or direct group
sum falsifies this control. If a target-conditioned solver uses
`p^o(1)` total work at the intended occupancy without enumerating the full
factor algebra, that would advance the candidate; this script does not
implement or claim such a solver.

Before running, commit this protocol and source, push them, and pass
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate`. Then run
`python3 experiments/prime-field-subexponential/compact_root_factor_selector.py > experiments/prime-field-subexponential/compact_root_factor_selector.json`.
Replay byte-for-byte. Report every factor and signing, charged enumeration
counts, target coverage, and the exact asymptotic limit of full factor
algebra methods. No PCC claim or faster-DLP claim. [pcc:unverified]
