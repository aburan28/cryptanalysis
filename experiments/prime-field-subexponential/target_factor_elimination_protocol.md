# Frozen target-conditioned factor elimination control

This follows the factor-selector census in stacked PR #3211. On its `p=31`,
`B=15`, `m=4` panel, scan stored factors and signings in order. Choose the
first signed four-point sum `S` for which `T=-S` has reduced Mumford `u` of
degree two, none of the four source abscissae is a root of `u`, and the
evaluation matrix for the target section has a one-dimensional kernel with
nonzero leading `C` coefficient and nonzero `B` coefficient. Normalize that
leading `C` coefficient to one. This fixes the first admissible target
without inspecting elimination results.

Write `f=v^2+uw` for `T=(u,v)`. In this chart the section is
`F=b(y-v)-u(c+x)` and its monic norm-root selector is
`U(b,c)=-(w b^2-2v b(c+x)-u(c+x)^2)`, of degree four in `x`.
The exact split pool polynomial is `G_split`. Build the four coefficients
of `G_split mod U(b,c)` by monic polynomial reduction, then compute their
lexicographic Groebner basis over `F_31`. Enumerate all `30*31` pairs
`b!=0,c` only as an independent finite truth-table check. For every
solution, recover all four roots and signed points, replay their Jacobian
sum, and compare the set of signings with the parent exhaustive census
restricted to this normalized chart. Keep the full symbolic equations,
basis, all solutions and failures in the result.

The hypothesis is narrow: target equations may reduce the number of
**solutions** far below the parent's 126 factors and 2,016 signings.
This does not imply low Groebner computation cost. A mismatch between
the remainder and basis zero sets, the recovered signed target, or the
parent chart signings falsifies the control. An exponent improvement would
require a family-uniform bound on construction and solving cost at
`m=Theta(log p/log B)` and `B=p^o(1)`; a small toy basis alone is not one.

Commit this protocol and script and pass the Git checkpoint gate before
running. Then run
`python3 experiments/prime-field-subexponential/target_factor_elimination.py > experiments/prime-field-subexponential/target_factor_elimination.json`
and replay byte-for-byte. This is untimed public toy arithmetic, with no
PCC or DLP speedup claim. [pcc:unverified]
