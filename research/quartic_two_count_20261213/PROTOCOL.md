# Direct point counts, 2026-12-13

[pcc:unverified] PR #2754. Freeze before enumeration. For p in 3, 5, 7
and each a from 1 to p−1, count X⁴ + Y⁴ + aZ⁴ = 0 over degrees 1, 2
and 3 by exhaustive projective charts. All are smooth by the partial
derivatives. Enumerate the first monic root-free polynomial in base-p
coefficient order for degrees 2 and 3. Use no predicted counts as inputs.

Test the cube criterion in #2742 for every integer trace in the Hasse
interval. Compare decisions against all seven coefficients reconstructed
from all three counts by Newton identities and reciprocity. Require at
least one match and one genuinely noncube row. Retain every row. Include
invalid counts, singular input, incorrect trace and third-count mutation
controls. Treat arithmetic agreement separately from count provenance.
No large-field conclusion. Stop and record discrepancies before revision.
