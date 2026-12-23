# Amendment 06 — exact tautology-lattice quotient

Frozen after the first F7 report and first F67 invocation exposed a classification defect, before their corrected
replays. The initial classifier marked `[1,1,1,1]` and `[1,-1,1,-1]` as residual even when the four points were
`G,Q,-G,-Q`; those relations are entirely negation closure. It also counted multiple representatives of the same
negation quotient as independent residual relations. `[pcc:unverified]`

The corrected instrument constructs an exact rational row-reduced tautology basis from every inverse-point pair,
every certified three-point line relation and every certified effective degree-six conic relation. Each candidate
is reduced modulo that basis. Zero vectors are classified as negation/line/conic/known-sum closure. Nonzero residual
quotient vectors are deduplicated exactly, and their original coefficients remain attached to the modular source
certificate. The quotient vector is serialized for audit. Direct torsion and forced `Q=+/-G` handling are unchanged.

This correction changes only relation quotienting and independence accounting. Exact global certificates, numerical
height proposal rules, coordinate-only recovery, full auxiliary-log RREF, resource limits and success/kill gates are
unchanged. Earlier raw reports remain preserved as superseded-instrument evidence; corrected runs use new paths and
the report states the correction explicitly.
