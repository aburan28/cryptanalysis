# Logarithmic-index periodic-EDS successor protocol

Protocol `EXP-PRIME-PERIODIC-EDS-20261220-V1`, frozen before implementation and outcomes. This is an
arithmetic and hardness-boundary successor to `EXP-PRIME-TORSION-MILLER-GAUGE-20261220-V1`.

## Question and primary source

Can the polynomial-in-`r` symbolic Miller instrument be replaced by the coordinate-only, logarithmic-index
perfectly periodic EDS construction of Lauter–Stange, and does the same normalization remain valid on the
compatible torsion lifts modulo `p^n`?

Primary source: Lauter–Stange, *The elliptic curve discrete logarithm problem and equivalent hard problems
for elliptic divisibility sequences*, arXiv:0803.0728, Theorems 6–8 and Problems 2–4. Shipsey's block method
(Theorem 7) evaluates a known-index term `W_t` in `O(log t)` field operations. The finite-field identity is

`phi([d]P) = phi(P)^(d^2-1) * W_(E,P)(d)`,

where `phi(Q)` is computable from `Q` without its multiplier. Therefore, for `Q=[d]P`,

`A_d = phi(Q-P)/phi(Q) = phi(P) * rho_d * (phi(P)^(-2))^d`, `rho_d=W_(d-1)/W_d`.

This is the K2 shape independently of the Miller implementation. Recovering unscaled `W_d` from `(P,Q)` is
EDS Association. Lauter–Stange's equivalence places the non-perfectly periodic case within their
subexponential ECDLP equivalence; a fast `A_d` is not a scalar-recovery algorithm.

## Fixed arithmetic and controls

Development: `E/F_7:y^2=x^3+3`, order 13, `P=(1,2)`. Frozen: `E/F_67:y^2=x^3+3x+5`, order 53, `P=(1,3)`.
The evaluator enumerates every nonzero target and passes only target coordinates to the periodic-value
routine. Known scalars remain auditor data. No PRNG or target sampling is used.

1. Implement a centered block containing `W(k-3),...,W(k+4)`. Doubling or doubling-plus-one must use only
   the odd/even EDS duplication identities and `W(2)` inversion. Test known-index `W_t` against the existing
   linear recurrence for every `t=0,...,2r+8` and for the frozen large indices used below. Include negative
   indices through `W(-t)=-W(t)`. A mutated intermediate block must be rejected by an independent recurrence
   and coordinate check.
2. At precision 1, set `E=p-1` and compute
   `Phi(R)=(W_(E,R)(E)/W_(E,R)(E+r))^(1/r^2)`, with the exponent inverted modulo `p-1`.
   For every `d=2,...,r-1`, compute `A_d=Phi(Q-P)/Phi(Q)` using only `P,Q` coordinates. Verify the displayed
   K2 identity against auditor-only `rho_d`; retain every mismatch.
3. Compare `A_d` and its fitted `c=Phi(P)`, `D=Phi(P)^(-2)` with the frozen Miller report's `U_d,c,D` at
   precision 1. Exact equality is an independent normalization control. A mismatch is retained and prevents
   a replacement claim until explained; it does not invalidate the separately checked periodic identity.
4. Higher-precision arm: for `n>1`, try the formally analogous unit-group exponent `E=p^(n-1)(p-1)` and the
   compatible torsion lifts, with `r^2` inverted modulo `E`. This is an explicit hypothesis, not a theorem
   imported from the finite-field paper. Verify every `A_d` against the auditor EDS ratio at the lifted `P`
   and against reduction modulo `p`. Any mismatch refutes this proposed local normalization; do not retune
   `E`, roots, or signs after outcomes.

The identity target `Q-P=O` at `d=1` is a declared exclusion. Wrong-candidate free-EDS gauge fitting and
scalar recovery are not rerun in this successor.

## Work accounting and decision

Count field/ring additions, multiplications, inversions, block doublings, root-exponentiation multiplications
and EDS evaluations. Charge `Phi(P)`, `Phi(Q)`, and `Phi(Q-P)` for a cold single target; panel caching is a
separate row. Compare the exact F67 finite-field periodic-value work with the frozen symbolic Miller stage
on identical targets. This is a stage-cost comparison in recorded units, not a wall-time benchmark.

- **Arithmetic pass:** all known-index block controls and finite-field identities pass, with two
  byte-identical reports. Record whether direct Miller normalization agrees.
- **Stage improvement:** the same finite-field values are produced with fewer counted operations than the
  symbolic Miller stage, including all setup. Report the exact ratio and retain the higher-precision result
  separately.
- **Higher-precision refutation:** any nondegenerate local-normalization mismatch; retain the first and all
  remaining mismatches.
- **ECDLP gate:** unchanged and explicit. A successor must recover unscaled EDS data or otherwise recover
  and replay the scalar with total coordinate-only work `o(sqrt(r))`. Passing periodic identities and lower
  instrument cost do not meet that gate.

Raw output goes to `raw/periodic-eds-p67/` and qualification to `raw/periodic-eds-qualification/` on NAS.
Update the combined report/SVG/PDF, existing lifting problem, and session log. Empirical claims remain
`[pcc:unverified]`.
