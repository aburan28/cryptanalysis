# Coleman–Lie elliptic-net gauge protocol

Protocol `EXP-PRIME-LIE-COLEMAN-GAUGE-20261220-V1`, frozen before outcomes. This tests a composite of formal
Lie-group saturation, single and iterated Coleman integrals, and the elliptic-net zero-lattice interpretation
of ECDLP. The owner-excluded Boolean tensor paper is not involved.

## Mechanism and identifiability question

On a non-anomalous prime-field curve, lift G and Q independently to Z_p and multiply by the subgroup order N
to enter the formal Lie group. Test whether single-log ratios or length-two Coleman ratios recover the scalar
slope of the elliptic-net zero lattice `{(a,b): a+bd=0 mod N}`. Independently test the lift-discrepancy gauge

`log([N]Q~) = e log([N]G~) + N log(T_e)`.

For every candidate e, an unconstrained formal T_e may make this equation hold. If so, local Lie/Coleman data
alone cannot identify e; higher iterated functionals of the same one-dimensional formal coordinate do not
remove that freedom. A useful algorithm needs a gauge-breaking global/torsion relation.

## Fixed input and controls

Public curve E/F_67: y^2=x^3+3x+5, prime subgroup order 53, generator (1,3). Independent Hensel lifts at
precision 6, holomorphic/iterated series through 8 terms. The evaluator generates every d=1,...,52, hides the
scalar from the ratio/recovery routine and passes only target coordinates. Exact finite-field `[x]G=Q` replay
decides every claimed linear or quadratic recovery.

Known-scalar formal-group positive controls use d=5 on `[N]G~`: the single-log ratio must equal 5 and the
iterated-Coleman ratio must equal 25 modulo 67. These validate series/ratio arithmetic only and are not ECDLP
recoveries. Failure makes the report unresolved.

For each target and every candidate e=1,...,52, solve explicitly for the free formal correction and verify
the gauge equation modulo 67^6. Retain the number of fitting wrong candidates. A failure of this algebraic
control is an implementation error, not evidence of scalar identification.

## Outputs and decision

Record per-target coordinates, evaluator-only scalar, valuations, linear/quadratic candidates and replay,
errors, and gauge counts. Aggregate all targets. Two invocations must be byte-identical. No wall-time test,
paid job or external pod is used.

- Positive mechanism signal: independently replayed recovery on all 52 targets after the formal controls pass,
  with a separate polylogarithmic/full-cost derivation before any sub-rho claim.
- Bounded negative: no verified nontrivial recovery and every wrong candidate remains gauge-consistent.
  `[pcc:unverified]`
- Any other outcome is investigated without claiming absence or security. Random-looking isolated hits do not
  establish an algorithm.

A canonical/torsion or global dependent lift could break the gauge, but must be supplied explicitly and its
construction cost charged. Complex elliptic logarithms and Mazur–Tate heights have the same requirement for
arbitrary lifts; they are not assumed to solve it.

Raw reports go to `raw/lie-coleman-p67/` with source/input hashes and tests on NAS. Update the combined visual
report and name any obstruction in the existing lifting problem record.
