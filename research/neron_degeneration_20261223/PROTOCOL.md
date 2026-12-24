# Auxiliary-prime nodal degeneration protocol

Protocol `EXP-NERON-NODAL-20261223-V1`, frozen before implementation and certificate outcomes. Every result is
`[pcc:unverified]`. This is public toy-curve research; no production target, randomized experiment, wall-time
benchmark, or finite-field-DLP success claim is in scope.

## Question and exact hypotheses

Can one global integral Weierstrass model carry an order-`r` subgroup from a good source fibre to the smooth
locus of a nodal special fibre at a distinct auxiliary prime, with exact forward, inverse, order and replay
certificates? The induced route is

`<P> -> <P~> subset E(Q) -> N^0(F_ell) -> G_m(F_ell)`.

The source reduction must be good, the auxiliary reduction must be nodal multiplicative, the global generator
must have exact order `r`, and every source point must be the reduction of its selected global torsion section.
A numerical divisibility condition or an abstract embedding of `C_r` is insufficient without these compatible
sections.

For split multiplicative reduction, the destination torus has order `ell-1`; injectivity on `C_r` requires the
image of the generator to have exact order `r`, which in particular implies `r | ell-1`. For nonsplit
multiplicative reduction the norm-one torus has order `ell+1`; for an `I_n` fibre the component group is
`Z/n`. Only the split `I_1` case is admitted to the positive certificate here. Good reduction at the source
prime is never replaced by singular reduction at that same prime.

## Frozen positive model and public inputs

- Global curve `E/Q: y^2 - y = x^3 - x^2`, in generalized Weierstrass coefficients
  `(a1,a2,a3,a4,a6) = (0,-1,-1,0,0)`.
- Global generator `P~ = (0,0)`, candidate subgroup order `r=5`.
- Source prime `p=5`; the source generator is `P=(0,0)` on the reduction of the same equation.
- Auxiliary prime `ell=11`, distinct from `p`. The model must certify `Delta=-11`, `c4=16`, good reduction at
  `5`, and split multiplicative `I_1` reduction at `11`.
- The source group must be enumerated completely and have exactly five points. The five global multiples must
  be computed exactly over `Q`, certified to have exact order five, and their reductions must exhaust the
  source group.
- The special-fibre node, translated cubic, tangent cone, and distinct rational tangent slopes are computed
  from the frozen equation. If `t=Y/X` in node-centred coordinates and the tangent slopes are `s1,s2`, the
  candidate torus coordinate is `u=(t-s1)/(t-s2)`, with `u(O)=1`. Its inverse is
  `t=(s1-u*s2)/(1-u)` for `u != 1`, followed by the residual intersection of `Y=tX` with the translated
  cubic. These formulas are accepted only after exact round-trip and chord/tangent homomorphism checks.

The evaluator enumerates `d=1,2,3,4`, retains `(d,Q=[d]P)` in evaluator custody, and passes only `(E(F_5),P,Q)`
to target transfer. Transfer may inspect the public global model and precomputed unlabeled section reductions;
the selected section index is discarded. Destination solving receives only `(u(P),u(Q~),r,ell)`. Recovery is
accepted only after independent `[d]P=Q` replay on the source curve. Every target and every ordered pair of
subgroup elements is included, with no exclusions.

## Frozen bounded obstruction family

The following public source controls are retained separately:

1. `E/F_7: y^2=x^3+3`, `r=13`, `P=(1,2)`.
2. `E/F_67: y^2=x^3+3x+5`, `r=53`, `P=(1,3)`.

For a Néron-induced route through a **global rational `r`-torsion section on an elliptic curve over `Q`**,
Mazur's torsion theorem restricts a cyclic rational torsion subgroup to orders `1..10` or `12`. Thus the
required compatible global section does not exist for these two controls. This is a proved obstruction
`[pcc:unverified]` for exactly that rational-global-section family. It does not assert nonexistence over number fields, function
fields, non-Tate global constructions with additional structure, or unrelated abstract homomorphisms.

## Exact arithmetic and certificates

The Rust implementation must provide:

- exact rational generalized-Weierstrass addition, negation, scalar multiplication, discriminant and `c4`;
- exact finite-field generalized-Weierstrass arithmetic, with singular inputs rejected from the smooth-locus
  group operation;
- explicit node and tangent-cone certification, split-torus forward and inverse parametrization, and rejection
  of cuspidal/nonsplit or malformed inputs by this split-only implementation;
- global exact-order and source-exhaustion certificates;
- all-pairs homomorphism certificates comparing independent chord/tangent addition with torus multiplication;
- inverse-parametrization round trips and generator/image order certificates;
- coordinate-only target transfer, bounded destination logarithm replay, source scalar replay, and negative
  mutations for wrong coordinates, wrong torus targets and singular points.

The inverse parametrization is the requested dual/return certificate at the nodal cubic. Degeneration is not an
elliptic-curve isogeny, so no Velu-style dual is asserted.

## Frozen work accounting

Use deterministic diagnostic operation counts, not timings. Report four exclusive ledgers:

1. **Model construction:** exact global group operations, discriminant/invariant checks, source-point
   enumeration, node/tangent certification and construction of the global section table.
2. **Transport:** source-coordinate comparisons, special-fibre reductions and torus-coordinate evaluations,
   including rejected candidates and all inverse/homomorphism certification work when invoked.
3. **Destination solving:** torus multiplications and comparisons used by the bounded destination logarithm,
   plus its power replay. This remains ordinary finite-field DLP work and is never promoted to a new attack.
4. **Return:** source scalar multiplication, coordinate replay and final equality checks.

Each ledger records rational group operations, finite group operations, field multiplications, field inversions
and equality/certificate checks as applicable; zero is explicit. Setup is reported separately from per-target
transport/destination/return and included in the cold total. No omitted phase may be treated as free.

The coordinate transfer is expected to require a bounded section-table scan. Consequently even a successful
certificate does not establish a complexity improvement `[pcc:unverified]`. Escalation would require a coordinate-only transfer
and exact recovery with derived total cost `o(sqrt(r))`, a non-circular destination mechanism, and a successor
same-target Pollard-rho protocol. None is authorized by a certificate alone.

## Determinism, outputs and decision

There is no PRNG, target sampling, search seed or randomized algebra. `SEEDS.json` fixes this no-randomness
design. `INPUTS.json` freezes the curve, primes, generator, target set and formulas above. Two complete
certificate invocations must produce byte-identical deterministic mathematical payloads.

- **Map certified:** every positive-model and all-target certificate passes. Report the exact map and all four
  cost ledgers, while retaining the finite-field-DLP and section-scan limitations.
- **Implementation unresolved:** any arithmetic, inverse, homomorphism, order or replay control fails.
- **Bounded rational-section obstruction:** the two `r=13,53` controls are covered by the stated Mazur argument;
  number-field and other global models remain open.

Outputs are a source-linked report, SVG schematic and PDF. The session log records the T-948 reservation of
`docs/ACTIVE.md`, prior-art fallback and any inherited gate failures without editing frozen evidence.

## Sources checked

- `crypto-autoresearcher:knowledge/literature/KN-LIT-7627.md` (Bosch–Lutkebohmert–Raynaud, *Neron Models*).
- `crypto-autoresearcher:knowledge/techniques/KN-TECH-6a2ef9.md`, nodal smooth-locus/order audit requirements.
- `crypto-autoresearcher:knowledge/techniques/KN-TECH-6ead00.md`, prior nodal-to-finite-field taxonomy.
- `crypto-autoresearcher:knowledge/leads/ecdlp/transfer/LEAD-TRF-padic-canonical-section.yaml` and
  `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-padic-jet-canonical-lift.yaml`.
- `cryptanalysis:docs/ecdlp-surfaces/LEAD-neron-tate-modular-residues-20261216.md` and the newest session log.
- Mazur, *Rational isogenies of prime degree*, Inventiones 45 (1978), rational torsion classification as stated
  above; the finite arithmetic certificates here do not depend on an external computation.

The atlas wrapper failed because `orchestration` and `orchestration/research-priority.yaml` are absent; its
primary rows were read directly. The research-kb executable is unavailable, so no novelty or absence claim is
based on either failed query.

## Amendment 01 — instrumented field-operation correction (2026-12-24)

Independent review of PR#3415 found that rational-coordinate reduction, generator-order exponentiation and
negation were not fully charged. The mathematical inputs, maps, custody and decision rules are unchanged. Schema
`neron-nodal-certificate/v2` instruments every finite-field multiplication and inversion through `StageCost`,
including on-curve/invariant/node/tangent certificate arithmetic and all 50 affine reductions. The order-five
power replay is charged by actual exponentiation, and global/finite negations increment their group ledgers.
Unit controls independently reconcile 50 two-coordinate reductions to100 multiplications/100 inversions, the order power to
three multiplications, negation counters, and the cold sum of all four stages.

The v1 certificate files and their reported hash are preserved unchanged as superseded accounting evidence.
New `CERTIFICATE-v2.json` and `CERTIFICATE-v2.replay.json` contain the corrected actual instrumented totals.
`[pcc:unverified]`
