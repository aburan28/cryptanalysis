# Number-field Néron degeneration protocol

Protocol `EXP-NF-NERON-20261225-V1`, frozen before implementation and search outcomes. Every research result is
`[pcc:unverified]`. This is a deterministic public toy-curve study; there is no production target, benchmark,
PCC ledger claim, or performance claim.

## Question and acceptance criteria

Can an explicit elliptic curve over a quadratic field carry a global order-13 section, good ordinary reduction at
one split prime, and split nodal multiplicative `I_1` reduction at a distinct split prime, with an exact
subgroup-preserving map to the split torus? The required route is

`<P~> subset E(K) -> E(F_p)` and `<P~> -> E^ns(F_ell) -> G_m(F_ell)`.

A positive result requires exact number-field point arithmetic; global exact order; both prime ideals and residue
maps; source good and ordinary certificates; auxiliary discriminant valuation one, unit `c4`, node, split tangent
cone, forward/inverse torus maps; all-pairs homomorphism checks; unique coordinate-only section selection;
destination finite-field DLP disclosure; and independent source replay for every nonzero target scalar. Literature
existence alone is not a map certificate.

If no member passes, report the exact bounded search space and the failed compatibility conditions. A bounded
null is not a nonexistence theorem outside that space.

## Literature-derived bounded family

Kamienny--Najman and Najman's explicit formula use

`X_1(13): s^2 = t^6 - 2t^5 + t^4 - 2t^3 + 6t^2 - 4t + 1`

and, for `P~=(0,0)`,

`E_t: y^2 + a*x*y + c*y = x^3 + b*x^2`,

where

`a = ((t-1)^2*(t^2+t-1)*s - t^7 + 2t^6 + 3t^5 - 2t^4 - 5t^3 + 9t^2 - 5t + 1)/2`,

`b = t*(t-1)^2*((t^5+2t^4-5t^2+4t-1)*s - t^8 - t^7 + 4t^6 + 2t^5 + t^4 - 13t^3 + 14t^2 - 6t + 1)/2`,

`c = t^5*b`.

The frozen candidate parameters are all reduced `t=m/n` with `-4 <= m <= 4`, `1 <= n <= 4`, `gcd(|m|,n)=1`,
and `t not in {0,1}`. Reject a parameter if `s` is rational, if the squarefree quadratic part is `1`, or if `E_t`
is singular. Represent the field uniquely as `K=Q(sqrt(D))` with squarefree nonunit integer `D`, and convert `s`
to `q*sqrt(D)` exactly. The provenance example `t=2`, `D=17` is included by this rule.

Kamienny's quadratic prime-torsion bound excludes order 53 over every quadratic field. No degree-25-or-higher
53-torsion construction is admitted to this bounded successor.

## Frozen prime and reduction rules

For every retained parameter, enumerate rational primes `3 <= p <= 97` as possible sources and
`3 <= ell <= 199` as possible auxiliary primes. A rational prime is admitted only when split in `K`, certified by a
nonzero square root `w` of `D` modulo the prime. The two prime ideals are represented by the two residue maps
`sqrt(D) |-> w` and `sqrt(D) |-> -w`. Non-split and ramified primes are rejected by this implementation and retained
as controls, not silently treated as degree-one residue fields.

The source must be distinct from the auxiliary rational prime, have good reduction, and be ordinary. Ordinary is
certified by complete point enumeration and nonzero trace modulo `p`. The global order-13 subgroup must reduce
injectively to 13 distinct smooth source points. Exhaustion of the whole source curve is not required; membership
and replay are within the enumerated image of the global section.

The auxiliary model must be integral at the selected prime, have `Delta = 0 mod ell`, `Delta != 0 mod ell^2`, and
`c4 != 0 mod ell`; this certifies local multiplicative `I_1` for the model. The unique singular point, translated
cubic and quadratic tangent cone must be computed exactly. Only distinct rational tangent slopes are admitted.
The section generator and all its multiples must reduce to smooth points and the generator's torus image must have
exact order 13, hence `13 | ell-1`. Cuspidal, nonsplit, higher-valuation, non-smooth-section and wrong-order cases
are negative controls.

## Deterministic selection and coordinate custody

Enumerate candidates lexicographically by `(n,m,D,p,source_root,ell,auxiliary_root)`, with the negative root
represented by the smaller canonical residue `0 <= w < prime`. Select the first complete positive certificate, and
retain machine-readable rejection reasons for every candidate/prime compatibility screen. There is no outcome-based
replacement of the selection rule.

For a positive model the evaluator constructs `Q=[d]P` for every `d=1,...,12` and retains `d` in evaluator custody.
Transport receives only source curve coordinates and the public unlabeled section-reduction table. It must find
exactly one matching section, discard the index, and emit only the auxiliary torus coordinate. Destination receives
only `(u(P),u(Q),13,ell)` and performs bounded ordinary finite-field discrete-log work plus power replay. Return
independently computes `[d]P` on the source and requires coordinate equality.

Required negative controls are wrong source section, non-split prime, non-torsion/malformed point, nonsplit or
cuspidal auxiliary reduction, wrong torus target, singular node input, and destination/return replay mutation.

## Accounting and decision

Report exclusive model, transport, destination and return ledgers. Count global number-field group and field
operations, residue-field group/multiplication/inversion operations, torus multiplications, comparisons and
certificate checks. Include setup in the cold total and every rejected section comparison in transport. No wall-time
or sub-rho claim is authorized. In particular, a linear section scan and ordinary finite-field DLP remain charged;
a performance claim would require a separately frozen protocol with a sublinear coordinate-only selector and
charged destination gain.

Outputs are deterministic JSON certificates, a source-linked report, SVG diagram and PDF, plus a Lean proof map.
Two complete invocations must have byte-identical mathematical payloads. Decision values are `map-certified`,
`bounded-obstruction`, or `implementation-unresolved`.

## Sources checked before freezing

- Kamienny--Najman, *Torsion groups of elliptic curves over quadratic fields*, arXiv:1103.5906v5, Theorems 1 and 3
  and the explicit order-13 example over `Q(sqrt(17))`.
- Najman, *Tamagawa Numbers of elliptic curves with C_13 torsion over quadratic fields*, arXiv:1605.05512v2,
  equations (1)--(3), Lemma 2.4 and Theorem 4.1.
- Kamienny--Newman, *Points of Order 13 on Elliptic Curves*, arXiv:1608.08672v3, introduction and section 2.
- `crypto-autoresearcher:knowledge/literature/KN-LIT-7627.md`, Bosch--Lutkebohmert--Raynaud, *Néron Models*.
- `cryptanalysis:research/neron_degeneration_20261223/{PROTOCOL.md,REPORT.md}` and corrected Rust at `8e73e2859b`.

The research-kb wrapper has no executable/catalog in this environment. The atlas wrapper is unavailable; primary
KB and literature files were read directly. No novelty or absence claim rests on those failed queries.
`conductor check --scope path:docs/ACTIVE.md` reports a T-956 block conflict, so the reserved file stays untouched.
