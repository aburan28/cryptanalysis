# P-224 localized Tian sign-obstruction protocol

## Question

For the accepted P-224 quartic and the retained level-2 Tian graph, determine
exactly what the graph fixes on the current affine divisor chart.  In
particular, replay both signed divisor candidates for every retained source
fixture, test whether each candidate is a reduced point of the six-coordinate
destination system, and identify the least complicated one-scalar witness
that distinguishes the already oriented candidates.

This protocol is prospective for the certificate produced by
`src/p224_tian_sign_obstruction.py`.  It does not reopen the frozen
interpolation-rung searches.

## Pre-outcome amendment 1 — resumable observability and exact AD

The first correctly configured full producer was interrupted externally after
about 90 minutes, before it emitted an artifact or any outcome.  Its empty
stdout/stderr are retained under `runs/tian-sign-obstruction/`; it is not
evidence for or against the hypothesis.

Before retrying, the implementation is amended to evaluate each of the first
ten destination polynomials and its six partial derivatives in one exact pass,
sharing monomial powers and prefix/suffix products.  The earlier code evaluated
the same sparse polynomial once for its residual and six more times for its
derivatives.  Progress markers are also emitted before and after the equation,
Kummer, and rank stages.  These changes alter neither the equations, fixture
set, field operations, separator order, nor any acceptance criterion.  The
artifact remains all-or-nothing and contains no partial rows.

## Pre-outcome amendment 2 — straight-line exact AD

The first retry under amendment 1 was interrupted during construction of the
expanded symmetric polynomial system, before the first fixture and before an
artifact or outcome existed.  The next retry evaluates the identical trace,
curve-remainder, projective-relation, and localization formulas as an exact
straight-line program over first-order jets.  Each jet carries its value and
six exact partial derivatives.  This removes the producer's unnecessary
expanded-polynomial construction while preserving the field, formulas,
fixture set, source-image receipts, rank matrix, separator order, and every
acceptance criterion.

The retained Tian-system and root-artifact hashes remain bound inputs.  The
producer checks their mutual digests and replays the source Kummer and
normalized good image, but does not re-expand an ordered or symmetric system
merely to recompute a digest already bound by those inputs.  As before, it
does not independently recompute the Gröbner bases or root census.

## Post-run recovery note — hash-bound execution receipt

The corrected straight-line producer completed the expensive source-theta,
local-equation/rank, and destination-Kummer checks for all 46 lifts in
4,597.82 seconds.  It then failed in the finite-separator finalizer because a
coefficient-field element did not expose the field-specific zero attribute
used by that helper.  No certificate artifact was written.  A one-line
field-generic zero correction was separately checked on all 23 pairs and found
the first frozen separator, `s1`.

A subsequent all-direct rerun was externally terminated by a cloud-runtime
restart after independently repeating 14 lift acceptances.  To make the
completed empirical measurement durable, the full first-run log is imported
into a producer-unverified, hash-bound execution receipt.  The final
certificate consumes that receipt only for the expensive source-theta and
destination-Kummer comparisons.  It still decodes every retained divisor and
recomputes all 46 quartic checks, symmetric Tian residuals, localization
factors, exact rank-six Jacobians, normalized good images, the frozen
separator, and the orientation-swap mutation.  The artifact identifies this
split explicitly; no claim is upgraded and the raw run remains a diagnostic
producer log rather than an independent certificate.

The local recomputation may write one ignored, hash-bound cache row after each
accepted lift.  A row binds the producer source, protocol, execution receipt,
root artifact, fixture, divisor, pivot, and normalized good image.  On restart,
only an exact binding match may reuse the encoded local values and rank; all
divisor decoding, quartic incidence, root-census binding, pair orientation,
separator, mutation, and final completeness checks still rerun.  Cache rows
are operational recovery data, not committed evidence.

## Requirement-to-evidence contract

| Requirement | Acceptance evidence |
|---|---|
| Bind the retained graph and finite fibers | SHA-256 of the symbolic graph, three source-fixture sets, three Tian-system sets, three orientation receipts, and all 23 root artifacts |
| Replay both lifts | 46 exact divisor representatives lie on the accepted quartic, satisfy the eleven symmetric Tian equations on the current localization, and re-encode the retained destination Kummer image |
| Test reducedness | The Jacobian of the three curve remainders and seven projective Tian relations has exact rank six in `(s1,s2,s3,v0,v1,v2)` at each of the 46 representatives |
| Qualify the finite fibers | Every root artifact reports quotient dimension 12 and exactly 12 roots partitioned by indices into two six-permutation divisor orbits; this certificate independently replays the two representatives but does not independently recompute the Gröbner bases |
| Identify an orientation datum | A deterministic linear form separates the selected and inverse representative in every one of the 23 retained pairs; swapping all orientation labels preserves the unordered Tian/Kummer checks and negates every centered separator value |
| Preserve the global boundary | The artifact keeps generic degree, a global odd section, expanded saturation/elimination, exceptional charts, the transpose, and both multiplier-three compositions false |

## Frozen inputs

The input set is the accepted P-224 destination bridge and symbolic graph,
the additive, interpolation, and fresh weight-four source/system/root batches,
and their destination-group orientation receipts.  File identities are taken
from the checkout at execution and serialized in the result.  A changed input
must produce a changed certificate.

No random choices are used.  There is therefore no seed manifest.

## Equations and observables

Write

`U(X)=X^3-s1*X^2+s2*X-s3` and
`V(X)=v0+v1*X+v2*X^2`.

For each fixture the exact system consists of:

1. the three coefficients of `F(X,V(X),1) mod U(X)`;
2. seven cross-products fixing the projective destination good-function
   image; and
3. the existing Rabinowitsch localization equation.

The reducedness observable is the rank of the first ten equations with
respect to the six divisor coordinates.  The acceptance value is six at each
candidate.  The current chart also requires
`disc(U)*v2*h_pivot != 0`.

The separator search order is frozen:

1. the six coordinate projections in the order
   `s1,s2,s3,v0,v1,v2`;
2. the moment-curve forms
   `L_t = s1 + t*s2 + t^2*s3 + t^3*v0 + t^4*v1 + t^5*v2`
   for integer `t=1,...,115`.

The first form nonzero on all 23 selected-minus-inverse differences is
retained.  The bound 115 covers at most five roots for each of 23 nonzero
degree-at-most-five difference polynomials.  This is only a deterministic
finite-pair separator.  It is not an interpolated rational odd section on the
Jacobian.

## Controls and invalidation

- Positive controls: every retained source-system digest, normalized
  good-image vector, divisor digest, curve-incidence check, and Kummer image
  must replay exactly.
- Mutation control: interchange selected and inverse labels in all 23 pairs.
  The unordered equations and Kummer image must remain valid, while every
  centered separator value changes sign and remains nonzero.
- Fail closed if a root artifact does not have root count and quotient
  dimension 12, its ordered indices do not partition `1,...,12`, a divisor
  digest changes, a localization factor vanishes, an equation is nonzero, a
  Kummer image changes, a Jacobian rank is below six, or no frozen separator
  candidate works.

The exact run is invalidated by an input hash mismatch or a partial fixture
set.  A producer-side pass remains `producer-unverified` until an independent
verifier supplies the repository standing.

## Interpretation boundary

Level-2 theta/Kummer coordinates factor through inversion, so a signed
Jacobian lift needs additional odd information away from two-torsion.  The
finite certificate tests that boundary on 23 retained localized fibers.  It
does not prove that these samples are a Zariski-open set, independently prove
the Gröbner root census, construct a global sign rule, or cover
`disc(U)*v2*h_pivot*G_pivot=0`.

No ECDLP reduction or performance claim follows.  The published same-field
destination model remains soft-`O(p)`, and no complexity-changing mechanism
is introduced here.

## Execution

```bash
python scripts/checkpoint.sh gate
SYMPY_GROUND_TYPES=python python src/p224_tian_sign_obstruction.py \
  --progress --out artifacts/p224_tian_sign_obstruction.json
SYMPY_GROUND_TYPES=python python -m unittest -v \
  tests.test_p224_tian_sign_obstruction
```

