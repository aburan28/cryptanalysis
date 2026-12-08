# P-224 anchored-Kummer sign protocol

Frozen 2026-12-08 after the exact 23-fixture basis-homomorphism replay and
before constructing or scoring an anchored sign chart. Standing:
producer-unverified.

## Question

Can an oriented non-2-torsion destination anchor turn Tian's unordered pair
`{D,-D}` into a signed divisor class by comparing one translated Kummer
class, and does the resulting rule replay all 23 retained P-224 fixtures?

This protocol separates two claims:

1. a conditional generic group-theoretic sign chart on the main Tian/source
   addition chart; and
2. a finite, hash-bound replay of that rule on the retained fixture lattice.

Neither claim by itself supplies the missing generic two-lift census,
exceptional atlas, transpose, or a DLP reduction.

## Frozen inputs

Bind these committed inputs by SHA-256:

| input | SHA-256 |
| --- | --- |
| `p224_basis_homomorphism.json` | `45ca874e689680c8ca621f09f0a451be90a09f03644a5e8a63d58670d466ddc9` |
| `p224_symbolic_tian_graph.json` | `c6c3beba7773a103641ab3277e3e8e76edc372d08412729afb2b9be60ce6c2eb` |
| `p224_tian_sign_obstruction.json` | `25d15449283c623e2c9dd8a2133050dc7610e4f45a68a5f4aaf4ac16d6b43b49` |
| `p224_additive_ladder.json` | `741f9d6f852ff767716841e7800dc72a89eabe5524887882596d8c3abb5cd172` |
| `p224_interpolation_destination_orientation.json` | `7ec52f2adf0b26dbb53836725388a5eba47d9a113dc07cdac3b695c22ce564f4` |
| `p224_weight_four_rational_destination_orientation.json` | `86895ade010c6eb9f9d99486b19395ae321901ef10ff8d883e4d1ebb3d9b935b` |

Use the exact P-224 prime subgroup order recorded in the basis certificate.
The primary oriented anchor is `A=pi(P)`. The supplementary finite-fixture
anchor priority is the signed sequence

```text
+pi(P), -pi(P), +pi(Q), -pi(Q), +pi(R), -pi(R),
+pi(P+Q+R), -pi(P+Q+R).
```

The anchor signs and candidate divisor hashes come only from the frozen
destination orientation and basis-homomorphism receipts. Fixture names may be
reported, but coverage and neighbor selection must be derived from the frozen
`(P,Q,R)` coefficient vectors.

## Conditional generic chart

Let `K` be the destination Kummer quotient and suppose the localized Tian
fiber over a source point `X` has exactly the two divisor classes `{D,-D}`.
Compute the source-predicted Kummer class of `pi(X+P)`. Select the unique
candidate `T` satisfying

```text
K(T + A) = K(pi(X + P)).
```

The uniqueness argument must be emitted as an explicit proof obligation. If
both candidates match, then

```text
K(D+A) = K(-D+A),
```

so either `D+A=-D+A`, giving `2D=0`, or
`D+A=-(-D+A)`, giving `2A=0`. Thus the rule is unique wherever neither the
candidate nor the anchor is 2-torsion. On the odd prime-order NIST subgroup,
a nonzero oriented anchor is not 2-torsion and the only possible candidate
collision is the identity.

This is a conditional chart, not a generic degree-two proof: the independent
obligation that Tian's generic fiber is precisely `{D,-D}` remains open.

## Finite atlas replay

For each of the 23 retained fixtures `X`, scan the frozen signed anchor
priority and select the first anchor whose coefficient sum `X+A` is another
retained fixture. Certify all of the following without using fixture names to
derive the relation:

1. the selected and alternate Tian candidates are the exact inverse classes
   recorded by the basis-homomorphism receipt;
2. the anchor and `X` are nonzero modulo the recorded odd prime subgroup
   order, hence neither can be 2-torsion;
3. the coefficient vector of the recorded neighbor is exactly `X+A`;
4. the selected candidate is the only sign compatible with that translated
   neighbor under the uniqueness lemma; and
5. all 23 fixtures are covered, including the fixture with coefficient vector
   `(2,2,1)`.

The output must state how many fixtures each signed anchor covers and identify
the exceptional finite-fixture fallbacks. Existing exact destination
addition receipts may be cited only after their hashes and relation endpoints
are replayed. A derived algebraic certificate must be labelled as such; it
must not be described as a fresh destination-arithmetic run.

## Mutation controls

Reject all three frozen mutations:

1. flip the selected anchor sign while leaving the predicted neighbor fixed;
2. replace one predicted neighbor by the next coefficient step in the same
   anchor direction; and
3. change the isolated `(2,2,1)` source vector to `(2,1,1)` while retaining
   its frozen candidate and neighbor hashes.

Each mutation must fail a coefficient identity or unique-sign condition. A
mutation rejected only by a fixture name is invalid.

## Exceptional boundary

The generic chart is localized away from every current Tian graph factor

```text
disc(U) * v2 * h_pivot * G_pivot = 0,
```

as well as source addition/projective poles and the collision conditions
`2D=0` and `2A=0`. The identity requires a separate chart. Supplementary
anchors can cover addition poles only after exact transition formulas are
constructed; finite fixture coverage does not prove such an atlas.

## Acceptance and evidence boundary

Accept the finite result only if the six input hashes, subgroup facts, all 23
coefficient-derived edges, all unique-sign deductions, and all mutations
replay exactly. Record deterministic output hashes and wall time, but make no
performance claim.

A pass establishes a finite anchored sign atlas and the abstract uniqueness
lemma conditional on the Kummer quotient property. It does **not** establish
the generic two-lift structure, a global rational map, exceptional-fiber
coverage, the selected 27-element kernel in the signed backend, the
polarized transpose, either multiplier-three composition, P-256, an
independent Frobenius certificate, an ECDLP complexity reduction, or a
speedup. The same-field destination remains soft-`O(p)`.
