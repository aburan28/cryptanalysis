# P-224 translated-Kummer replay protocol

Frozen 2026-12-08 after the derived 23-fixture anchored sign atlas and before
executing any candidate-plus-anchor destination additions. Standing:
producer-unverified.

## Question

Does the anchored sign rule execute on the retained Tian pairs using the exact
P-224 Khuri--Makdisi group law, without importing the fixture's selected sign
into the candidate decision?

This is a finite actual-arithmetic replay of the translated Kummer comparison.
It is not the independent generic `{D,-D}` theorem, a symbolic translated
Kummer formula, or exceptional-chart coverage.

## Frozen inputs

Bind these committed inputs by SHA-256:

| input | SHA-256 |
| --- | --- |
| `p224_anchored_kummer_chart.json` | `1b42ec85b0625ba78c69997c12e1e7890278ed3554790f08bf7942059fed41c0` |
| `p224_basis_homomorphism.json` | `45ca874e689680c8ca621f09f0a451be90a09f03644a5e8a63d58670d466ddc9` |
| `p224_destination_weil_bridge.json` | `84e735cbe747a38d2948f810051eb6faaa921412f84bc07ea3f294376d768c84` |

The anchored artifact's deterministic core certificate must be
`97206914c3124b7708100108f5c1f20238ecb5ed0570c0bedc049ed88fc17cad`.
Its 23 frozen edges supply only the fixture, signed anchor, and predicted
neighbor. The two raw Tian candidate spaces and the two neighbor-sign spaces
must be reconstructed and rank-checked from the root artifacts exactly as in
the basis-homomorphism producer.

## Exact comparison

For every edge `X --A--> Y`, and for each of the two unordered Tian candidates
`T` above `X`:

1. encode `T` and the oriented anchor `A` in the accepted quartic's exact
   Khuri--Makdisi large model;
2. compute `S=T+A` with a fresh destination addition;
3. compare `S` by exact class equality against both Tian candidates above
   `Y`.

Comparison against both signs realizes the Kummer predicate

```text
K(T+A) = K(pi(Y))
```

because the two neighbor candidates have already been certified as exact
inverse classes. The source candidate is accepted if its translated class
matches either neighbor sign. The pre-existing orientation may grade the
result only after both source candidates have been tested; it may not choose
which candidate is evaluated.

## Acceptance and kill conditions

Accept only if all of the following hold exactly:

1. all frozen input hashes, formats, standings, and the anchored core
   certificate replay;
2. all 46 source-candidate and 46 neighbor-candidate spaces encode at rank 14;
3. exactly one source candidate per fixture has a translated Kummer match;
4. that candidate is the previously selected source sign and its translated
   class is the selected neighbor sign, not merely the inverse neighbor;
5. the other source candidate matches neither neighbor sign;
6. all 23 edges execute, including the `(2,2,1)` fixture under
   `-(P+Q+R)`; and
7. operation times and canonical result-matrix hashes are retained for every
   candidate translation.

Any ambiguous Kummer match, match to only the inverse neighbor, missing
fixture, rank failure, hash drift, or selected-sign mismatch kills the
certificate.

## Frozen mutations

Execute these controls with the same destination backend:

1. flip `+pi(P)` to `-pi(P)` on the `P -> 2P` edge while retaining neighbor
   `2P`; the Kummer predicate may select the inverse source candidate, but the
   selected-source-sign acceptance condition must reject it;
2. retain `+pi(P)` on `P` but replace neighbor `2P` by `3P`; neither source
   candidate may match; and
3. flip `-pi(P+Q+R)` to `+pi(P+Q+R)` on the isolated `(2,2,1)` edge while
   retaining neighbor `P+Q`; the selected-source-sign condition must reject
   any inverse-source match.

The artifact must preserve the raw mutation match sets. A mutation rejected
only by a fixture name or hard-coded Boolean is invalid.

## Evidence boundary

A pass implements and verifies the anchored Kummer decision on the retained
23-fixture lattice with fresh destination additions. It does not prove that a
generic localized Tian fiber contains exactly `{D,-D}`, derive rational
translated-Kummer formulas over the source function field, cover
`disc(U)*v2*h0*G0=0`, source-addition poles or the identity, verify the selected
27-element kernel in this signed backend, construct the transpose, prove
`pi^dagger*pi=[3]`, reconstruct P-256, certify Frobenius independently, reduce
ECDLP complexity, or establish a speedup. The same-field destination remains
soft-`O(p)`.
