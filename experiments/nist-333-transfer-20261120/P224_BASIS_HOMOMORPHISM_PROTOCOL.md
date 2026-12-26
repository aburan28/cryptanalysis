# P-224 basis-homomorphism protocol

Frozen 2026-12-08 after the localized Tian sign-obstruction certificate and
before executing a three-basis reconstruction in the destination group.
Standing: producer-unverified.

## Question

Do the 23 already oriented P-224 Tian fibers agree with one homomorphism on
the retained rank-three source fixture lattice, independently of the chained
destination orientation relations that selected their signs?

This is a finite-fixture group-law test.  It is not a rational formula for
the correspondence, a proof of generic degree two, or a construction of a
global odd section.

## Frozen inputs

Bind by SHA-256:

- the accepted P-224 destination Weil bridge and quartic;
- all three source-fixture sets and their recorded construction scalars;
- the additive, interpolation, and weight-four destination-orientation
  receipts; and
- all 23 two-orbit Tian root artifacts.

Use `P`, `Q`, and `R` as the ordered source basis.  Their construction-scalar
matrix has determinant `-18`, which must be invertible modulo the recorded
prime subgroup order.  Recover every fixture's coefficients in this basis by
modular linear algebra from its recorded three construction scalars; fixture
names are not an input to the coefficient calculation.

The signs of `pi(P)`, `pi(Q)`, and `pi(R)` are the frozen signs in the existing
orientation receipts.  No other selected sign may enter reconstruction.

## Destination computation

Encode both Tian divisor orbits of every fixture in the accepted plane
quartic's exact Khuri--Makdisi large model.  For each fixture `X` with recovered
source coefficients `(a,b,c)`, compute

```text
a*pi(P) + b*pi(Q) + c*pi(R)
```

using only destination addition, negation, and scalar multiplication.  Test
class equality against both Tian candidates.

## Acceptance and kill conditions

Accept only if all of the following hold exactly:

1. the basis determinant is a unit modulo the subgroup order and all 23
   coefficient vectors reconstruct their recorded source scalars;
2. every root artifact contains exactly two distinct rank-14 destination
   spaces, one selected and one alternate;
3. the destination linear combination matches exactly one candidate for each
   fixture, and that candidate is the previously selected one;
4. negating that reconstructed class matches exactly one candidate, namely
   the alternate one;
5. at least one non-basis fixture uses two or more nonzero basis coefficients;
6. flipping the `P` basis sign makes the frozen `P+Q` control match neither
   candidate; and
7. changing the `P+Q` source coefficient from `(1,1,0)` to `(2,1,0)` makes
   the same control match neither candidate.

Any ambiguous match, mismatch, non-rank-14 encoding, coefficient failure, or
mutation survival kills the certificate.  Record operation timings and
canonical matrix hashes, but make no performance claim.

## Evidence boundary

A pass verifies homomorphism and sign consistency only on the retained
23-element fixture lattice, with three previously oriented basis images.  It
does not independently certify the producer-supplied 276-root census, select a
sign for a generic source input, cover
`disc(U)*v2*h_pivot*G_pivot=0`, verify the selected 27-element 3-torsion
kernel, construct the transpose, prove `pi^dagger*pi=[3]`, reconstruct P-256,
certify the quartic Frobenius polynomial, reduce ECDLP complexity, or establish
a speedup.  The same-field destination remains soft-`O(p)`.
