# Executable polarized-dual protocol

Frozen 2026-11-29 before construction. This protocol distinguishes the
Rosati/polarized-dual theorem from an executable divisor correspondence.
[pcc:unverified]

Let `pi : E^3 -> J(C)` be the fixed `(3,3,3)` quotient with kernel `Lambda`.
The identities `pi^dagger pi = [3]` and `pi pi^dagger = [3]` are conditional
theorems once the principal polarizations and quotient are identified. They do
not provide an implementation of `pi^dagger`.

An accepted executable certificate must supply:

1. a global algebraic correspondence defining `pi`, including its exceptional
   charts and the declared source and destination divisor encodings;
2. the transposed correspondence defining `pi^dagger`, with denominator
   saturation, closed-point trace, and projective-boundary handling;
3. exact curve incidence and field-of-definition checks for every admitted
   fiber;
4. `ker(pi)=Lambda`, order 27, and the stated source subgroup image;
5. at least six fixed source divisor classes checking
   `pi^dagger(pi(D)) = [3]D`, including zero, negation, doubling, addition,
   branch support, and one moved representative;
6. at least six fixed destination divisor differences checking
   `pi(pi^dagger(Q-Q0)) = [3](Q-Q0)`, including a closed point and a projective
   boundary representative; and
7. mutation controls for a correspondence coefficient, source support,
   recovered fiber coordinate, and scalar three.

The two composition directions must be checked in the actual group-law
backends, not by comparing Kummer coordinates where signs are lost. A finite
list of successful fixtures qualifies those fixtures and interfaces; it does
not prove universal termination of a moving or line-search schedule.

The P-192 implementation in
`crypto/research/nist_cover_three_tests_20261116/` is the fixed positive
architecture control. Its correspondence and map results do not transfer to a
NIST quartic without a new NIST-specific global correspondence. Until that
correspondence exists, the NIST polarized-dual identity remains theorem-level
and non-executable.
