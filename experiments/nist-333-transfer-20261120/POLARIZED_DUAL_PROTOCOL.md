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

`src/polarized_dual_verifier.py` is the executable admission boundary. Its
`nist-polarized-dual-composition-v1` certificate contains the 27 declared
kernel elements, the six required fixture classes in each composition
direction, four mutation names, and SHA-256 bindings for the backend module
and global correspondence. The separately supplied backend must expose both
actual group laws, the forward and transposed global correspondences, an exact
kernel check, exceptional charts, saturation, closed-point trace, and
projective-boundary handling. The verifier recomputes kernel closure and both
compositions; it rejects Kummer-only backends.

For the three structural mutations the backend returns a mutated backend and
the verifier itself requires a kernel or composition failure. For the scalar
mutation the verifier replaces `[3]` by `[2]` directly. A backend cannot pass
these controls by returning a `rejected: true` flag.

There is intentionally no built-in NIST backend. A certificate cannot pass by
setting booleans in JSON: the hash-bound module must execute every operation
and mutation. The small `(Z/7) x (Z/3)^3 -> Z/7` unit control exercises the
verifier with kernel order 27 and both compositions equal to multiplication by
three. That control qualifies the verifier interface, not a NIST map.

The module exports `make_backend(certificate)`. Its returned object supplies
`curve`, `correspondence_sha256`, `capabilities`, source/destination zero,
decode, equality and addition methods, `forward`, `transpose`,
`verify_kernel_exact`, and `mutated_backend`. All source objects returned by
the decoder must also be accepted by each mutated backend. The verifier hashes
the module bytes before loading it and requires that digest in the
certificate; correspondence data loaded by the module is separately bound by
`correspondence_sha256`.

The P-192 implementation in
`crypto/research/nist_cover_three_tests_20261116/` is the fixed positive
architecture control. Its correspondence and map results do not transfer to a
NIST quartic without a new NIST-specific global correspondence. Until that
correspondence exists, the NIST polarized-dual identity remains theorem-level
and non-executable.
