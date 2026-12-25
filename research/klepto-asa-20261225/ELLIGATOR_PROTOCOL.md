# Frozen Curve25519 Elligator2 point-map diagnostic

This synthetic-only component study tests an actual Curve25519 Elligator2
direct/inverse point map, extending the abstract byte model in
`CHALLENGER_PROTOCOL.md`. It does not embed an ephemeral point into ECDSA
signatures. The withheld 32-byte seed has SHA-256 commitment
`11548341546de3c27cf8d1aeb50c63db6a9fdbc2caa0480230ce419a161db059`.
The sample is generated only after this protocol and evaluator are committed.
Freeze a canonical output root before revealing the seed.

Implement the published [Elligator2 map and inverse](https://elligator.org/map)
on `v^2=u^3+486662u^2+u` over `p=2^255-19` with nonsquare `Z=2` and
nonnegative square roots in `[0,(p-1)/2]`. Read the published
[Curve25519 direct vectors](https://elligator.org/vectors/curve25519_direct.vec)
at SHA-256 `72f62921dda03063b6af551430da7252685f05f1e2f59030910b048e0d627c81`
and [inverse vectors](https://elligator.org/vectors/curve25519_inverse.vec)
at SHA-256 `ee7d3177437a528b0faefa72d94bf29a2ff5e9e6d1e8da6ef86e54eeaccc63f4`.
Require agreement on every vector, including rejection and zero cases.
Independently check every mapped point against the curve equation and every
successful inverse by a direct-map round trip.

Generate three arms, each with 512 retained points, using domain-separated
HMAC-SHA256 streams from the withheld seed:

1. **Uniform representative control:** choose a uniform canonical
   representative in `[0,(p-1)/2]` by rejection, choose two independent
   uniform padding bits, and direct-map it. This is the ideal full-curve
   Elligator image reference.
2. **Raw X25519 key:** generate an ordinary clamped X25519 private/public
   pair, reconstruct either sign of the public point with a fair bit, and
   retain the point if its Elligator inverse exists. Append two uniform
   padding bits to the canonical inverse representative. Count rejections.
3. **Torsion-mixed X25519 key:** generate the same kind of ephemeral, add a
   uniformly chosen multiple of a deterministically found public point of
   exact order eight, inverse-map if eligible, then pad. Count rejections.
   Use a separately generated X25519 master private/public pair to check
   that the holder's exchange with the mixed public `u` equals the signer's
   exchange with the original ephemeral public `u` for all retained cases.

The primary observable is an exact-order subgroup test: decode each retained
representative to its full point and test whether multiplication by the prime
subgroup order gives the identity. Ordinary X25519 points should always pass
this test; the uniform representative control and torsion-mixed arm have
their measured pass fractions reported without presuming `1/8` after inverse
selection. This is a point-source distinguishability diagnostic. Also report
top-two-bit chi-square and KS tests of padded bytes against 512 independent
uniform 256-bit strings, plus finite-sample histogram TV. These marginal
tests do not establish whole-output equivalence or constant-time behavior.

All 512 retained points per arm must satisfy round-trip and curve-equation
checks. The master-key DH check must succeed on every mixed retained point.
Record candidate counts, torsion-index counts, subgroup pass counts, external
vector check counts, and raw arrays in the frozen output. Keep raw output in
the required artifact store if access permits; otherwise retain only its
hash, seed reveal, source, and compact report in Git and leave the PR draft.
No deployed signer, key, or third-party repository is tested. All empirical
claims remain `[pcc:unverified]`.
