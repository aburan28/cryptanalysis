# Deterministic full-group Elligator correctness control

This is a synthetic fixed-input unit control for the prior-art full-group
transport route described in [RESULT.md](RESULT.md). It is not a retained
randomized benchmark, an output-law measurement, a signer implementation, or
a SETUP claim `[pcc:unverified]`.

## Inputs frozen before the first test

- Rust evaluator: `suite/src/cryptanalysis/klepto_asa/mod.rs`, using the
  repository's existing `ecc::curve25519` field backend. No random stream is
  used in these controls.
- Published Curve25519 Elligator2 direct/inverse vector: the first nonzero
  triple in the direct vector file at [elligator.org](https://elligator.org/vectors/),
  whose complete fetched bytes had SHA-256
  `72f62921dda03063b6af551430da7252685f05f1e2f59030910b048e0d627c81`.
  The vector's exact representative and point bytes are embedded in the Rust
  test; the external file is not required at test time.
- Fixed control panel: subgroup scalar `e` in `{1,2,3}`, torsion index in
  `{0,...,7}`, holder scalar `40`. The expected outcome is DH equality on all
  24 cases, inverse/direct round-trip wherever inversion succeeds, at least
  one accepted and one rejected point, plus `[l]G=O` and exact order-eight
  torsion. Scalar `41` with nonzero torsion is a deliberate negative control.
- Exceptional controls: infinity fails inversion, while `(0,0)` maps to
  representative zero. Other exceptional branches remain outside this first
  fixed panel and cannot be inferred from it.

## Decision rule and boundary

Any failed assertion falsifies this Rust control. Passing only validates
these fixed arithmetic cases and the one published vector. Uniformity of
`E=[e]G+T` when `e` and `T` are sampled uniformly is a group-counting
identity, conditional on the stated Curve25519 group decomposition; the
fixed panel does not sample that distribution. The inverse-image bijection
and scalar sampler require separate verification before claiming the
`36/2^256` byte-law distance for a working transport. Signer-only framing,
timing, key secrecy, and S3-backed benchmark custody remain open
`[pcc:unverified]`.
