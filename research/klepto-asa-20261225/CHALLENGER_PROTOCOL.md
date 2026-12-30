# Frozen parameterized challenger diagnostic

This exploratory, synthetic-only protocol extends the two-bit control in
`PROTOCOL.md`. No external keys, signatures, or deployed signers are accepted.
The new 32-byte seed is withheld until the output summary and its SHA-256 root
are committed. Its SHA-256 commitment is
`b3c5b00f72461dd91013de66ddcc6e6d593ae46488741c829cd8cd498096ef89`.
Use Python 3.13.1, cryptography 48.0.0, NumPy 2.4.0, SciPy 1.15.3, and the
committed evaluator. Derive independent deterministic byte streams with
HMAC-SHA256, domain `challenger-v1`, using rejection for secp256k1 scalars.

For each `b in {1,2,4}`, generate 1,024 honest and 1,024 selected valid,
low-S secp256k1 ECDSA signatures on one fixed message. Honest nonces are
uniform nonzero scalars. A selected nonce is the first fresh uniform scalar
whose `r` has `b` HMAC bits under an independent synthetic X25519 DH key equal
to `b` SHA-256-derived GF(2) row parities of the synthetic signing scalar.
Use separate, domain-separated candidate streams for honest and each selected
arm; all have the same uniform-scalar target law. Verify every signature with
the cryptography library. Record total candidate trials and the `r` values.

The primary diagnostics are 32-bin `r mod 32` chi-square, two-sample KS on
`r/n`, and finite-sample 32-bin histogram TV for each of three honest versus
selected pairs. Apply Holm correction across the six p-values. This sample
size is not powered to establish equivalence against all distinguishers;
non-rejection is inconclusive. There is no HNP lattice claim: the predicate
selects pseudorandom row parities and discloses no known interval or bits of
the ECDSA nonce. Report that margin as not applicable rather than zero.

Separately generate 4,096 uniform 256-bit strings, 4,096 canonical raw
representatives in `[0,(p-1)/2]` for `p=2^255-19`, and 4,096 abstract
flattened strings `4*representative+pad` with uniform two-bit pad. Compare
the raw and flattened values to uniform strings with KS on `[0,1)` and a
four-bin top-two-bit chi-square test. The exact support TV values are
`3/4+9/2^256` for raw and `36/2^256` for the abstract flattened encoder.
This flat encoder is a byte-channel model, **not** a proven Elligator2 point
encoding or an ECDSA nonce transport.

For each `b`, report ideal geometric trial-count TV `1-2^-b` versus a
one-trial signer, and the minimal fixed batch length `L` with
`1024*(1-2^-b)^L <= 2^-40`. Report `1024*L` cold scalar-multiplication cost
and the measured candidate count. No wall-clock, cache, or system-level
side-channel claim follows. Exact synthetic output, source hash, and seed
reveal permit replay. All results remain `[pcc:unverified]`.
