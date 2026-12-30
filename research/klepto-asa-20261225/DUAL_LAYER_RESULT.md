# Unordered dual-layer signature-only planted recovery

The [pre-outcome protocol](DUAL_LAYER_PROTOCOL.md) and source were committed
and pushed at `46c2be21b51881d603c59689d3717ed90d872b52` before
generation. Source SHA-256:
`7f84cce1581ec3760137f0312f95ea28040f27bbc254eeab3388c902155accbf`.
The 71,854-byte [transcript root](DUAL_LAYER_ROOT.json), SHA-256
`994d5f66e48870f181be252cee4f38d3b290709b1ec34a8018aabbce3feb6e4f`,
was independently rehashed, committed and pushed at `5850642bd3`
**before** holder-scalar derivation, decoding or the
[seed reveal](DUAL_LAYER_REVEAL.json). The revealed seed matches its
pre-run commitment and reproduced the raw transcript byte for byte.
This UTC result record was taken at 2026-12-25T19:50:07Z
`[pcc:unverified]`.

The signer produced 248 honest and 248 candidate low-S secp256k1 ECDSA
signatures on the same message and key. All 496 verified. Each candidate
signature satisfied the one-bit packed-Elligator equation and the two-bit
holder-keyed signing-scalar selector. It took 2,009 candidate nonce trials
(8.1008 per output) versus 248 honest trials; point sampling took one
attempt. Trial counts were research ledger values, not emitted signature
fields `[pcc:unverified]`.

| Holder input | Bootstrap rank | Packed `E` candidates | Payload-consistent keys | Signing keys matching public point |
| --- | ---: | ---: | ---: | ---: |
| Candidate, original order | 248 | 256 | 1 | 1 |
| Candidate, full fixed shuffle | 248 | 256 | 1 | 1 |
| Honest, correct holder | 248 | 256 | 0 | 0 |
| Candidate, wrong holder | 248 | 256 | 0 | 0 |

The correct holder tried all 256 valid Elligator points and recovered one
scalar matching the signing public point. A full shuffle with
`random.Random(20261225)` returned the same result: **every signature has
the same dual role**, so the decoder needs no stage label or temporal
boundary. The honest and wrong-holder controls returned no consistent
payload key. One wrong scalar does not establish asymmetric exclusivity
`[pcc:unverified]`.

For the idealized three-bit independent nonce filter, the expected trial
count is eight. If exact trial count is observable, its 248-output vector
has TV `1-2^-744` against an honest one-trial signer. A fixed batch of
249 nonce candidates per response is the least integer meeting the
predeclared full-session union bound `248(7/8)^L <= 2^-40`; it costs
**61,752 candidate scalar multiplications** for these 248 outputs, with
bound `9.004443624835045e-13`. These are model counts, not wall-clock,
power, peak-memory, or constant-time measurements `[pcc:unverified]`.

This is one planted correctness control using a precommitted hidden seed,
not a Young–Yung SETUP proof or a BPR14 advantage measurement. The public
`holder_public_x_le` in the research JSON is the embedded setup constant;
the signer response itself is only `(r,s)`. The prior ideal 248-row
bootstrap TV of about `0.00195` does not bound this real SHA-256/ECDSA
transcript. Owner-known-key detection, adversarial non-exploitation,
saved-state reset, actual timing, and growing-session behavior remain open.
In particular, reusing the same `E` with fresh nonces would accumulate
public equations as in the [fixed-E fork test](BOOTSTRAP_RESET_RESULT.md).
The raw bytes remain in `/tmp/klepto_dual_layer_output_20261225.json`;
the committed root, source and seed permit replay but do not supply the
repository's unavailable artifact-store receipt or an independent signed
verification `[pcc:unverified]`.
