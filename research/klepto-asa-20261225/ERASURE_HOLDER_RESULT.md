# Six-erasure holder recovery on the frozen synthetic transcript

The [pre-outcome protocol](ERASURE_HOLDER_PROTOCOL.md), Python verifier and
Rust RNG helper were committed at
`a8a4126d49db0324afe9bbea4c904a7b903b78be` and pushed before this run.
The 44,160-byte transcript rehashed to
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`.
The pinned `rand` rlib rehashed to
`22affe9b7c70c01b1fd86e6e7f892faaee3e00681263d7a2337ac555e59e3f6d`.
The compiled helper's SHA-256 was
`5818866c85d248b53de962aae48e1c7978c0a14d43cd30fbbe4a18d1ff419d00`.
The run used Homebrew `rustc 1.93.1` and Python 3.13.1; this UTC record was
taken at 2026-12-25T19:12:08Z `[pcc:unverified]`.

The exact two commands in the protocol exited zero. The verifier replayed
the holder public abscissa, decoded and round-tripped the frozen Elligator2
auxiliary point, then formed the actual HMAC-selected equations. Its JSON
output was `[pcc:unverified]`:

```json
{"aux_round_trip":true,"erased":[6,14,30,60,66,115],"erased_rank":255,"full_rank":256,"holder_public_x_replayed":true,"in_range_candidates":2,"linear_candidates":2,"matches_full_recovery":true,"public_matches":1,"retained_signatures":144,"schema":"synthetic-erasure-holder-v1","transcript_sha256":"3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a"}
```

The all-signature control had rank 256 and one solution matching the frozen
signing public key. Erasing the six fixed signatures left rank 255 and two
in-range linear candidates. Exactly one matched the frozen public key; it
was the full-transcript solution. Thus the [minimum rank-loss
witness](ERASURE_COCIRCUIT_RESULT.md) is **not** a holder-recovery failure
for this one planted transcript. It adds at most two public-key checks to
this decoder `[pcc:unverified]`.

This is a revealed-seed correctness control, not an independent signed
verification, a minimum erasure threshold for key recovery, an asymmetric
exclusivity proof, or evidence for natural signer outputs. The auxiliary
point is published separately from the signatures. The earlier missing
signature-only transport, reset-safe timing, and end-to-end SETUP games
remain open `[pcc:unverified]`.
