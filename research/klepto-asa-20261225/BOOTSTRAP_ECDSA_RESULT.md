# Signature-only ECDSA/Elligator2 planted control

The [protocol](BOOTSTRAP_ECDSA_PROTOCOL.md) and
[source](bootstrap_signature_only.py) were pushed at
`e8f6fabde77ab1c315d440520462ff5cc2fb7c71` before generation. The
source SHA-256 was
`4a28814d26ebc4b40f3e72f97986a8003fd2881114c3998fd533370124eab453`.
The [112,200-byte output root](BOOTSTRAP_ECDSA_ROOT.json), SHA-256
`ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb`,
was committed and pushed at `b5e1f836a94d` **before** holder-scalar
derivation, decoding, and [seed reveal](BOOTSTRAP_ECDSA_REVEAL.json). The
seed matches its pre-run SHA-256 commitment. This record was taken at
2026-12-25T19:32:20Z `[pcc:unverified]`.

The generation command exited zero and verified all 776 low-S ECDSA
signatures. The candidate arm used 517 nonce trials for 248 bootstrap
signatures and 575 trials for 140 payload signatures; the two honest
segments used 248 and 140 trials. Full-group Elligator2 sampling used two
point attempts. Trial counts are internal research ledger values, not fields
of the public signature transcript `[pcc:unverified]`.

After the root freeze, the holder-only decoder used the secret holder scalar
and the public transcript. It returned:

```json
{"bootstrap_encodings":256,"bootstrap_rank":248,"distinct_recovered_signing_keys":1,"holder_keys_tried":256,"matching_encodings":1,"output_sha256":"ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb","payload_consistent_keys":1,"recovered_public_key":true,"schema":"signature-only-bootstrap-decode-v1","valid_elligator_points":256}
```

The one recovered scalar matched the published secp256k1 signing public
point. The first 248 signatures produced rank 248 and exactly 256 packed
`E` candidates. Each mapped to a valid Elligator2 point; only one holder DH
key made the payload equations consistent, and its scalar matched the
public key. An exploratory public consistency check on the 248 bootstrap
signatures returned rank 248 and 256 candidate encodings in **both** the
honest and candidate arms. One transcript therefore supplies no useful
empirical stealth estimate `[pcc:unverified]`.

The revealed seed regenerated the raw transcript byte for byte, with
`byte_exact_replay=true` and the same SHA-256 root. This is producer-authored
replay after reveal, not an independent signed verifier. The raw bytes remain
in `/tmp/klepto_signature_bootstrap_output_20261225.json`; the committed
root, seed, and source permit exact regeneration, but do not satisfy the
repository's artifact-store receipt requirement `[pcc:unverified]`.

**Scope:** this establishes a planted *signature-only, chronologically
framed recovery mechanism* under one fixed seed and fixed public key. It
supplies `E` through this synthetic ordered stream. The [unordered
audit](BOOTSTRAP_UNORDERED_RESULT.md) shows that the present decoder fails
after a full unlabelled shuffle, although shuffling within each known stage
preserves recovery. It does not establish Young–Yung
SETUP, BPR14 stealth, asymmetric exclusivity, natural-signer applicability,
constant-time behavior, saved-state reset survival, or any parameter/curve
backdoor. The public `E` equations and nonce-selection timing need separate
full-output owner-known-key and reset experiments; the ideal-rank TV number
cannot be transferred to this real SHA-256/ECDSA run `[pcc:unverified]`.
