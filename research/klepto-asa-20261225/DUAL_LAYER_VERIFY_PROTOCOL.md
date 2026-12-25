# Separate dual-layer holder verifier: pre-outcome protocol

Independently check the planted [dual-layer result](DUAL_LAYER_RESULT.md)
against the immutable 71,854-byte raw transcript with SHA-256
`994d5f66e48870f181be252cee4f38d3b290709b1ec34a8018aabbce3feb6e4f`.
The holder scalar and wrong-holder scalar were written only after the
transcript root was committed; both are synthetic local files. This
verifier must read no planting seed, signer scalar, or producer module.
It reimplements the Elligator2 direct abscissa, both SHA-256 row functions,
the HMAC selector, and GF(2) solving with **lowest** pivots and descending
back-substitution, unlike the producer's high-pivot solver. It verifies
every ordinary ECDSA signature, exhaustively enumerates at most 4,096
bootstrap encodings, solves all 496 payload equations per key, and checks
the public secp256k1 point. It must not print a recovered private scalar
`[pcc:unverified]`.

Freeze this protocol and source in a pushed commit and pass the checkpoint
gate before running exactly:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/dual_layer_independent_verify.py --input /tmp/klepto_dual_layer_output_20261225.json --holder-secret-file /tmp/klepto_dual_layer_holder_20261225.hex --wrong-holder-file /tmp/klepto_dual_layer_wrong_20261225.hex
```

The predeclared outcomes are counts for original candidate, fixed
`random.Random(20261225)` shuffle, honest arm, and wrong-holder candidate.
The primary check is one matching public key for both candidate orders and
zero for the two controls. Report bootstrap rank, encoding count, keys
tried, payload-consistent keys, signature verification count, and whether
the original and shuffled recovered scalar sets agree. Any mismatch must
be reported as a failure, not corrected by changing the frozen verifier
after seeing the output. This is an algorithmically separate, unsigned
replay, not the repository's PCC signed verdict or a SETUP proof
`[pcc:unverified]`.
