# Frozen six-erasure holder recovery control

The [cocircuit result](ERASURE_COCIRCUIT_RESULT.md) found a six-signature
rank-loss witness on one planted augmented transcript. This follow-up asks
the *actual holder decoder* question: with the published auxiliary bytes
and the holder's revealed synthetic scalar, does public-key checking
resolve the rank-255 ambiguity? The input remains the exact 44,160-byte
transcript with SHA-256
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`.
The erasure set is frozen as zero-based indices
`[6,14,30,60,66,115]`. No new seed, signer, target, or mask is sampled
`[pcc:unverified]`.

Derive the `holder` `StdRng` seed as
`HMAC-SHA-256(revealed_seed,"klepto-fulltranscript-v1|holder")`.
The small Rust helper uses the `rand` 0.8 `StdRng` release rlib at
`/Users/adamburan/cryptanalysis/suite/target/release/deps/librand-b7fe96b0944bb148.rlib`,
SHA-256 `22affe9b7c70c01b1fd86e6e7f892faaee3e00681263d7a2337ac555e59e3f6d`, to
emit only its first 32 stream bytes; the Python driver clamps those bytes
per RFC 7748. Verify the resulting public point's abscissa against the
frozen transcript. Independently decode `aux[32]` to its canonical
Elligator2 representative and full Curve25519 point, compute the holder
shared point, and derive the actual HMAC selector key. Form the two
equations per retained signature, solve the 256-bit GF(2) affine system,
enumerate every free-bit solution (abort if more than 16), and check each
in-range scalar against the frozen secp256k1 public point. Also run the
all-signature rank-256 control. Do not print the scalar, holder stream,
or selector key. Record rank, candidate count, public-point matches and
whether the erasure result equals the full-transcript recovery
`[pcc:unverified]`.

Freeze this protocol and both sources in a pushed commit, pass the Git
checkpoint gate, then run exactly from repository root:

```sh
RUST_DEPS=/Users/adamburan/cryptanalysis/suite/target/release/deps
/opt/homebrew/bin/rustc --edition=2021 -C opt-level=2 -L dependency="$RUST_DEPS" --extern rand="$RUST_DEPS/librand-b7fe96b0944bb148.rlib" research/klepto-asa-20261225/fulltranscript_rng_replay.rs -o /tmp/klepto_fulltranscript_rng_replay_20261225
/usr/local/bin/python3.13 research/klepto-asa-20261225/erasure_holder_recovery.py --input /tmp/klepto_fulltranscript_output_20261225.json --rng-helper /tmp/klepto_fulltranscript_rng_replay_20261225
```

This is a planted correctness check after seed reveal, not an independent
holder-exclusivity proof, a natural signer test, or a timing experiment.
The helper links a prebuilt library compiled outside this branch, so
record its identity and any build failure. A positive result does not
provide a signature-only carrier for the auxiliary point
`[pcc:unverified]`.
