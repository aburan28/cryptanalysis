# Synthetic secp1024k1-B: frozen practice-target cross-check

This fixed control independently replays the public practice seed and
coordinate-only target in [the challenge result](SECP1024_CHALLENGE_RESULT.md).
It is **not** a new target draw or a trapdoor experiment. The seed and
expected target are already public; success cannot establish unpredictability
or a discrete-log shortcut `[pcc:unverified]`.

The Rust example `suite/examples/klepto_secp1024_practice_verify.rs` reads
the immutable tuple source `suite/src/cryptanalysis/klepto_asa/secp1024_tuple.rs`
and refuses a SHA-256 other than
`a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14`.
It uses the independent `sha3` crate for SHAKE256 and the repository Rust
curve backend for point arithmetic. Replay the pinned domain, tuple-source
digest, 32-byte seed, and eight-byte big-endian counter. Reject abscissae
outside the field and nonresidue right sides, select the smaller ordinate,
and demand that the first accepted counter is `1` and its x-coordinate is
the published practice target. Check membership and `[n]Q=O` for both
ordinates, and compare the frozen challenge JSON root. Record each failed
condition; do not substitute a known-scalar point `[pcc:unverified]`.

Freeze this protocol and source in a pushed commit, run the Git checkpoint
gate, then execute exactly from the repository root:

```sh
cargo build --release --manifest-path suite/Cargo.toml --example klepto_secp1024_practice_verify
suite/target/release/examples/klepto_secp1024_practice_verify --challenge /tmp/secp1024_practice_challenge_20261225.json
```

The result file must give the source commit and hash, UTC time, exact JSON
output, and independent challenge-file SHA-256. This is a fixed cross-backend
correctness check only. A live claimant still needs a pre-seed commitment,
fresh witnessed seed, output freeze, independent scalar verification, and a
complete same-target cost ledger `[pcc:unverified]`.
