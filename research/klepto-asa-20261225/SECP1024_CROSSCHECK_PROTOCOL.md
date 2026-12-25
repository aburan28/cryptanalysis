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

## Pre-execution build-path amendment, 2026-12-25T18:41:48Z

The first frozen `cargo build` exited 101 **before compiling the example**:
`~/.cargo/registry` is a dangling symlink to an unmounted external volume,
so Cargo could not create its crate cache. This is a build-environment
failure, not a verifier result. The source remains unchanged at commit
`fd87c899a9`, SHA-256
`f43f51cc274919c8e7c882546fa20fe47d81d27b471e89e6137d30ea5f03c031`.
Use the already built release dependency artifacts from the main checkout
for a direct `rustc` build. Their fingerprints match the selected
`cryptanalysis_suite` release artifact; record its digest in the result.
After this amendment is pushed and the checkpoint gate passes, run:

```sh
RUST_DEPS=/Users/adamburan/cryptanalysis/suite/target/release/deps
rustc --edition=2021 -C opt-level=2 -L dependency="$RUST_DEPS" --extern cryptanalysis_suite="$RUST_DEPS/libcryptanalysis_suite-1dd065208c2eaf8a.rlib" --extern num_bigint="$RUST_DEPS/libnum_bigint-61e9b145617b3777.rlib" --extern serde_json="$RUST_DEPS/libserde_json-4423a4fa2b249143.rlib" --extern sha2="$RUST_DEPS/libsha2-a099281d382df575.rlib" --extern sha3="$RUST_DEPS/libsha3-72853b4373c7b0df.rlib" --extern hex="$RUST_DEPS/libhex-f654d77a99d9f368.rlib" suite/examples/klepto_secp1024_practice_verify.rs -o /tmp/klepto_secp1024_practice_verify_20261225
/tmp/klepto_secp1024_practice_verify_20261225 --challenge /tmp/secp1024_practice_challenge_20261225.json
```

This fallback checks the frozen example against a prebuilt Rust ECC library.
It does not certify a fresh build of that library or its full source parity
with this branch `[pcc:unverified]`.

## Pre-execution toolchain amendment, 2026-12-25T18:43:31Z

The direct `rustc` command above also exited 1 before compiling the
example: the selected release rlibs were built with a different Rust
compiler than the host default `rustc 1.100.1`. The installed
`rustc +1.99.1` is the compiler available for those earlier artifacts.
After pushing this amendment and passing the checkpoint gate, rerun the
same direct compile command with only `rustc` replaced by
`rustc +1.99.1`; if it succeeds, run the same frozen verifier command.
The two failed builds remain part of the result `[pcc:unverified]`.

## Pre-execution compiler correction, 2026-12-25T18:44:18Z

The `rustc +1.99.1` compile also exited 1 before compiling the example.
Its diagnostics identified the release rlibs as built by Homebrew
`rustc 1.93.1 (01f6ddf75 2026-02-11)`; that executable is present at
`/opt/homebrew/bin/rustc`. After pushing this amendment and passing the
checkpoint gate, run the direct command above with its compiler token
replaced by `/opt/homebrew/bin/rustc`, then run the same verifier command.
The frozen verifier source and target remain unchanged `[pcc:unverified]`.
