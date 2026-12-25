# Synthetic secp1024k1-B: Rust practice-target replay

The [cross-check protocol](SECP1024_CROSSCHECK_PROTOCOL.md) and Rust source
were pushed at `fd87c899a9` before this control. The source remained
unchanged through the build-path amendments, SHA-256
`f43f51cc274919c8e7c882546fa20fe47d81d27b471e89e6137d30ea5f03c031`.
The first frozen Cargo build exited 101 before compilation because
`~/.cargo/registry` points to an unmounted volume. The direct `rustc`
attempts with the default 1.100.1 and rustup 1.99.1 compilers both exited
1 before compilation because the existing release rlibs were built by
Homebrew Rust 1.93.1. The amendments were pushed at `3a814f9a4e`,
`09bda5e1bd`, and `3a935bc39b` before the successful direct build and
verifier execution `[pcc:unverified]`.

The pinned Homebrew 1.93.1 direct compile exited zero. At
2026-12-25T18:45:13Z, the verifier command exited zero and emitted:

```json
{"both_signs_on_curve":true,"both_signs_order_check":true,"challenge_sha256":"df723a4dd6244154911b68b652b39f3199430f809e11cefae3341bbfbf5803a9","counter":1,"generator_order_check":true,"target_x_match":true,"tuple_source_sha256":"a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14"}
```

Independent `shasum -a 256` returned the same challenge-file root
`df723a4dd6244154911b68b652b39f3199430f809e11cefae3341bbfbf5803a9`.
The prebuilt `cryptanalysis_suite` rlib used for the curve arithmetic had
SHA-256 `733143ebb281b8a8b0b6df3c5ff0b0381be7073883c7442c0919dc13c76838c1`;
the resulting verifier binary had SHA-256
`6a7b6a138eacd61b3b769334b3f88b42383a42dbca99bfc3156cb69d1037914b`.
The Rust `sha3` crate and curve backend independently replayed the Python
seed-to-abscissa and point checks, but the prebuilt ECC library was not
freshly compiled from this branch. The fixed source and public seed make
this a correctness check, not an independent random challenge
`[pcc:unverified]`.

The result establishes that these two backends agree on this one synthetic
target and that both ordinate choices satisfy the checked curve and
`[n]Q=O` relations. It does not produce `k` with `[k]G=Q`, establish a
trapdoor solver, prove historical parameter custody, or measure any
advantage over same-target rho. A live claimant and fresh witnessed seed
remain necessary `[pcc:unverified]`.
