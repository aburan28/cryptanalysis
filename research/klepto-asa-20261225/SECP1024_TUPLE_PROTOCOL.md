# Paper-defined secp1024k1-B tuple: deterministic audit protocol

Frozen 2026-12-25 before the first tuple-audit execution. The input is the
user-provided pasted working paper, SHA-256
`62ed65a9e5f137c000c5d23f75f1942d590f2003c94a916a4ec76345ccab933d`,
especially Section 4 and the displayed master-integer blocks in Section 3.
This is a synthetic curve defined by that paper; SEC 2 v2 does not publish
`secp1024k1-B` `[pcc:unverified]`.

The frozen evaluator will use the repository Rust field and point arithmetic.
Normalize the paper's hex fields without changing their values. For
`p=2^1024-2^32-729761`, `a=0`, `b=7`, stated `n`, `h=1`, and the displayed
`H` and `G`, check coordinate bounds, curve membership, `G=[2]H`, and
`[n]G=O`. Check `p` against its formula and both bit lengths. Given the
external prime statuses, also check that twice `n` exceeds Hasse's upper
bound using the safe integer bound `p+1+2^513`; then a nonidentity `G` of
prime order `n` forces the entire group order to equal `n` by Lagrange and
Hasse. This is a conditional mathematical inference, not a point-count
certificate `[pcc:unverified]`.

Independently reconstruct `T166 = A*16^39 + B*16 + C` from the paper's
displayed `A=0x3b7`, `B=0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6`,
`C=3`, and `S* = D*16^42 + T166` from the displayed `D`. Check `S*=Hx`
unreduced and `T166=Hx3` on the paper's `b=3` curve. Check `H3` and `G3`
coordinate bounds and membership, `G3=[2]H3`, and `[n]G3=O`. For the
paper's `F_p`-isomorphism assertion, check `p mod 6=1` and that `7/3` is a
sixth power by the criterion `(7/3)^((p-1)/6)=1 mod p`. Do not infer a
historical SEC origin or a discrete-log shortcut from these identities
`[pcc:unverified]`.

FactorDB was queried before this audit. Between
2026-12-25T16:24:43Z and 2026-12-25T16:24:47Z it returned
certified `P` for field modulus fid `1100000016600703251` and stated order
fid `1100000016600706019`; both full records report certificate proof
metadata. Requery before reporting. Do not repeat primality testing or
factorization. The input is public synthetic arithmetic; no secret scalar,
random seed, or third-party system is used `[pcc:unverified]`.

After source and this protocol are committed and pushed, pass the Git
checkpoint gate, build the release example, run the targeted release unit
test and the example once. Freeze the exact source commit and command before
the first result. Abort on any failed assertion and report the contradiction
without revising the input. Record the full booleans and source hash; classify
success as tuple coherence only. This audit does not test the paper's
selection-frequency claims, historical parameter provenance, signer ASA,
or arbitrary-target ECDLP advantage `[pcc:unverified]`.

## Pre-outcome command amendment, 2026-12-25T16:27:58Z

The normalized Rust source and example were pushed at source commit
`5ff7e8b9753d39293c277bc5d9b8373e4b4c076e`; the module's SHA-256 is
`a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14`.
After `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` succeeds from
the repository root, use these exact commands from `suite/`, in order:

```sh
CARGO_HOME=/tmp/klepto_asa_cargo_home CARGO_TARGET_DIR=/Users/adamburan/cryptanalysis/suite/target cargo build --release --example klepto_secp1024_tuple_audit
CARGO_HOME=/tmp/klepto_asa_cargo_home CARGO_TARGET_DIR=/Users/adamburan/cryptanalysis/suite/target cargo test --release --lib paper_tuple_identity_controls -- --nocapture
/Users/adamburan/cryptanalysis/suite/target/release/examples/klepto_secp1024_tuple_audit
```

The build is preparatory; the targeted test is the first tuple-audit
execution. Preserve any failure exactly and do not revise the asserted
input after observing it `[pcc:unverified]`.
