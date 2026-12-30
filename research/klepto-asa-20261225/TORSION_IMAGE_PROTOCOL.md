# Elligator eight-torsion image: frozen exact control

Frozen 2026-12-25T16:44:28Z before the first enumeration. The existing
Curve25519 direct/inverse and full-group arithmetic are pinned at commit
`df70ec56cc6321cd4dfba92b7206ea15810e6d3b`, module SHA-256
`d6b32a579f461d09cdbaf343a7686dbcc2c3fbc9b18a073aaed0e1bf1db4301d`.
The public `fullgroup_control(e,t,40)` already constructs `[e]G+[t]T`,
checks the holder DH identity, and, on accepted points, checks
`direct(inverse(P))=P`. Do not alter that module for this enumeration
`[pcc:unverified]`.

Add only a Rust example that evaluates `fullgroup_control(0,t,40)` once
for each `t=0,1,...,7` in that fixed order and prints the eight Boolean
results and their count in one deterministic JSON line. No RNG, secret
scalar, user signature, or external system is involved. The eight cases
are the complete torsion subgroup under the module's verified order-eight
generator condition. Abort on any assertion failure or output-schema
deviation. Freeze the exact source commit and command in a dated
pre-outcome amendment, push both, and pass the Git checkpoint gate before
the first run `[pcc:unverified]`.

The target is `t`, the number of torsion points in the claimed Elligator
image. If the global map bijection and ideal uniform full-group source
hold, the integrated signer's `e=0` rejection leaves `R-t` accepted
representatives, where `R=2^254-9`; independent two-bit padding then has
exact support TV `(36+4t)/2^256` against uniform 256-bit strings. A fixed
eight-point Rust enumeration checks this implementation's torsion branch;
it does not prove the global bijection, actual RNG law, DH secrecy, or
full-transcript indistinguishability `[pcc:unverified]`.

FactorDB was checked before work. The Curve25519 field modulus and prime
subgroup order returned `P`, respectively fids `1100000000294462680`
and `1100000001059905418`, rechecked 2026-12-25T16:44:14Z. Recheck before
reporting; do not redo their primality tests `[pcc:unverified]`.

## Pre-outcome command amendment, 2026-12-25T16:45:20Z

The enumerator was pushed at source commit
`3113e4e3215323b40f049501f8516c99b8a26d84`, source SHA-256
`e94c6371b860b1d65c94b541aad899bfc5288b7e0424e64d7f610147e63e7db0`.
After `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` from the
repository root, run these commands in order from `suite/`:

```sh
CARGO_HOME=/tmp/klepto_asa_cargo_home CARGO_TARGET_DIR=/Users/adamburan/cryptanalysis/suite/target cargo build --release --example klepto_torsion_image
CARGO_HOME=/tmp/klepto_asa_cargo_home CARGO_TARGET_DIR=/Users/adamburan/cryptanalysis/suite/target cargo test --release --lib klepto_asa -- --nocapture
/Users/adamburan/cryptanalysis/suite/target/release/examples/klepto_torsion_image
```

The build and module tests are preparatory controls; the last command is
the first torsion-image enumeration. Preserve and report the exact output
line and its SHA-256 before drawing the ideal-support inference
`[pcc:unverified]`.
