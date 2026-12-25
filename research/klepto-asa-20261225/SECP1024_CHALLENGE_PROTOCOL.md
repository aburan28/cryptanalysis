# Synthetic secp1024k1-B: arbitrary-target trapdoor challenge

This is a falsification protocol for the **paper-defined synthetic** `b=7`
tuple, not a claim that SEC 2 published a 1,024-bit curve. The pinned tuple
source is `suite/src/cryptanalysis/klepto_asa/secp1024_tuple.rs`, SHA-256
`a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14`.
Its [fixed audit](SECP1024_TUPLE_RESULT.md) checks the displayed generator
and order. FactorDB rechecked the field modulus as `P`,
[fid 1100000016600703251](https://factordb.com/index.php?id=1100000016600703251),
and the stated order as `P`,
[fid 1100000016600706019](https://factordb.com/index.php?id=1100000016600706019),
at 2026-12-25T18:29:47Z and 18:30:02Z respectively. These are external
prime-status records, not a historical provenance certificate
`[pcc:unverified]`.

## Challenge ceremony

1. A claimant first commits to the exact trapdoor material, solver source,
   setup state, and claimed cost model. Record a SHA-256 commitment, UTC
   timestamp, allowed preprocessing, peak memory, and whether the claim is
   single-target or multi-target. Do this **before** the challenge seed exists.
2. Draw a fresh 32-byte public seed from an independently witnessed source.
   The verifier uses SHAKE256 with the pinned domain and counter to draw
   1,024-bit field-abscissa candidates; reject values outside the field and
   nonresidue curve right sides. The first accepted abscissa defines the
   coordinate-only target `Q_x`. No scalar is planted or known to the
   challenger. Every solver arm receives the same target and tuple.
3. Freeze the canonical challenge JSON and its SHA-256 root before a solver
   output. The claimant returns a scalar `k` with `1<=k<n`; an independent
   verifier accepts exactly when `x([k]G)=Q_x`. Either sign is accepted.
   Freeze the claimed scalar and its output root before revealing any
   private setup material. Replay on a separate arithmetic backend.
4. Charge all symbolic setup, precomputation, rejected targets, solver
   operations, memory, and verification. Compare with same-target
   automorphism-aware rho and the best applicable known IC method. Report
   cold and explicitly amortized multi-target costs separately. A single
   verified answer establishes a solved target, not a parameter-specific
   trapdoor or a security exponent. Growing-size evidence on fresh curve
   families and untouched target holdouts is required for a performance
   claim `[pcc:unverified]`.

The public seed and a deterministic map make the target law replayable.
The current repository has **no committed trapdoor claimant**. A practice
seed generated after this source freeze is only a verifier correctness
control and cannot satisfy step 1 retroactively. This harness does not
test signer-side nonce/DRBG substitution or historical parameter custody.

## Frozen tool run

Commit and push this protocol with `secp1024_challenge.py` before its first
execution. Then run these exact controls from the repository root:

```sh
python3 research/klepto-asa-20261225/secp1024_challenge.py selftest
python3 research/klepto-asa-20261225/secp1024_challenge.py generate --public-seed-hex 7c1959448d50d974e9fb8753e7e258a6518c778cc19e927a123b22357a88ff82 --out /tmp/secp1024_practice_challenge_20261225.json
```

The second command creates a **public practice target**; the seed is fixed
here before output and is not an unpredictable beacon. Record source
commit/hash, UTC time, exact outputs and file root in
`SECP1024_CHALLENGE_RESULT.md`. Do not call the practice run a trapdoor
test. A live challenge requires the external claimant commitment and a
new witnessed seed `[pcc:unverified]`.

## Pre-arithmetic compatibility amendment, 2026-12-25T18:32:52Z

The first frozen `selftest` invocation on source commit `18887cdc52`
exited 1 before `load_tuple` or any curve arithmetic. Host Python 3.9.6
raised `TypeError: unsupported operand type(s) for |: 'types.GenericAlias'
and 'NoneType'` while evaluating the `Point` type alias. The sole source
change is `typing.Optional[tuple[int,int]]` in place of the newer union
syntax. Preserve that failure as an execution result. After the amended
source is committed and pushed, rerun the same two commands above in the
same order; the challenge law, seed, and assertions are unchanged
`[pcc:unverified]`.
