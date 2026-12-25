# Synthetic augmented-session output-root freeze

At 2026-12-25T16:06:59Z, the single evaluator command frozen in
[FULLTRANSCRIPT_PROTOCOL.md](FULLTRANSCRIPT_PROTOCOL.md) exited zero on
source commit `6aa5609b26`. It wrote 44,160 bytes of canonical JSON to the
local, untracked path `/tmp/klepto_fulltranscript_output_20261225.json`.
The runner printed SHA-256
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`;
an independent `shasum -a 256` invocation on that file returned the same
root. At this root-freeze commit, the planting seed was withheld. It freezes the root
before reveal; no population, timing, stealth, exclusivity, or SETUP claim
is made `[pcc:unverified]`.

The raw JSON is not committed because repository data files belong in the
artifact store, which currently returns 403. This is a fixed correctness
control with source-and-seed replay after reveal, not a raw-custodied
benchmark `[pcc:unverified]`.

## Seed reveal and scoped fixed-case result, 2026-12-25T16:08:05Z

The output-root commit `515aa9016b` was pushed before this reveal. The
synthetic 32-byte planting seed is `f4a806bb18227827d993fcfd24beb2ade973f6a66131a707beb9ad2b73230a12`; its SHA-256 matches the
manifest commitment. This is a synthetic replay key, not a production key.
The frozen JSON contains 150 honest and 150 candidate signatures under the
same response schema. The candidate used 662 nonce candidates,
2 full-group point attempts, and 3 masked scalar draws; the
retained torsion index was 6. The holder row rank was 256, and the
recovered public key matched in original order, reverse order, and after
removing the first ten generated signatures (rank 256). The wrong holder
had rank 254 and did not match the signing public key. These are one planted
correctness control, not independent samples or an asymmetric-exclusivity
proof `[pcc:unverified]`.

## Source replay, 2026-12-25T16:10:09Z

After the reveal commit `c832171fb9` was pushed, the same release example
was rerun with the revealed seed and a separate output path. Both the runner
and a separate `shasum -a 256` invocation returned the frozen root
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`;
`cmp -s` found the original and replay files byte-identical. This is
deterministic replay by the same producer and executable, not independent
verification of the ECDSA or Curve25519 arithmetic `[pcc:unverified]`.

## OpenSSL signature check, 2026-12-25T16:14:01Z

The separate Rust driver and command were pushed at `6122063a86` before
execution. It checked the raw JSON against the frozen root, converted each
pair to DER, and invoked OpenSSL 4.1.0 `dgst -sha256` with the secp256k1
public point and frozen message. OpenSSL accepted all 300 signatures (150
per arm) and rejected one deliberately corrupted signature. This is an
independent backend check of ECDSA signature validity, not of Elligator
inversion, DH agreement, GF(2) recovery, timing, or owner-known-key stealth
`[pcc:unverified]`.

## Cross-arm pairing audit, 2026-12-25T18:23:22Z

A separate read-only check rehashed the local 44,160-byte JSON to the
frozen root above and compared canonical `(r,s)` pairs. The honest and
candidate arms each contain 150 signatures, with **34 exact pairs shared
across arms** and none at the same list position. This is expected from
the [frozen protocol](FULLTRANSCRIPT_PROTOCOL.md): both arms clone the
same initial `nonce` stream, and the candidate selects a subset of its
successive valid signatures. In an ideal independent two-bit selector,
the number shared with the honest stream's first 150 would have mean
`150/4=37.5`; 34 is one fixed observation, not a PRF test.

For comparison, two genuinely independent 150-signature arms on this
same key and message, each drawing uniform valid ECDSA nonce scalars,
would have probability at most `2*150^2/(n-9)`, about `3.8863e-73`, of
even **one** identical low-S signature. A fixed `(r,s)` and owner key
determine the nonce up to sign, so at most two nonce scalars lead to it.
The 34 overlaps therefore expose the *paired test harness* if both arm
outputs are supplied together. A standard single-hidden-arm detection
game never supplies that pair, so this is not an ASA byte-output
distinguisher. The frozen pair is a correctness control and must not be
treated as independent samples for a two-arm population test
`[pcc:unverified]`.

## State exposure and trial-count limits

The evaluator creates the signing scalar `d`, holder scalar `a`, ephemeral
scalar `e`, and selector key `K` inside one process. Its wrong-holder check
tests only one independent scalar against this fixed transcript. It does
not model a device owner inspecting code or memory after signing, and it
does not establish Young–Yung asymmetric exclusivity or survival under
reverse engineering. In this simulator, an observer with process-state
access can read `d` directly. A split signer/holder implementation and a
stated owner observation game are required before making either claim
`[pcc:unverified]`.

The candidate consumed 662 nonce candidates for 150 accepted signatures.
The honest arm did not record its nonce-candidate count, so 662 cannot be
treated as a measured timing ratio. If exact candidate counts were exposed,
the selector would give a structural distinguisher: in an idealized
independent two-bit rejection model, one acceptance takes a geometric
number of trials with success probability 1/4, whereas an honest signer
without that rejection takes one valid-nonce trial. The total candidate
count in this one replay is an internal ledger, not an observable in the
frozen augmented response schema. No wall-clock, cache, power, or
constant-time cover implementation was measured `[pcc:unverified]`.

## Conditional auxiliary-byte law

Let `R = 2^254 - 9` be the number of canonical Elligator representatives,
and let `t` be the number of order-eight torsion points in the image of the
direct map. The sampler draws a uniform full-group point before inversion;
its `e=0` rejection removes exactly those `t` image points. Assuming the
claimed direct/inverse bijection and ideal uniform source, the accepted
representative is uniform on `R-t` values. Independent uniform two-bit
padding therefore gives an `aux[32]` uniform on `4(R-t)` byte strings. Its
total variation distance from an honest uniform 256-bit auxiliary field is
exactly `(36+4t)/2^256`, hence between `36/2^256` and `68/2^256` because
`0 <= t <= 8`. This refines the earlier unconditioned full-group formula;
it is a conditional algebraic identity, not a measured byte law for
`StdRng`, a full-output stealth theorem, or a proof about the signature
selection channel `[pcc:unverified]`.

The [frozen exhaustive torsion control](TORSION_IMAGE_RESULT.md) found
`t=3` for this implementation: image membership at indices `2,4,6` of
its fixed order-eight generator. Under the same ideal source and global
map-bijection assumptions, the conditional formula above specializes to
`48/2^256`; no full-transcript inference follows `[pcc:unverified]`.
