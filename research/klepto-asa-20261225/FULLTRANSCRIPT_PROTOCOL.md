# Synthetic augmented ECDSA session: frozen protocol

Frozen 2026-12-25T15:54:45Z before an evaluator run. The seed commitment,
workload, response schema, controls, and stop rule are fixed here. This is a
synthetic correctness experiment on an invented augmented interface. It is
not standard ECDSA, a deployed signer test, or evidence of a working SETUP
`[pcc:unverified]`.

## Input custody and exact workload

`FULLTRANSCRIPT_MANIFEST.json` commits to one 32-byte secret seed held only
at `/tmp/klepto_fulltranscript_seed_20261225.bin` until the output root is
committed. Derive each `rand` 0.8 `StdRng` seed as
`HMAC-SHA-256(seed, "klepto-fulltranscript-v1|" || domain)`, with distinct
domains `signing`, `holder`, `wrong-holder`, `fullgroup`, `pad`, `cover`, and
`nonce`. Public master points do not determine the planted signing scalar.
Use secp256k1, the exact UTF-8 manifest message, and 150 valid low-S
signatures per arm. The honest and candidate nonce streams are two copies
of the same initial `nonce` stream; no identical nonce is intentionally
reused *within* an arm. This pairing is a correctness control, not an
independent-sample distribution study `[pcc:unverified]`.

## Two explicit interfaces

The strict ECDSA interface returns only `(r,s)` on `sign`; an extra field
distinguishes it by response syntax with one query. The *augmented* control
has `start_session -> aux[32]` exactly once, then
`sign(message) -> (r[32],s[32])` for each call. The honest augmented endpoint
samples `aux` uniformly from 256-bit strings, holds it fixed during the
session, and signs with independently drawn valid nonces. It has no
decoding key. The candidate uses the identical response schema and holds
its own `aux` fixed during the session. Both arms expose no nonce trial
count through the schema; internal trial counts are recorded separately.
This model specifies no wall-clock, cache, power, or error-response cover
law, so passing its fixed controls cannot establish full-output stealth
`[pcc:unverified]`.

## Candidate point and signing law

Derive the holder scalar from 32 `holder` bytes using RFC 7748 clamping;
derive an independent wrong-holder scalar the same way. Use the
Curve25519 generator at Montgomery abscissa 9 and the exact order-eight
torsion generator from `klepto_asa`. The `fullgroup` stream samples a scalar
uniformly in `[0,l)` by masked 253-bit rejection and a uniform torsion
index in `[0,8)`. Form `E=[e]G+T`, reject until its Elligator inverse is a
canonical representative, and additionally reject `e=0` or a zero DH
shared point. Record every inverse-point attempt and scalar draw, including
extra rejected cases. This extra condition makes the retained law different
from the ideal full-group law in `FULLGROUP_RESULT.md`; do not transfer the
exact `36/2^256` TV identity to this experiment `[pcc:unverified]`.

Set `A=[a]G`, derive the signer point `[e]A` and holder point `[a]E`, and
require equality of their abscissae. Derive the 32-byte selector key as
`SHA-256("klepto-fulltranscript-k-v1|" || x_shared_le32)`. Take two
independent low pad bits from `pad`, form the 32-byte little-endian `aux`
encoding of `4*representative+pad`, and have the holder decode by dropping
those two bits and applying the direct Elligator map. This is full-point
Curve25519 arithmetic with an RFC 7748-shaped holder scalar; it is not a
library-level X25519 interoperability proof `[pcc:unverified]`.

For each candidate secp256k1 nonce `k`, compute canonical ECDSA `(r,s)`
on the manifest message. Let the two row vectors be
`SHA-256("row-v1" || j || r_be32)` for `j=0,1`; let the two selector bits be
the low bits of `HMAC-SHA-256(K, "bit-v1" || r_be32)`. Keep a candidate only
when those selector bits equal the two row parities against signing scalar
`d`; reject zero `r` or `s`; normalize to low-S. The honest arm uses its
own copy of the nonce stream without that selection predicate. Every
signature must pass the repository ECDSA verifier `[pcc:unverified]`.

## Decoder, controls, and output freeze

The holder reads `aux`, reconstructs `E`, obtains `K`, and solves the two
GF(2) rows per signature, without using generation order. Require rank 256
and a recovered scalar whose public point equals the generated signing
point, including reverse order and removal of the first ten generated
signatures. The independent wrong-holder scalar must not yield that public
point. Record the honest and candidate complete response bytes, valid
signature counts, candidate nonce counts, full-group rejection ledger,
rank, and all correctness booleans in canonical JSON. Freeze and commit its
SHA-256 output root **before** revealing the planting seed; keep the raw
JSON outside Git. Reveal only after the root is frozen, then replay from the
revealed seed and compare the root. No population TV, p-value, timing,
HNP gain, asymmetric exclusivity, or SETUP claim follows from a single
planted session `[pcc:unverified]`.

Run only after the manifest, protocol, source, and exact command are pushed
and `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` succeeds. Stop if
the seed hash differs, either DH point is invalid, response schemas differ,
a signature fails, rank or public-key check fails, or wrong-holder recovery
succeeds. S3 artifact custody currently returns 403, so this control may be
reported only as a reproducible fixed-case result; a retained benchmark
requires restored custody and a fresh preregistered run `[pcc:unverified]`.

## Pre-outcome resource amendment, 2026-12-25T15:56:48Z

Abort rather than continue indefinitely if the candidate arm consumes more
than 10,000 nonce candidates before 150 accepted signatures or the
full-group point source consumes more than 10,000 inverse attempts before
an acceptable nonzero-`e` DH point. Count those as censored control failures,
not mathematical impossibility. No evaluator outcome preceded this amendment
`[pcc:unverified]`.

## Pre-outcome command amendment, 2026-12-25T16:05:31Z

The source commit `fdbb287855` builds as a release example. From the
repository root, after a successful Git-transport checkpoint gate, run this
exact single evaluator command:

```sh
/Users/adamburan/cryptanalysis/suite/target/release/examples/klepto_fulltranscript_control --seed-file /tmp/klepto_fulltranscript_seed_20261225.bin --out /tmp/klepto_fulltranscript_output_20261225.json
```

The runner prints the SHA-256 of its canonical JSON output. Verify that
digest independently against the output file, then commit only the output
root and a scoped result note. Do not commit the raw output or reveal the
seed until the output-root commit is pushed. This command freezes a local
correctness control; no population benchmark is run `[pcc:unverified]`.

## Pre-verifier command, 2026-12-25T16:12:45Z

After the output root and seed reveal, build the separately sourced Rust
`klepto_fulltranscript_openssl_verify` example and push it before execution.
It must first check the frozen raw JSON hash, then ask the host OpenSSL
`dgst -sha256` implementation to verify all 300 `(r,s)` pairs against the
published secp256k1 public point and manifest message. A deliberately
corrupted first signature must be rejected. Run after the checkpoint gate:

```sh
/Users/adamburan/cryptanalysis/suite/target/release/examples/klepto_fulltranscript_openssl_verify --raw /tmp/klepto_fulltranscript_output_20261225.json
```

This independent backend checks ECDSA validity only. It cannot certify the
Curve25519 transport, holder decoder, or full-output stealth
`[pcc:unverified]`.
