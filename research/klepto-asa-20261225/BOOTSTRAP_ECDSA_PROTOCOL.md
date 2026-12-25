# Frozen signature-only Elligator2 ECDSA control

This is a planted correctness and detection-screen control for the
[ideal rank model](BOOTSTRAP_RESULT.md). The observable interface is exactly
388 low-S secp256k1 ECDSA signatures on one fixed message: 248 bootstrap
signatures followed by 140 payload signatures. Both honest and candidate
arms have the same counts and public key. No auxiliary point is emitted.
The decoder assumes an intact chronological stream and knows that positions
`0..247` are bootstrap and `248..387` are payload. The two arrays in the
research JSON represent that fixed temporal boundary, not a stage tag in
an ECDSA signature. Recovery from an unordered, unlabelled multiset is a
separate requirement `[pcc:unverified]`.
The fixed hidden planting seed has SHA-256 commitment
`b6b7da3e6bd0fc049d34f6a3842feb79c46ab7b3080aff29923227a05dc8d1c6`.
It is held in `/tmp/klepto_signature_bootstrap_seed_20261225.hex` until the
raw output root is committed and pushed. The seed is independent of any
published master `[pcc:unverified]`.

The source derives independent streams by HMAC-SHA-256 domain separation:
signing scalar `d`, clamped Curve25519 holder scalar `a`, fresh ephemeral
scalar `e`, torsion index, pad, and four nonce streams. It samples a
full-group Curve25519 point `E=[e]G+[t]T` until Elligator2 inverse succeeds,
then packs its representative as `4*rep+pad`. The signer and holder shared
abscissae must match. On bootstrap candidates it accepts a valid ECDSA
nonce iff a public SHA-256 row's parity on the 256-bit packing equals a
separate public SHA-256 bit of `r`. The next 140 signatures use the resulting
DH-derived HMAC key to select two public row parities of `d` per signature.
The honest arm signs with fresh unselected nonces. The generator independently
verifies every signature; internal trial counts are printed separately from
the public transcript `[pcc:unverified]`.

After freezing source and protocol in a pushed commit and passing the Git
checkpoint gate, run exactly:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_signature_only.py generate --seed-file /tmp/klepto_signature_bootstrap_seed_20261225.hex --output /tmp/klepto_signature_bootstrap_output_20261225.json
```

Record the raw byte length and SHA-256 in `BOOTSTRAP_ECDSA_ROOT.json`, commit
and push that root **before** deriving the holder scalar, invoking the
decoder, or revealing the seed. Then run `derive-holder`, using the same
hidden seed, to write a mode-0600 local holder-scalar file. The decoder must
use only that file and public transcript. It enumerates all bootstrap
solutions up to 4,096, maps valid packed representatives to points, derives
each DH key, solves payload GF(2) equations, and checks recovered scalars
against the public signing key. Abort rather than silently truncate the
candidate set. Verify all ordinary signatures and the frozen raw hash.
Finally reveal the seed and replay the generator against the committed root
`[pcc:unverified]`.
The post-root commands are:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_signature_only.py derive-holder --seed-file /tmp/klepto_signature_bootstrap_seed_20261225.hex --output /tmp/klepto_signature_bootstrap_holder_20261225.hex
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_signature_only.py decode --input /tmp/klepto_signature_bootstrap_output_20261225.json --root-file research/klepto-asa-20261225/BOOTSTRAP_ECDSA_ROOT.json --holder-secret-file /tmp/klepto_signature_bootstrap_holder_20261225.hex
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_signature_only.py replay --input /tmp/klepto_signature_bootstrap_output_20261225.json --root-file research/klepto-asa-20261225/BOOTSTRAP_ECDSA_ROOT.json --seed-file /tmp/klepto_signature_bootstrap_seed_20261225.hex
```

Record positive and negative outcomes, counts, costs, and limitations in
`BOOTSTRAP_ECDSA_RESULT.md`. The raw transcript is synthetic; repository
artifact-store access may still prevent publishing its bytes. The root and
seed permit byte-for-byte replay, but producer-authored replay is not an
independent signed verdict `[pcc:unverified]`.

The primary endpoint is signing-key recovery from **signatures only** with
the holder scalar, plus explicit count of any other matching packed points.
Secondary endpoints are bootstrap rank, free-bit enumeration, accepted
nonce trials, and signature verification. No stealth, exclusivity, timing,
reset, or curve-constant claim follows from a positive run. The ideal-rank
TV calculation does not transfer to real SHA-256 functions or the actual
elliptic-curve distribution without separate evidence `[pcc:unverified]`.
