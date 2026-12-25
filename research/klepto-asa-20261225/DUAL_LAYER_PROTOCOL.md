# Frozen dual-layer signature-only control

The [ordered bootstrap](BOOTSTRAP_ECDSA_RESULT.md) recovered a planted
signing key but failed an [unlabelled shuffle](BOOTSTRAP_UNORDERED_RESULT.md).
This control removes the stage boundary: **every one** of 248 low-S
secp256k1 ECDSA signatures carries one public GF(2) equation for a packed
Elligator2 ephemeral point `E` and two holder-keyed equations for the
signing scalar `d`. A candidate nonce is accepted only when all three
predicates hold; the honest arm signs with fresh unselected nonces. There
are no auxiliary bytes, stage tags, or temporal framing in the `(r,s)`
output. The fixed message, public key, and count match across arms
`[pcc:unverified]`.

The new withheld planting seed is held in
`/tmp/klepto_dual_layer_seed_20261225.hex`; its SHA-256 commitment is
`238f62cae0dc9fb3a8ba989343fda232d69dd63084b5db55275198cd50d37129`.
It is independent of previous study seeds. The signer samples a full-group
Curve25519 point `E=[e]G+[t]T` until its Elligator2 inverse exists, packs
`4*rep+pad`, derives the payload selector key from `[e]A`, and accepts
ECDSA candidates satisfying both layers. The holder gets only its private
Curve25519 scalar and the public signatures. It solves 248 bootstrap
equations, enumerates every packed `E` candidate up to 4,096, computes
each holder DH key, solves 496 payload equations, and validates a recovered
scalar against the published signing public key. A fixed shuffled order of
all 248 signatures, an honest-arm decode, and one independently derived
wrong-holder scalar are controls. Abort on candidate-cap overflow
`[pcc:unverified]`.

Freeze this protocol and source in a pushed commit, then pass the Git
checkpoint gate and generate exactly:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/dual_layer_signatures.py generate --seed-file /tmp/klepto_dual_layer_seed_20261225.hex --output /tmp/klepto_dual_layer_output_20261225.json
```

Record byte length and SHA-256 in `DUAL_LAYER_ROOT.json`, commit and push
that root before deriving holder scalars, decoding, or revealing the seed.
Then execute:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/dual_layer_signatures.py derive-holder --seed-file /tmp/klepto_dual_layer_seed_20261225.hex --holder-output /tmp/klepto_dual_layer_holder_20261225.hex --wrong-output /tmp/klepto_dual_layer_wrong_20261225.hex
/usr/local/bin/python3.13 research/klepto-asa-20261225/dual_layer_signatures.py decode --input /tmp/klepto_dual_layer_output_20261225.json --root-file research/klepto-asa-20261225/DUAL_LAYER_ROOT.json --holder-secret-file /tmp/klepto_dual_layer_holder_20261225.hex --wrong-holder-file /tmp/klepto_dual_layer_wrong_20261225.hex
/usr/local/bin/python3.13 research/klepto-asa-20261225/dual_layer_signatures.py replay --input /tmp/klepto_dual_layer_output_20261225.json --root-file research/klepto-asa-20261225/DUAL_LAYER_ROOT.json --seed-file /tmp/klepto_dual_layer_seed_20261225.hex
```

The primary endpoint is one signing key recovered by the correct holder
from both original and fully shuffled candidate signatures, with no
recovery on the honest arm. Secondary endpoints are bootstrap rank,
candidate point/key counts, wrong-holder result, all-signature ECDSA
verification, nonce trials, point attempts, and byte-exact seed replay.
This is one planted correctness control. It does **not** prove full-output
indistinguishability, asymmetric exclusivity, timing stealth, reset survival,
or a curve-constant backdoor. The ideal 248-row public-TV calculation from
the earlier model is not automatically an advantage bound for real SHA-256
and ECDSA `[pcc:unverified]`.
