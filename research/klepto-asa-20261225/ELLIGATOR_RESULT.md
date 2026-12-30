# Curve25519 Elligator2 point-source control

This synthetic-only point-map diagnostic corrects the scope of the earlier
abstract byte-channel result. It tests a real Elligator2 direct/inverse map
and X25519 DH compatibility, but does not place an ephemeral into ECDSA
signatures. All empirical claims are `[pcc:unverified]`.

## Custody and replay

The [protocol](ELLIGATOR_PROTOCOL.md) and
[evaluator](elligator_point_study.py) were pushed before the retained run.
The evaluator matched all 257 published
[direct vectors](https://elligator.org/vectors/curve25519_direct.vec) and 545
[inverse vectors](https://elligator.org/vectors/curve25519_inverse.vec), whose
SHA-256 digests are pinned in the protocol `[pcc:unverified]`. The 138,654-byte
canonical output SHA-256 root
`d0008754c838267da0b4245a0b9eeb7a1ad47a8db7466459422b8fdac73ec0d9`
was pushed in commit `4c62bf0714` before the
[seed reveal](ELLIGATOR_REVEAL.json). The environment was Python 3.13.1,
cryptography 48.0.0, NumPy 2.4.0 and SciPy 1.15.3.

To replay, fetch the two linked vector files, check their pinned hashes, and
run `python3 research/klepto-asa-20261225/verify_elligator.py
--direct-vectors PATH --inverse-vectors PATH`. The verifier regenerates the
root and checks every subgroup result with a separate x-only Montgomery
ladder, rather than the evaluator's affine group law. This remains a
self-authored replay, not a signed independent verdict.

## Structural subgroup distinguisher

Each arm retained 512 Elligator-invertible points, appended two independent
random high bits, and passed curve-equation and inverse/direct round-trip
checks `[pcc:unverified]`. The public detector decodes the padded string to a
point and tests whether multiplication by the prime subgroup order `l`
gives the identity.

| Point source | Candidates for 512 | In prime subgroup | Padded top-two-bit TV vs. uniform | Chi-square `p` | KS `D`, `p` |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform canonical representative | 512 | 62 | 0.04688 | 0.35468 | 0.06250, 0.25906 |
| Ordinary X25519 public point | 1,013 | 512 | 0.04492 | 0.38277 | 0.04688, 0.61012 |
| X25519 point plus random 8-torsion | 996 | 54 | 0.04102 | 0.51755 | 0.05273, 0.45931 |

The simple byte marginals did not reject in this sample, yet subgroup
membership separated the ordinary X25519 arm perfectly from the 512-point
uniform control: 512/512 versus 62/512 `[pcc:unverified]`. The observed
control false-positive fraction is 0.1211; this is an empirical diagnostic,
giving a sample true-positive minus false-positive difference of 0.8789.
This is not a claim of an exact population advantage. Padding the high two bits
alone therefore does not hide an ordinary prime-subgroup X25519 public point
from a detector that knows the Elligator map.

The torsion-mixed arm had subgroup pass count 54/512. Its retained torsion
indices were `[54,82,56,53,71,74,55,67]`; eligibility rejection changed
the initially uniform index counts `[pcc:unverified]`. The independent ladder
reproduced the subgroup counts 62, 512 and 54. This removes the *specific*
prime-subgroup fingerprint in the sample; it does not establish that the
mixed output law is uniform or computationally indistinguishable from it.
The seed-derived clamped X25519 scalar law and conditional inverse-map
acceptance remain in the distributional analysis.

## DH and cost boundary

The mixed public point is `E+[j]T` for a public point `T` of exact order
eight. The evaluator checked `8T=O`, `4T!=O`, and all eight multiples
distinct. Because an X25519 clamped scalar annihilates 8-torsion, the
holder's X25519 exchange with the mixed public abscissa matched the
signer's exchange with the original ephemeral on all 512 retained cases
`[pcc:unverified]`. This is a component correctness control. It does not
provide an ECDSA signature carrier for that point.

The full cold construction charges 1,013 or 996 candidate key generations
for the respective 512 retained X25519 arms, inverse-map work and rejection,
point addition for the mixed arm, and 512 library DH comparisons. The run
does not measure wall-clock timing, cache behavior or memory, and gives no
constant-time claim. The subgroup check is public point arithmetic; it is
much stronger than a top-bit histogram and needs to be part of any black-box
SETUP detector.

[RFC 7748](https://www.rfc-editor.org/rfc/rfc7748) specifies Curve25519 and
X25519. [Elligator's map description](https://elligator.org/map) gives the
direct/inverse formulas, and the
[stealth-TLS embedding analysis](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf#page=15)
separately notes subgroup and timing handling. FactorDB returned status `P`
on 2026-12-25 for `p=2^255-19`
([fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680))
and for `l=2^252+27742317777372353535851937790883648493`
([fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418)).

## Evidence classification and blocker

The vector matches and DH agreement are planted component checks. The
prime-subgroup detector is a natural structural mechanism in this synthetic
point-source game. The mixed arm is an inconclusive candidate for
indistinguishability. There is no end-to-end SETUP, signature carrier,
timing-safe implementation, or curve-constant trapdoor result.

The required S3 artifact store again blocked raw publication:
`artifacts.py push` returned `403 Forbidden` on `head-object`, and a
write-once `put-object --if-none-match '*'` returned `AllAccessDisabled`.
Only the root, disclosed seed and source are in the PR tip. The raw object
can be regenerated but lacks the required S3 receipt, so the PR stays draft.
