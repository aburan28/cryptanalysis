# Parameterized synthetic challenger diagnostic

This is an exploratory output diagnostic, not a proof of SETUP
indistinguishability or an Elligator2 transport. Every empirical statement is
`[pcc:unverified]`. The [protocol](CHALLENGER_PROTOCOL.md) and
[evaluator](challenger_bench.py) were committed at `821391d937` and
`a23bfdcc775166081f8cbec401ac3ea56a8d0cd0` before the retained run.
The 1,100,570-byte output hash
`14907cf14bfde243776cd0b2f62b87d2c9460f1706441e58bb61d192cc7d280d`
was committed at `bc5151d9ad1e3c58c6e766c6d13b2e05e737014a` before the
[seed reveal](CHALLENGER_REVEAL.json). The source, revealed seed and
`python3 research/klepto-asa-20261225/verify_challenger.py` regenerate and
check the root. Replay is self-authored correctness evidence, not an
independent signed verdict.

## ECDSA output sample

The evaluator generated 1,024 honest and 1,024 selected low-S secp256k1
signatures for each `b in {1,2,4}` and checked all 4,096 signatures with
`cryptography` `[pcc:unverified]`. Candidate nonces were independent uniform
nonzero scalars in each arm. The selected predicate compared `b` hidden HMAC
bits with `b` public `r`-derived row parities of a synthetic signing scalar.
An independent X25519 ephemeral shared secret was assumed available to the
holder; its transport was not implemented.

| Bits `b` | Candidates for 1,024 outputs | 32-bin empirical TV | Chi-square `p` | KS `D` | KS `p` | Holm-adjusted `p` values |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,993 | 0.10840 | 0.26997 | 0.03223 | 0.65005 | 1.0, 1.0 |
| 2 | 4,121 | 0.11426 | 0.24284 | 0.04297 | 0.29252 | 1.0, 1.0 |
| 4 | 16,929 | 0.10352 | 0.21343 | 0.03125 | 0.68729 | 1.0, 1.0 |

These are `r`-marginal sample statistics, not population TV or full-signature
tests `[pcc:unverified]`. The 32-bin TV includes sampling noise from two
finite independent arms. The six p-values were adjusted by the predeclared
Holm rule. No equivalence margin or power against arbitrary black-box
distinguishers was established. The public outputs reveal no known nonce
interval or nonce bits; an HNP lattice margin is **not applicable**, and no
lattice recovery was attempted.

## Abstract byte channel

The byte-channel control compared 4,096 uniform 256-bit strings with 4,096
raw canonical representatives and 4,096 abstract padded strings
`4*representative+pad` `[pcc:unverified]`. The exact support calculations are
independent of the sample: for `p=2^255-19`, raw representative support size
is `2^254-9`, so TV from uniform 256-bit strings is `3/4+9/2^256`.
Appending an independent uniform two-bit pad yields support size
`2^256-36`, so its exact byte-channel TV is `36/2^256`. This says nothing
about whether real Elligator2 point representatives can carry and recover
those padding bits under the intended signature transport.
The [stealth-TLS embedding analysis](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf#page=15)
uses the same abstract two-bit expansion and separately warns about subgroup
handling and timing for genuine Curve25519 point encodings.
FactorDB [fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680)
returned status `P` for `2^255-19` on 2026-12-25.

| Byte channel versus uniform | Top-two-bit empirical TV | Chi-square `p` | KS `D` | KS `p` |
| --- | ---: | ---: | ---: | ---: |
| Raw representatives | 0.75122 | 0 (numeric underflow) | 0.75146 | 0 (numeric underflow) |
| Abstract padded | 0.02905 | 0.04411 | 0.01733 | 0.56362 |

The padded chi-square value is below 0.05 in this single sample despite the
tiny exact support bias. It is an ordinary possible false positive under the
near-uniform byte model, and it is not evidence of a discovered structural
flaw `[pcc:unverified]`. The raw range is decisively distinguishable.

## Trial cost and detection

| `b` | Ideal geometric mean trials | Trial-count TV versus one trial | Fixed batch `L` | Scalar multiplications for 1,024 outputs |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 0.5 | 50 | 51,200 |
| 2 | 4 | 0.75 | 121 | 123,904 |
| 4 | 16 | 0.9375 | 538 | 550,912 |

`L` is the least integer satisfying `1024*(1-2^-b)^L <= 2^-40`. This is a
full-session union bound under independent ideal Bernoulli acceptance. It
charges candidate scalar multiplications but does not measure wall-clock,
memory, cache behavior, scheduling, or a constant-time implementation.
There is no multi-target amortization in this test. A finite precomputed
pool would separately need a saved-state reset analysis.

## Decision and artifact status

The raw representative encoding fails the ideal black-box string game. The
selected `r` marginals remain inconclusive in these samples; a full ECDSA
output game, owner-known-key detector, ephemeral transport and reset-safe
timing design remain open. None of these observations establishes a
curve-constant weakness or an end-to-end asymmetric SETUP.

The repository's required artifact store still blocks raw publication.
`artifacts.py push /tmp/klepto_asa_challenger_output.json` returned S3
`403 Forbidden` on `head-object`; a write-once `put-object --if-none-match
'*'` returned `AllAccessDisabled`. The raw file is therefore absent from
the PR tip. The committed root and revealed seed allow exact regeneration,
but do not satisfy the S3 artifact receipt requirement. The PR remains draft.

## Later replay and independent statistic check, 2026-12-25T18:51:18Z

The frozen raw file remained at `/tmp/klepto_asa_challenger_output.json`:
1,100,570 bytes, independently rehashed to the committed root
`14907cf14bfde243776cd0b2f62b87d2c9460f1706441e58bb61d192cc7d280d`.
The pinned `/usr/local/bin/python3.13` environment reported Python 3.13.1,
cryptography 48.0.0, NumPy 2.4.0, and SciPy 1.15.3. After the Git checkpoint
gate, `verify_challenger.py` (SHA-256
`7e7db54ce96b8290699de765a39fa44018377ced7d2543cc292800f92383b245`)
exited zero, regenerated the same root from the revealed seed, and reported
4,096 library-verified synthetic signatures over arms `1,2,4`. This is a
same-producer replay, not an independent execution certificate
`[pcc:unverified]`.

A separate standard-library-only calculation read the frozen raw JSON and
recomputed the histogram TV as half the sum of absolute bin-frequency
differences. It recomputed two-sample KS `D` by sorting each sample and
taking the maximum empirical-CDF gap after each distinct value. For ECDSA
`r`, the bins were `r mod 32`; for the byte controls, they were the top two
bits. The recalculated `(TV,D)` pairs matched the stored values exactly:
`b=1` `(0.1083984375,0.0322265625)`, `b=2`
`(0.1142578125,0.04296875)`, `b=4`
`(0.103515625,0.03125)`, raw Elligator-range bytes
`(0.751220703125,0.75146484375)`, and abstract padded bytes
`(0.029052734375,0.017333984375)` `[pcc:unverified]`.

This independent recalculation checks only the five frozen sample
statistics. It does not independently verify SciPy's p-values, turn a
finite-bin TV into a population TV, establish equivalence, or repair the
missing S3 artifact receipt or full-output SETUP game
`[pcc:unverified]`.
