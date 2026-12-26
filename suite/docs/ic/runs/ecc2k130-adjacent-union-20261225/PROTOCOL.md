# Prospective adjacent-Frobenius union screen

Status: frozen before outcomes. This is a factor-base enlargement screen, not
an ordinary-target relation experiment or a claimed ECC2K-130 attack.

## Hypothesis and exact inputs

On `E: y² + xy = x³ + 1` over the published `GF(2^131)`, set
`T(P)=P+Frob(P)`. For nonzero `x(P)`, binary group addition predicts
`x(T(P))=x(P)+1/x(P)`. In the prime subgroup, `T(P)=[1+lambda]P`.
Consequently, `F ∪ T(F)` may contain more signed points without more
independent factor-log columns. The baseline F is the complete projected
normal-weight-at-most-five census in the adjacent
`ecc2k130-weight5-census-20261225` directory: 1,181,807 distinct projected
orbit keys and 309,633,434 signed points. Its committed summary SHA-256 is
`3805f2ea32eb55bb513c26ce03e003769aadfb12d88767e24abb1423c5017ac1`;
37 shard hashes are frozen in its five batch manifests. The original 37 TSV
shards under `.resume/weight5-census` are inputs. No target points or random
seeds are used.

## Controls, workload and acceptance

First, a Rust exact-field unit test checks the formula against group
`P+Frob(P)` and `[1+lambda]P` on the published generator and target, and
checks projected weight-two rational lifts and exceptional `x=0,1` behavior.
Any mismatch rejects the formula. Second, a native Rust read-only census
processes all 37 existing weight-five shards in index order. It validates
their SHA-256s and projected-key format, maps each projected x through
`x+1/x`, and normalizes its Frobenius orbit. Count distinct transformed
keys, overlap with F, and the exact union size. Report all parsing failures,
invalid inverses, collisions and subgroup/group spot checks. Every overlap
is a candidate two-column relation and must be replayed by exact group
addition, sign and Frobenius orientation before any rank claim. No doubling
of F or nonzero overlap is assumed in advance.

The full census has one process, a 1,200-second wall cap and 2-GiB RSS cap.
Store raw output and a digest-bound report under `.resume/adjacent-union/`;
commit a small manifest and report. Charge build, input hashing, conversion,
inversion, dedup, group verification and output costs. If the cap is reached,
record a censored result rather than extrapolating the count. The prior
weight-five factor-base census is the baseline, not a paired speed reference.

Success for this screen means a mathematically verified formula and an exact
larger union with unchanged log-column count. A verified overlap would also
give a concrete relation row. It does **not** imply usable
ordinary-target relation yield: a target-conditioned decomposition method,
blinded yield panel, independent witness replay, rank and matched rho costs
remain separate obligations. [pcc:unverified]
