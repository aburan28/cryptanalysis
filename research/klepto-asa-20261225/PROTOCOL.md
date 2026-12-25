# Synthetic ECDSA ASA reset study: frozen protocol

This study uses freshly generated synthetic signing keys only. It accepts no
external signatures, keys, wallets, or public targets. Its purpose is to test
two proposed *mechanisms*, not to allege a deployed vulnerability. Results
remain `[pcc:unverified]` unless a separate independent verifier signs them.

## Frozen inputs and custody

`MANIFEST.json` fixes the 32-byte secret-seed commitment, algorithms, versions,
sample sizes, and streams before any retained run. The seed is held outside the
repository until a committed output-root hash is frozen. Domain-separated
HMAC-SHA256 counter streams derive signing keys, X25519 master and independent
ephemeral keys, wrong-master controls, and nonce candidates. Public master
points never determine planted signing scalars. The seed reveal enables exact
replay after output freeze; replay is a correctness check, not an independent
sample.

The two ECDSA arms are secp256k1 and P-256. Both sign the same fixed message
150 times with low-S normalization. The standard library checks each signature.
Decoding consumes the signatures in reverse order, then drops the
first ten generated signatures as a fixed erasure control. A wrong X25519
master must fail the public-key check. These are planted correctness controls.

## Reset distinguisher

For the count-vector carrier, set `q=256`, `N=117`. After the first carrier,
the signer holds at most 116 remaining target buckets. Snapshot this state and
fork 512 times, supplying fresh nonce randomness on every branch. A fixed
schedule gives the same bucket on every branch. Redrawing an urn permutation
from the stored count vector still yields at most 116 distinct buckets.
Against ideal honest independent uniform buckets, the false-positive
probability of the test `distinct <= 116` is at most
`binom(256,116) * (116/256)^512`. This is a stated model calculation, with the
real ECDSA bucket nonuniformity tracked separately. A reboot to an empty state
is a different game and is not evidence against the snapshot result.

## Independent-ephemeral leakage component

The component **assumes** that an independent ephemeral X25519 public point
`E=[e]G` has already reached the holder. The signer computes `K=X25519(e,A)`;
the holder computes `X25519(a,E)`. For each candidate ECDSA nonce, compute
`r=x([k]G) mod n`, two SHA-256 row vectors from domain-separated `r`, and a
two-bit HMAC value from `K` and `r`. Accept when the HMAC value equals the two
row parities against the signing key. The holder obtains two GF(2) equations
per signature and performs GF(2) elimination for the synthetic key, checking
its public point.
The signer has an independent `e`; using the ECDSA nonce itself as the DH
ephemeral would let an owner with the signing key reconstruct the nonce and
test the selection rule.

The primary component endpoint is valid signatures, rank 256, exact recovered
public key on both curves, successful reverse-order and ten-erasure decoding,
and wrong-master rejection. The component is not an end-to-end attack: it does
not transport `E`, establish strong reverse-engineering security, or hide
variable rejection timing.

## Exploratory diagnostics and limits

For secp256k1, compare 4,000 honest and 4,000 selected `r` values using a
two-sample KS statistic on `r/n` and a 32-bin chi-square test on `r mod 32`.
Use the same logical nonce candidate stream for both arms; the honest arm
takes the first 4,000 candidates while the selected arm continues to its
4,000th acceptance. Report empirical histogram TV as sampling noise, not
population TV. A p-value containing no rejection is inconclusive, never
equivalence. No latency measurements or HNP success claim are licensed by
these diagnostics.

The independent-ephemeral component has expected four nonce trials per
signature under the ideal two-bit selector. If trial count is exposed, its
one-query TV distance from an honest one-trial signer is `3/4`. Fixed work at
`L=114` trials for each of 150 signatures gives a union-bound session failure
below `2^-40`, costing 17,100 candidate scalar multiplications. A finite
precomputed nonce pool is separately vulnerable to saved-state cloning unless
fresh external randomness replenishes it. Report cold and per-signature costs
separately; do not infer production stealth from this controlled study.

## Decision rule

Passing planted correctness controls establishes only component feasibility.
Snapshot detection rules out a strong reset-resistant claim for the count
carrier. An end-to-end asymmetric SETUP would additionally require a safe
ephemeral transport, owner-known-key detection game, saved-state reset game,
side-channel model, and an independent proof or validated exploit on an
authorized signer implementation. None is assumed by this protocol.
