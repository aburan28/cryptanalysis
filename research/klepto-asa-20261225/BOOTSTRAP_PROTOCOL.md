# Signature-only linear bootstrap: pre-outcome protocol

Test a possible repair for the missing Elligator2 auxiliary point. A signer
samples a fresh secret ephemeral scalar `e`, publishes no extra field, and
encodes a padded 256-bit representative `E` through ordinary ECDSA signatures.
For each candidate signature let public functions of its `r` produce a
uniform 256-bit row `R` and an independent uniform bit `B`; accept iff
`<R,E> = B` over GF(2). The holder solves the unordered public equations,
enumerates the remaining `E` candidates, derives its private DH key from
each valid representative, and tests later key-selected signatures. The
signer knows `e` and the holder public point. This is a proposed *model*,
not an implemented signer or SETUP claim `[pcc:unverified]`.

First isolate the exact ideal public bootstrap game. In the honest arm,
each of `q` rows and bits is independent uniform. In the candidate arm,
one `E` is uniform on all `2^256` bit strings, each row is uniform, and its
bit is `<R,E>`. For a fixed row matrix of rank `r`, honest bit strings are
uniform on `2^q` possibilities while candidate bits are uniform on its
`2^r`-element image. Thus conditional TV is `1-2^(r-q)`. The row laws match,
so full joint TV is its rank-distribution expectation. The number of
bootstrap `E` candidates is `2^(256-r)`. Compute the rank law exactly by
the recurrence: a new uniform row lies in a rank-`r` span with probability
`2^(r-256)`; otherwise rank rises by one. This is an exact ideal-game
quantity, not an empirical ECDSA advantage `[pcc:unverified]`.

Freeze `n=256`, `q={240,248,250,256,260,280}`, and 4,096 independent
Monte Carlo row matrices per `q` using Python `random.Random(20261225)`.
The primary endpoints are exact full-output TV and expected candidate count
at `q=248`. The Monte Carlo mean of `1-2^(r-q)` is only a check on the
recurrence; report its binomial-style standard error from the sample values.
Also report all six exact rows and simulation means. No source or design
change follows the output until the source and protocol are committed and
pushed. Run from repository root:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_ideal_rank.py
```

The ideal `E` law is stronger than the actual clamped-Elligator generation
law. Public `r`-derived rows and bits are modeled as independent random
functions, and this model omits nonce cost, timing, resets, source inspection,
actual DH/HMAC security, and public-key-aided decoding. A public bootstrap
with `q>256` is overdetermined and readily testable; `q<256` leaves an
exponential number of candidate `E` values in the rank gap. Neither fact
alone rules out a more efficient structured decoder `[pcc:unverified]`.
