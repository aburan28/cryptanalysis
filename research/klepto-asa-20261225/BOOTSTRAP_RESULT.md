# Ideal signature-only bootstrap rank tradeoff

The [pre-outcome protocol](BOOTSTRAP_PROTOCOL.md) and [source](bootstrap_ideal_rank.py)
were committed and pushed at `b9641e8b8e11ca36f20683fa4cb921d2e7138b95`
before execution. The source SHA-256 was
`9b4909b26f5df091c134baa548aace93df1d0371caccea7b4955eb4a0f93d056`.
The frozen command exited zero. The UTC result record was taken at
2026-12-25T19:22:45Z `[pcc:unverified]`.

| Bootstrap signatures `q` | Exact ideal joint TV | Expected `E` candidates | Simulated TV, 4,096 matrices | Simulation SE |
| ---: | ---: | ---: | ---: | ---: |
| 240 | 0.00000762937 | 65,537 | 0 | 0 |
| 248 | 0.00195121858 | 257 | 0.00207519531 | 0.000502325 |
| 250 | 0.00778204197 | 65 | 0.00762939453 | 0.000963594 |
| 256 | 0.38967848195 | 2 | 0.38897705078 | 0.004063208 |
| 260 | 0.93942284491 | 1.0625 | 0.93938446045 | 0.000116997 |
| 280 | 0.99999994040 | 1.00000006 | 0.99999994040 | 0 |

The exact values come from the full GF(2) rank recurrence and the
conditional formula `TV(R)=1-2^(rank(R)-q)`. The `q=240` simulation saw no
rank-deficient matrix, which is compatible with its exact probability of
about `1.53e-5` per matrix. The `q=280` sample likewise saw no deficient
matrix; those zero empirical SE values do not mean zero uncertainty. The
primary `q=248` simulation differs from its exact value by less than one
reported SE. For the ideal model, direct counting also gives expected
candidate count `1+(2^256-1)/2^q`; the displayed floating-point values
round its negligible `2^-q` correction `[pcc:unverified]`.

**Interpretation.** A public parity bootstrap can be unordered and
signature-only in this idealized output alphabet. Leaving eight equations
short of 256 keeps this particular transcript test small, but the holder
must identify one point among roughly 257 linear candidates on average.
Publishing four extra equations makes the ideal public transcript highly
distinguishable (`TV≈0.939`). The calculation is a quantitative tradeoff,
not an impossibility proof: another decoder could exploit structure without
enumerating every candidate `[pcc:unverified]`.

No ECDSA signatures, Elligator2 points, holder DH operations, owner-known-key
challenge, timing samples, or saved-state resets were executed in this run.
The proposed signature-only construction still requires a real nonce
selector and an end-to-end holder decoder. The exact TV belongs only to the
uniform-row, uniform-bit, uniform-`E` game. It must not be quoted as a
measured SETUP advantage or a curve-constant weakness `[pcc:unverified]`.
