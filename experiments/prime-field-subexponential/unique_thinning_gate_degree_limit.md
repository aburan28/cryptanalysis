# Balanced-gate degree-four control finds no empty certificate

The [frozen protocol](unique_thinning_gate_degree_protocol.md) compared a
balanced auxiliary-variable circuit for the one-direction Hasse product on
the existing public synthetic genus-two `p=31, K=9, m=4` positive and empty
targets. The script and protocol were frozen in pushed commit `2365d6ba0b`;
a complete Git-transport resume checkpoint and gate preceded each arm. The
script verified every gate equation and root coefficient on all 930 regular
chart points before row reduction. Both arms completed within the 120-second
cap, with status zero and no two-million-coefficient support censor.
[pcc:unverified]

| Arm | Grid zeros | Degree 2 rank / rows | Degree 3 rank / rows | Degree 3 basis nonzeros | Unit through degree 3 |
| --- | --- | ---: | ---: | ---: | --- |
| Positive | `(6,10)` | `326 / 392` | `4496 / 6572` | `12555` | No |
| Empty | none | `326 / 392` | `4496 / 6572` | `13040` | No |

The balanced circuit has 28 gate variables, 30 variables including `(b,c)`,
and 32 equations of maximum degree two in each arm. Its exact degree-three
Macaulay row space does not contain `1` on the empty target. The positive
arm cannot contain `1` because its known chart zero lifts through all gates;
the row reduction agrees. Identical rank at these two degrees does not imply
identical ideals, and the expanded-system Buchberger counts of `199/197`
S-pairs use a different cost measure. This control rejects only the hoped-for
degree-at-most-three empty certificate on this finite panel. It gives no
growing-field solving-degree bound and no faster discrete-log algorithm.
[pcc:unverified]

Raw positive [JSON](unique_thinning_gate_degree_positive.json) SHA-256
`22e8fcdd74434da3742db6d1225692b9365c5d5affa81958a1579e9cb129a17d`;
raw empty [JSON](unique_thinning_gate_degree_empty.json) SHA-256
`e72c6adc03ce3462b3c6923b70a54f1dbf1598633650b11406e50c30834b4495`.
Both stderr files have SHA-256
`a52442d43d674937d6d4ed79811b722925f6a6d6a1ca32fb79e6ede3b5aac20a`;
both status files contain `0`. Each successful arm replayed stdout, stderr,
and status byte-for-byte. These observations motivated the separately
frozen degree-four follow-up below. [pcc:unverified]

## Separately frozen degree-four follow-up

The [follow-up protocol](unique_thinning_gate_degree4_protocol.md) and wrapper
were frozen in pushed commit `2a20c41840`, with the original circuit script
and degree-three receipts pinned by SHA-256. Both arms again verified all 930
regular chart points, completed under the same 120-second and two-million-
coefficient caps, and replayed stdout, stderr and status byte-for-byte.
[pcc:unverified]

| Arm | Degree-four rank / rows | Basis nonzeros | Unit at degree four | Censored |
| --- | ---: | ---: | --- | --- |
| Positive | `42380 / 75392` | `128552` | No | No |
| Empty | `42380 / 75392` | `133680` | No | No |

The empty target therefore has no polynomial-calculus unit certificate
through degree four in this exact gate encoding. The equality of ranks
through degree four on this one pair is a finite observation, not an
indistinguishability theorem; the ideals differ because one chart is
empty and the other contains `(6,10)`. This follow-up supplies no
asymptotic degree bound. Its positive [JSON](unique_thinning_gate_degree4_positive.json)
has SHA-256 `55b7fd1d5a54945d37d6c2e65f7ffbea6f6cbc9d57bb0ec5f152f4959853a0f9`;
its empty [JSON](unique_thinning_gate_degree4_empty.json) has SHA-256
`7a3312a01b55ddd352866c3f21778ef131a4a3b8d10f03bb9123e0d57f24ef40`.
Both stderr files have SHA-256
`86d6e473eb4810bee848f623d1625f4ab342e786e904a4039a3946fc3b0689e5`;
both status files contain `0`. The next step is to seek a symbolic
certificate-degree argument or a different circuit solver rather than
extrapolate one more finite Macaulay layer. [pcc:unverified]
