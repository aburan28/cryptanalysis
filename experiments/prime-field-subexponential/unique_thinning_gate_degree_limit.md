# Balanced-gate degree-three control finds no empty certificate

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
and status byte-for-byte. The next discriminating test is a separately frozen
degree-four cap on this same pair; a degree-four unit would be a finite signal
only, and a censor would remain inconclusive. [pcc:unverified]
