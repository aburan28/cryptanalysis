# Fixed-target S3 reduction control

The [prospective protocol](PROTOCOL.md), Rust source and process runner were
committed at `5df0b1575` before any control. The target abscissa in the last
S3 link is fixed. The exact identity
`((x+y)z+xy)^2+(xy)z+1=0` replaces two generic field multipliers with
linear maps, leaving one general `xy` multiplier. The original and masked
two-arm encodings use this same specialized final link. Earlier links,
factor bases, signed Frobenius rows and the group/S6 witness verifier are
unchanged. [pcc:unverified]

| Circuit | Previous vars / CNF / XOR | New vars / CNF / XOR | Reduction |
| --- | ---: | ---: | ---: |
| Original five-S3 | 389,700 / 1,105,520 / 8,253 | 354,592 / 1,036,745 / 7,598 | 35,108 / 68,775 / 655 |
| Masked two-arm union | 425,072 / 1,209,534 / 9,039 | 389,964 / 1,140,759 / 8,384 | 35,108 / 68,775 / 655 |

The original size check ran on the published target but did not solve it.
The original fixed control passed its constructed positive with exact
five-point group addition, S6 and signed-row replay, and rejected the
altered target with the same fixed wires. The masked two-arm control passed
the same positive/negative requirements including two adjacent-Frobenius
leaves. All used the same Rust1.88 release test binary, SHA-256
`99c199ee66e48909504360cbd9a1ec267ed603ba1debd6e03d7a9d0e221158e9`,
in fresh 120-second/4-GiB capped processes. [pcc:unverified]

| Control | Complete wall s | Child user / sys s | Peak child RSS KB | Receipt SHA-256 |
| --- | ---: | ---: | ---: | --- |
| [Original size](original_size.receipt.json) | 2.954 | 0.560 / 2.282 | 567,132 | `da3defb3959048221a616107e748bc91396ca817d56fc34d8727ab31516cadca` |
| [Original fixed](original_fixed.receipt.json) | 9.488 | 2.638 / 6.735 | 1,814,420 | `7b75d2f3db706d03c82cdfd2b0642214c76eb7fdb0c6bfb383bbdca2c0ad0b6a` |
| [Masked two-arm fixed](two_arm_fixed.receipt.json) | 9.957 | 3.500 / 6.274 | 2,166,104 | `ad880bfde1856c25302b2f9dc15ae8823157535a10041936207161402d23958d` |

The [release test build receipt](build.receipt.json) records 503.741 s wall,
1,238.434 s aggregate child user, 45.220 s aggregate child system and
5,312,840 KB peak child RSS from an existing dependency cache. Its SHA-256
is `3533ff60a4da1587a711e6f44fb53ecf5e628e416b9c848e76fdda4e7a3c700c`.
Raw process streams remain in `.resume/fixed-target-s3/`. Their hashes are
in the receipts; artifact-store upload is unavailable here. No control
timed out or failed. The only failed launch was a copy command with a
wrong output directory, which started no test process and produced no
mathematical observation.

This is a smaller **constructed-witness** circuit, not a measured ordinary
relation oracle or a speed comparison. The four earlier blinded targets
timed out with the larger circuit. A new predeclared query run on the
same coordinates is needed before attributing any change in query behavior
to this reduction. No independent ordinary relation rank, matched rho
comparison, public scalar or `p^{o(1)}` claim follows. [pcc:unverified]
