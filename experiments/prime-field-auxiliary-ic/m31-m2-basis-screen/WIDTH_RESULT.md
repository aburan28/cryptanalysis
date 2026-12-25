# Cold M31 m2 width and matched rho panel

Source and protocol were committed at `de941f86b` before measurement.
`WIDTH_MANIFEST.json` pins source, public fixture, rho source and binary
hashes. `WIDTH_RAW.jsonl` holds all 105 fresh-process arms (SHA-256
`ace8c18067bbeb46a61e370b49b1f133da1ae84817163fda6fe344a91128946b`).
All six IC widths and rho completed 15/15 same-target, same-numeric-seed
blocks, with independently verified public scalars and no timeout or censored
arm. The Rust and C++ walks have different PRNGs; numeric seeds do not make
their random traces identical. Host scheduling and OS caches were
uncontrolled. [pcc:unverified]

| Arm | Charged wall median ms | Charged CPU median ms | IC query median | Rank median | Pair-index setup median ms | Median paired B384/arm wall | Median paired B384/arm CPU | Arm CPU / matched rho CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B320 | 32.849 | 30.634 | 1,673,820 | 158 | 2.335 | 1.024 | 1.021 | 3.181 |
| B384 | 32.399 | 30.181 | 1,535,881 | 211 | 3.239 | 1.000 | 1.000 | 3.115 |
| B448 | 41.018 | 38.329 | 1,185,527 | 237 | 4.340 | 0.729 | 0.701 | 3.887 |
| B512 | 30.887 | 28.112 | 1,046,468 | 270 | 5.846 | 1.023 | 1.008 | 2.977 |
| B640 | 41.564 | 37.428 | 852,638 | 348 | 9.547 | 0.744 | 0.743 | 3.910 |
| B768 | 34.740 | 31.368 | 637,926 | 366 | 14.232 | 0.895 | 0.848 | 3.280 |
| Rho | 10.966 | 8.507 | 61,750 steps | — | — | — | — | 1.000 |

The B384/arm columns and IC/rho distance are medians of paired ratios, not
quotients of the displayed arm medians. B512 won 9/15 paired wall and 8/15
paired CPU blocks against B384, below the 12/15 gate, and its paired ratios
1.023 and 1.008 are far below 1.15. Every other width also misses the gate.
B512 target-level paired B384/B512 CPU medians were 0.993, 1.028, 1.164,
0.931 and 1.008. A width that helps one target does not consistently help
the others. [pcc:unverified]

All clocks charge fresh processes, basis generation, pair-index build,
relation collection, sparse elimination, certificate replay, output parse and
independent answer verification. Rho additionally charges construction of
its public input file. Compilation and fixture loading were outside the
clock. Larger B reduces query count, but increases index and rank work. The
current B512 arm is still about 3x the archived rho CPU control on matched
targets, so width tuning alone is not the requested breakthrough. This is a
local producer screen, not independent performance standing. [pcc:unverified]
