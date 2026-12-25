# Order-three torus orbit folding on toy fields

Use the previously checked order-three subgroup actions on the curves
with $a=0$ below. The test is a cold comparison of complete bounded
two-summand solves.

| Field | b | Group order | Subgroup order | Generator | Split-torus orders |
| ---: | ---: | ---: | ---: | --- | --- |
| 8191 | 7 | 8011 | 8011 | (1, 256) | 21, 42 |
| 131071 | 5 | 130719 | 43573 | (107624, 23942) | 30, 102 |

The folded arm uses the split-torus base, a relative-rotation pair
table, eigenvalue-weighted column elimination and six signed orbit
jumps built from one public coefficient combination. The plain arm
uses the same expanded base and the existing pair table, elimination
and walk. The random arm folds the table, elimination and walk the
same way as the folded arm and uses the same expanded signed width
with a randomly sampled orbit-closed base. Both base constructors
clear the same cofactor. Compare the C-library negation Pollard rho
and BSGS and a Rust BSGS reference with a rotation-and-negation
table. Compare the folded arm with each generic reference separately.

Charge action validation, base generation, index construction, search,
and certificate or scalar replay to every cold call, as applicable.
Use four IC lanes, at most 100,000 targets and a pair budget of
262,144. Cap C reference operations at 1,000,000 and use one thread.
The orbit BSGS giant steps have a finite covering bound in the source.
Each target gets two cold calls per arm, rotating order and reversing
the second pass. The executable receives no target log in either
recovery interface. The harness alone keeps the known toy answers.

Run two panels with 16 distinct nonzero toy scalars each, sharing
targets across split-torus orders on each field. The study ID is
`orbit-index/v1` and the master seed is
`3f919375056efcd3a9ff2caf382631fe` as bytes. Derive each seed from
the first eight bytes of SHA-256 over the master, a zero byte, and
ASCII `orbit-index/v1/<p>/<scope>/<panel>/<trial>/<stream>`. Parse
the prefix in big-endian order. Scope is `all` for target and rho
and the split-torus order for walk and random. Share each walk seed
among the IC arms and use SplitMix64 draws with rejection. Map a
zero C rho seed to one. Repeat the complete launch with the same
inputs and compare all certificates and non-timing records exactly.

The primary cell is field 8191 and split-torus order 42. Take the
median comparator-to-folded ratio of two-call means paired on each
target. A comparison passes if all calls complete, the median
ratio exceeds 1.10, and the folded arm wins at least 12 of 16
targets in each panel of both launches. The broader speedup
criterion requires a pass against the folded random control
and the fastest matched generic reference. Count the raw pair
additions, table sizes and achieved matrix rank separately from
timing. Show the other cells descriptively.
