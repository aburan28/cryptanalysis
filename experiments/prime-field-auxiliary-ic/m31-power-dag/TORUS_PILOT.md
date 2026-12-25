# Torus-root power DAG exploratory screen

This follow-up changes only the unknown-log root selector. For each requested
root count, `graph4powerdag-torus` finds the first complete norm-one torus
fiber of depth at most 15 with enough target-curve x lifts, takes its first
root points, then constructs the same power anchors and sparse DAG relations.
`graph4powerdag-torus-signed` also samples the same signed DAG edges as the
ordinary signed control. The torus generates candidate x coordinates; it does
not transfer a discrete logarithm or supply a relation by itself. Every seeded
relation is checked in the target elliptic-curve group.

A first-target parameter sweep used B192, B256, B320 and B384 with four, five
and eight roots in both torus modes, seed 17, 64 lanes, chunk 256, 22-bit
bitmap and a five-second online cap. All 24 arms solved. The useful first-target
settings remained near 8–10 ms process wall at B256–B384, still above the
earlier batched BSGS control. The B192 four-root positive arm showed a 160 ms
process outlier, so the sweep is not a timing claim.

A separate 45-arm exploratory paired panel used the five public targets from
main commit `d366bbe10d1da3c9b745eeca6f4afd5de9618892`, three seeds per
target from the first eight SHA-256 bytes of
`m31-torus-powerdag/v1:<target>:<replicate>`, and rotated arm order. The arms
were ordinary signed power DAG and torus-root signed power DAG, both B320 with
five roots, plus the same batched BSGS source used in the frozen panel. Each
fresh Rust process had 100,000-query, five-second online and 12-second process
caps; no arm failed or was replaced. Wall includes process launch through
JSON parsing; child CPU covers the worker. The parent separately checked each
scalar by Python affine generator multiplication within the wall clock. After
the timed fields, Python independently replayed all 9,450 seed rows across
the 30 IC arms. Compilation and fixture loading were outside the arm clocks.

| Arm | Median wall ms | Median child CPU ms | Median worker ms |
| --- | ---: | ---: | ---: |
| Ordinary signed power DAG | 10.898 | 8.468 | 6.418 |
| Torus-root signed power DAG | 9.700 | 7.608 | 5.253 |
| Batched BSGS | 5.317 | 3.504 | 1.617 |

Median paired ordinary/torus ratios were 1.1259 wall and 1.1078 CPU, with
torus roots winning 8 of 15 on each clock. Median paired BSGS/torus ratios
were 0.5459 wall and 0.4518 CPU; the torus candidate won 1 of 15 wall and
0 of 15 CPU pairs. This is an exploratory source-change screen, not the
preregistered frozen panel. It gives no crossover or performance theorem.

The lossless `TORUS_PILOT.jsonl.gz` contains all 45 records. Uncompressed
SHA-256: `cf5a491695cbfe97ba907fe6ce6be20a8217b8e83f892b1fa9355a51bf29278f`;
compressed SHA-256: `1a01d15450ff9f32240865f8c6657b0ffdcacdf7bdb92d9f6eb8b72cc2c310b6`.
The exact Rust source SHA-256 was
`daacb3c99fb535ada2681b20cfd964c40fb2dfb1631dbb282d0f5e6b7c4599df`;
the IC and BSGS binary hashes were
`4cbf76af99907a2b96e5bd859910484f742db6246f714f24527ba72653a2d3db`
and `e0f0d7ad08fe298d924980b642ce5c0fc065e86c9218df8e7627add262a06582`.
