# M31 3+1 table full cold panel

The source and protocol were committed at `2ae84c6bf` before the admission
and panel. `FULL_MANIFEST.json` pins source, compiler, host and binary hashes;
`FULL_ADMISSION.json` holds both admission arms. `FULL_RAW.jsonl` holds every
subsequent fresh-process arm without replacement (SHA-256
`b5f5d4848e3fd56bf4548252552aed2c27bd41bdf1f77f62d31888ff58c3559b`).
The run used an Apple M4 Pro under Darwin arm64. Compilation was outside the
timer; factor-base generation through process exit and independent answer
check were charged, as specified in `FULL_PROTOCOL.md`. OS caches and host
scheduling were uncontrolled. [pcc:unverified]

All 30 panel arms solved. The control and 3+1 candidate matched scalar,
queries, accepted relation count and rank in each of the 15 same-target,
same-seed pairs. Every scalar passed independent Python generator
multiplication against its public target. The control index had 38,025 pair
classes; the candidate triple table had 4,932,383 x keys. The candidate
therefore uses substantially more memory. No arm timed out or exhausted its
query or proof budget. [pcc:unverified]

A separate same-source `/usr/bin/time -l` diagnostic on target 0/replicate 0
measured maximum resident set sizes of 146,423,808 bytes for 3+1 and
9,551,872 bytes for the control. These are one-run memory observations, not
the peaks of all 30 timed panel arms. The diagnostic was recompiled from the
same source and flags at a different temporary path (binary SHA-256
`a85de6385a112d3aaaae0852241f51b59edf87460476d08aeee42cd007879fdb`).

| Target | Pairs | Control wall median ms | 3+1 wall median ms | Median paired wall ratio | 3+1 wall wins | Control CPU median ms | 3+1 CPU median ms | Median paired CPU ratio | 3+1 CPU wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 3 | 305.867 | 256.958 | 1.1903 | 2 | 265.236 | 157.055 | 1.6888 | 3 |
| 1 | 3 | 328.351 | 254.767 | 1.2888 | 3 | 310.872 | 166.419 | 1.8680 | 3 |
| 2 | 3 | 280.047 | 133.491 | 2.0698 | 2 | 273.148 | 129.165 | 2.0395 | 3 |
| 3 | 3 | 326.596 | 224.856 | 1.4740 | 3 | 291.351 | 167.903 | 1.7078 | 3 |
| 4 | 3 | 319.120 | 164.405 | 1.9411 | 3 | 296.186 | 135.619 | 2.2441 | 3 |
| All | 15 | 319.120 | 224.856 | 1.4740 | 13 | 295.581 | 166.419 | 1.8112 | 15 |

Ratios are medians of matched control/candidate ratios, not ratios of the
displayed arm medians. The target-0 paired wall median is 1.1903, below the
frozen 1.20 per-target selection threshold. The panel therefore **does not
pass its local selection gate**, even though the overall CPU result is strong.
It has no same-run matched rho arm and cannot establish an IC/rho crossover.
The generic 3+1 table trade-off is known; this result would be a constant
factor improvement of this specific collector if replicated. [pcc:unverified]

The triple table's first payload for an x value can cancel an outer term and
hide an alternative. The observed panel still reached the same row counts and
rank for every matched seed. That empirical equality does not prove complete
four-sum coverage.

`Witness.lean` kernel-checks the generic additive-group orientation rule:
given that an x match is the stored triple or its negation, and given the
outer subtraction, the reconstructed four signed terms sum to the target.
It compiled with Lean 4.28.0 and Mathlib using `lake env lean` in the local
`ecdlp-lean-check` environment. This is not a Rust refinement, coverage proof,
or timing theorem.

The next decisive work is a separately frozen confirmation with matched rho
and memory across all arms. A Lean timing inequality would add no algorithmic
evidence.
