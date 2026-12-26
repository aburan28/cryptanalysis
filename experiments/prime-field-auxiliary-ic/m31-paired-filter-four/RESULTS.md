# Four-summand paired-x filter, cold M31 panel

The opt-in `M31_PAIRED_FILTER` branch uses the existing paired-x batch adder
and the exact pair-index x bitmap to reject candidates before constructing
their y coordinates. The ordinary library path and the candidate compiled
from the same source commit `5746e251f`; the switch was set only during
candidate crate compilation. This integrates existing field arithmetic into
the four-summand probe and is not a new decomposition algorithm.
[pcc:unverified]

All 45 fresh-process arms completed. Independent Python affine multiplication
checked all 45 public answers. In every one of the 15 matched target/seed
blocks, the two index-calculus arms had the same scalar, complete-field
certificate digest, queries, relation count, rank, generated-candidate count
and counted lookup positions. The candidate won wall and child CPU in all
15 blocks. The source, binary hashes, complete arm order, admission and raw
process records are in the neighboring manifest and JSON files.
[pcc:unverified]

| Metric | Generic PairIndex | Paired-x filter | Matched rho |
| --- | ---: | ---: | ---: |
| Median charged wall | 294.258 ms | 265.223 ms | 10.976 ms |
| Median charged child CPU | 292.013 ms | 262.407 ms | 8.662 ms |
| Median Rust setup | 0.939 ms | 0.938 ms | — |
| Median Rust online | 288.206 ms | 258.594 ms | — |
| Median queries | 517 | 517 | — |
| Median relations / rank | 192 / 191 | 192 / 191 | — |

The paired control/candidate median ratios were **1.115 wall** and **1.117
CPU**. Both missed the frozen 1.20 threshold, so this candidate failed the
local selection rule despite 15/15 wins. The candidate/rho paired medians
were 23.174 wall and 29.166 child CPU; this is a large remaining gap on the
same public targets and numeric walk seeds, with different walk algorithms.
These producer-run local measurements do not have signed independent
standing. The candidate is opt-in and is not selected as the new default.
[pcc:unverified]

The raw SHA-256 is
`39f2c9fbf9ff549dd2d65c763de4813a7a33c51436e188659df4fe26632a156c`.
Replay `python3 -B verify.py` from this directory. The initial admission
required matching certificates before timing; the fifteen crate unit tests
passed under both compilation modes. The bitmap no-false-negative condition
and preservation of the first accepted witness are semantic obligations;
the matching finite runs and existing field tests do not constitute a Lean
refinement proof of the compiled branch. No timing theorem is asserted.
