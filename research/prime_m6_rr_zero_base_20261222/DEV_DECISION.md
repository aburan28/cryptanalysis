# Frozen development decision

Decision time (UTC): 2026-12-22T18:49:56.214465+00:00

Source SHA-256: 9a22c3878db78bc32f1acd510497d7209c78c4f886b75c04924438adb2aba06d
Root arithmetic SHA-256: 69c19297e2e479fa76edad4e6f692d9c4805722b17d38d9919c61fa152ae4837
Candidate development output SHA-256: f53a8680f92f44a398d36aeaaaaa1438f6b7e652ddab409b7ff97cdf637ea67f

| p | r | B | accepted / 256 | mean counted Fp ops per test | exact upper p_base | favorable ops / upper p_base | sqrt(r) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1601 | 1637 | 4 | 3 | 1428.000 | 0.0452367478 | 31567.256 | 40.460 |
| 6421 | 6367 | 5 | 1 | 2450.824 | 0.00796871994 | 307555.572 | 79.793 |
| 25621 | 25603 | 6 | 0 | 3643.754 | 0.00138185663 | 2636853.807 | 160.009 |

The pre-registered favorable lower bound already exceeds the matched square-root scale at every development rung. Stop solver plumbing for this random-function factor-base mechanism. Proceed to the fixed holdout with the same source and 256 draws, then complete direct replay and cold same-Q controls. This decision does not rule out structured or adaptive functions and is toy-only as an experiment; the factorial-moment theorem gives the asymptotic rejection bound for uniform nonzero functions.
