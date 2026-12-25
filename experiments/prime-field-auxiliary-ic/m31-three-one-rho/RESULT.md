# Matched cold rho distance for the M31 3+1 table

The source and protocol were committed at `a15ad524e` before running.
`MANIFEST.json` pins the archived C++ source, compiler output and the prior
IC panel hash. `RAW.jsonl` preserves all 15 fresh rho arms (SHA-256
`01db4df5e3be73c85605f385d2e88484f7e03233fe01c2b98f23eacf2342ef72`).
Each used the same public target coordinates and numeric seed as its
three-plus-one arm. Every rho process succeeded without timeout and every
recovered scalar passed independent Python generator multiplication.
Compilation was outside the charged window; `public.txt` construction and
process exit were inside it. Host scheduling and OS caches were uncontrolled.
[pcc:unverified]

| Target | Pairs | 3+1 wall median ms | Rho wall median ms | Median paired 3+1/rho wall | 3+1 CPU median ms | Rho CPU median ms | Median paired CPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 3 | 256.958 | 15.277 | 17.588 | 157.055 | 7.844 | 18.703 |
| 1 | 3 | 254.767 | 9.076 | 28.070 | 166.419 | 7.497 | 22.198 |
| 2 | 3 | 133.491 | 12.936 | 14.272 | 129.165 | 10.917 | 11.832 |
| 3 | 3 | 224.856 | 13.358 | 16.286 | 167.903 | 11.339 | 15.084 |
| 4 | 3 | 164.405 | 14.461 | 11.369 | 135.619 | 12.751 | 10.636 |
| All | 15 | 224.856 | 13.358 | 15.785 | 166.419 | 10.917 | 15.084 |

Ratios are medians of matched ratios, not ratios of arm medians. The Rust and
C++ programs use different PRNGs and walks, so the same numeric seed does not
make their random traces identical. The archived rho program is a distance
control, not an optimized lower bound. Even against this control, the 3+1
collector is far from a cold single-target crossover. The 3+1 method's
146 MB one-run peak resident set size and triple-table build alone also make
an amortized multi-target use case a different question. This result rules out
the current cold 3+1 implementation as the requested performance breakthrough;
it does not rule out other index-calculus constructions. [pcc:unverified]
