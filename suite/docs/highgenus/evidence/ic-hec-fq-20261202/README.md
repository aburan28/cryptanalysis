# `ic hec` over characteristic 2 and extension fields: local development check

Fifteen single runs of `ca-ic hec` on a 4-core cloud container, 2026-12-02,
from one binary: source commit `9b0156bb9` (clean), binary BLAKE3
`89a9e9400b0e685f…` (full hash in each report's `software` block). `run.sh`
produced them from `suite/`; `runs.tsv` has the commands, exit codes and wall
times. Not benchmark records: no isolation, one run each, timings for
orientation only. Synthetic planted instances only. `[pcc:unverified]`.

| case | field, model, genus | N bits | #Jac bits | outcome | s |
|:--|:--|--:|--:|:--|--:|
| `ic-random-g2-f2e7` | F_2^7, hyperelliptic (`y² + hy = f`), 2 | 13 | 15 | IC (B = 1, 132 places) and rho verified | 1.93 |
| `ic-random-g3-f2e5` | F_2^5, hyperelliptic, 3 | 13 | 15 | IC (19 places) and rho verified | 7.83 |
| `ic-random-g8-f2e4` | F_2^4, hyperelliptic, 8 | 26 | 32 | IC (B = 2, 138 places) and rho verified | 1.88 |
| `ic-random-picard-f2e6` | F_2^6, Picard, 3 | 17 | 19 | IC (75 places) and rho verified | 8.35 |
| `ic-random-g2-f3e4` | F_3^4, hyperelliptic, 2 | 13 | 13 | IC (74 places) and rho verified | 1.19 |
| `ic-custom-g2-f2e7-h` | F_2^7, `y² + (x² + x)y = x⁵ + x³ + 1` | 13 | 15 | IC and rho verified | 0.24 |
| `rho-subfield-g2-f2e127` | F_2^127, hyperelliptic over F_2, 2 | 31 | 254 | rho verified, 52,716 ops | 3.10 |
| `rho-subfield-g3-f2e89` | F_2^89, hyperelliptic over F_2, 3 | 21 | 268 | rho verified | 0.99 |
| `rho-subfield-picard-f2e61` | F_2^61, Picard over F_2 | 16 | 184 | rho verified | 5.18 |
| `rho-subfield-y4-f3e40` | F_3^40, `y⁴ = f₃` over F_3 | 16 | 191 | rho verified (ideal engine about 17 ms per operation) | 117.6 |
| `rho-subfield-g2-f3e101` | F_3^101, hyperelliptic over F_3, 2 | 24 | 321 | rho verified | 13.5 |
| `inspect-subfield-g2-f2e127-n237` | F_2^127, hyperelliptic over F_2, 2 | 237 | 254 | order checked, N planted; rho predicted 2^118.0 ops | 0.37 |
| `inspect-random-g2-f2e256` | F_2^256, random hyperelliptic, 2 | — | — | curve and plan only (no exact order at this size) | 0.10 |
| `refuse-ic-subfield-f2e127` | F_2^127 | | | refused: smallest factor base about 2^127 places | 0.74 |
| `refuse-h-missing-f2e7` | F_2^7 | | | refused: characteristic 2 needs `h ≠ 0` | 0.09 |

Subfield orders: the L-polynomial over F_p from point counts, lifted to
F_{p^n}; every planted curve passed `h·R = 0` on four random classes.
