# `ic hec` at field and subgroup sizes up to 2^256: local development check

Fourteen single runs of `ca-ic hec` on a 4-core cloud container, 2026-12-02,
from one binary: source commit `d9d0f0cb2` (clean), binary BLAKE3
`7cc98006420bfc33…` (the full hash is in every report's `software` block).
`run.sh` is the script that produced them, run from `suite/`;
`runs.tsv` has each command, its exit code and wall time; each `*.json` is the
report as printed with `--json`. Not benchmark records: no isolation, one run
each, timings for orientation only. Synthetic planted instances only.
`[pcc:unverified]`.

| case | model, genus | p bits | N bits | #Jac bits | outcome | s |
|:--|:--|--:|--:|--:|:--|--:|
| `rho-g2-p64-n28` | hyperelliptic 2 | 64 | 28 | 128 | rho verified, 5,698 group ops | 0.15 |
| `rho-g2-p128-n28` | hyperelliptic 2 | 128 | 28 | 256 | rho verified, 13,841 ops | 1.28 |
| `rho-g5-p256-n22` | hyperelliptic 5 | 256 | 22 | 1280 | rho verified, 3,358 ops | 6.47 |
| `rho-picard-p256-n20` | Picard 3 | 256 | 20 | 766 | rho verified, 2,501 ops | 40.3 |
| `rho-y4-p96-n20` | `y⁴ = x³ + a`, 3 | 96 | 20 | 288 | rho verified, 2,978 ops | 25.2 |
| `inspect-g8-p256-n240` | hyperelliptic 8 | 256 | 240 | 2041 | checked and planted; rho predicted 2^119.5 ops | 12.1 |
| `inspect-picard-p128-n112` | Picard 3 | 128 | 112 | 383 | checked and planted; rho predicted 2^56.0 ops | 8.2 |
| `inspect-g30-p256-n240` | hyperelliptic 30 | 256 | 240 | 7654 | checked and planted; rho predicted 2^119.5 ops | 281.0 |
| `ic-jacobi-g6-n65` | hyperelliptic 6 (Jacobi sums, p = 3433) | 12 | 65 | 71 | index calculus verified modulo a 65-bit N, B = 1, 3,666 places | 16.7 |
| `ic-ss-g2-p13` | hyperelliptic 2 (supersingular) | 13 | 19 | 26 | index calculus and rho verified | 0.78 |
| `ic-ss-picard-p12` | Picard 3 (supersingular, N-part (Z/N)³) | 12 | 9 | 35 | index calculus and rho verified | 1.81 |
| `refuse-ic-g2-p128` | hyperelliptic 2 | 128 | 28 | 256 | refused: smallest factor base about 2^127.6 places | 0.51 |
| `refuse-rho-g3-n100` | hyperelliptic 3 | 128 | 100 | 384 | refused: rho about 2^49.8 ops, predicted 2.4e3 years | 1.17 |
| `refuse-bound-p64` | hyperelliptic 2 | 64 | 40 | 128 | refused: `--bound 1` enumerates about 2^64 polynomials | 0.12 |

Every "checked" curve passed `h·R = 0` on four random classes with its
closed-form order before `D₁ = (h/N^v)·R` was planted. The genus-30 case
spends its time in those scalar multiplications by a 7654-bit order.
