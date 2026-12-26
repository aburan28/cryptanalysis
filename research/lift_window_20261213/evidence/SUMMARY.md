# LIFT-02-lift-window: phase 1 - **FAIL**

- lead: Does the lift window pay? The lift-bounded oracle at shift = 1, i.e. (2J+1)^6 = 729 prescribed lifts per candidate instead of one, paired against the recorded shift = 0 census on the same fields and seeds
- cryptanalysis: `dbfde14ad27af2fdd9ebfd38a25a05b3c04646ce`
- registry sha256: `e840213ad5cfcc8c`; memory ceiling 12.0 GiB
- next: record as a measured negative at this phase (lead atlas / dead end); do not promote

- no m beat the baseline arm on every instance of the phase
- m in ['3', '4', '5', '6', '7', '8', '9']: the lead arm used its trial budget without recovering the logarithm on some instance (a measured negative; its relation counters are in the cell)

| cell | m | status | pairs | speed-up (geomean) | 95% CI | lead S / matched rho | peak GiB |
|:--|--:|:--|--:|--:|:--|--:|--:|
| bench-prime-16 | baseline | ok | | 1 | | 10.173 | 0.058 |
| bench-prime-16 | 2 | ok | 6 | 0.003 | [0.002, 0.005] | 3754.422 | 0.058 |
| bench-prime-16 | 3 | exhausted |  | - | - | - | 0.058 |
| bench-prime-16 | 4 | exhausted |  | - | - | - | 0.058 |
| bench-prime-16 | 5 | exhausted |  | - | - | - | 0.058 |
| bench-prime-16 | 6 | exhausted |  | - | - | - | 0.058 |
| bench-prime-16 | 7 | exhausted |  | - | - | - | 0.058 |
| bench-prime-16 | 8 | exhausted |  | - | - | - | 0.058 |
| bench-prime-16 | 9 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | baseline | ok | | 1 | | 12.716 | 0.058 |
| bench-prime-18 | 2 | ok | 6 | 0.001 | [0.001, 0.001] | 14356.316 | 0.058 |
| bench-prime-18 | 3 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | 4 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | 5 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | 6 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | 7 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | 8 | exhausted |  | - | - | - | 0.058 |
| bench-prime-18 | 9 | exhausted |  | - | - | - | 0.058 |

Why cells did not produce a ratio:
- bench-prime-16 m = 3 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-16 m = 4 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-16 m = 5 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-16 m = 6 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-16 m = 7 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-16 m = 8 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-16 m = 9 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 3 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 4 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 5 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 6 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 7 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 8 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm
- bench-prime-18 m = 9 (exhausted): the lead arm used its trial budget on 6 of 6 repeats without recovering the logarithm

`oom_killed` / `timeout` are resource limits, not negative results (PROTOCOL.md section 5). Ratios are paired within this run only.
