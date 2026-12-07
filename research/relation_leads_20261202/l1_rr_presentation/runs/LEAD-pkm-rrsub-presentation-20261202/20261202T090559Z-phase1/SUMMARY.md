# LEAD-pkm-rrsub-presentation-20261202: phase 1 - **FAIL**

- lead: PKM tower systems in the substituted Riemann-Roch presentation (rrsub): rr with the first level E^(0) eliminated, the first Graeffe/Velu level applied to the norm quadrics e^(0)(u) directly, on plain f4_fp
- cryptanalysis: `0b46ee70bd08f0ac3d5e20fc3fb6084f9404ba1d`
- registry sha256: `e840213ad5cfcc8c`; memory ceiling 11.66 GiB
- next: record as a measured negative at this phase (lead atlas / dead end); do not promote

- lead lost cells the reference completed at ['pkm-m2', 'pkm-m3']

| m | status | ref max N | lead max N | ref peak GiB | lead peak GiB | ref run | lead run | pairs | speed-up | 95% CI |
|--:|:--|--:|--:|--:|--:|:--|:--|--:|--:|:--|
| 2 | ok | 16 | 16 | 2.550 | 6.189 | ok | oom_killed | 131 | 1.827 | [1.712, 1.953] |
| 3 | ok | 12 | 12 | 5.858 | 5.921 | oom_killed | oom_killed | 42 | 2.419 | [2.190, 2.703] |
| 4 | ok | 8 | 8 | 3.003 | 3.481 | ok | ok | 18 | 1.375 | [1.212, 1.576] |
| 5 | ok | - | - | 3.951 | 5.877 | ok | oom_killed | 0 | - | - |
| 6 | ok | - | - | 5.218 | 4.259 | ok | ok | 0 | - | - |
| 7 | ok | - | - | 5.545 | 2.511 | ok | ok | 0 | - | - |
| 8 | ok | - | - | 4.976 | 2.584 | ok | ok | 0 | - | - |
| 9 | ok | - | - | 5.838 | 5.556 | oom_killed | ok | 0 | - | - |

`oom_killed` / `timeout` are resource limits, not negative results (PROTOCOL.md section 5). Ratios are paired within this run only.
