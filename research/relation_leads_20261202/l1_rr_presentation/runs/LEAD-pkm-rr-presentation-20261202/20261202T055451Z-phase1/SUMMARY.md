# LEAD-pkm-rr-presentation-20261202: phase 1 - **FAIL**

- lead: PKM tower systems in the Riemann-Roch (function-coefficient) presentation: the symmetrised Graeffe tower with S~_{m+1} replaced by the norm parametrisation of f in L((m+1)O) through the target, on plain f4_fp
- cryptanalysis: `b08e7bf1c1ab8b670b9fe21ba8fa25d97d9f7614`
- registry sha256: `e840213ad5cfcc8c`; memory ceiling 11.97 GiB
- next: record as a measured negative at this phase (lead atlas / dead end); do not promote

- lead lost cells the reference completed at ['pkm-m3']

| m | status | ref max N | lead max N | ref peak GiB | lead peak GiB | ref run | lead run | pairs | speed-up | 95% CI |
|--:|:--|--:|--:|--:|--:|:--|:--|--:|--:|:--|
| 2 | ok | 16 | 16 | 2.537 | 2.244 | ok | ok | 134 | 1.574 | [1.436, 1.727] |
| 3 | ok | 12 | 12 | 6.000 | 1.776 | oom_killed | ok | 42 | 1.324 | [1.180, 1.477] |
| 4 | ok | 8 | 8 | 2.819 | 2.113 | ok | ok | 18 | 0.643 | [0.504, 0.790] |
| 5 | ok | - | - | 3.647 | 4.201 | ok | ok | 0 | - | - |
| 6 | ok | - | - | 5.654 | 5.644 | ok | ok | 0 | - | - |
| 7 | ok | - | - | 5.524 | 3.747 | ok | ok | 0 | - | - |
| 8 | ok | - | - | 6.052 | 6.104 | oom_killed | oom_killed | 0 | - | - |
| 9 | ok | - | - | 6.064 | 6.279 | oom_killed | oom_killed | 0 | - | - |

`oom_killed` / `timeout` are resource limits, not negative results (PROTOCOL.md section 5). Ratios are paired within this run only.
