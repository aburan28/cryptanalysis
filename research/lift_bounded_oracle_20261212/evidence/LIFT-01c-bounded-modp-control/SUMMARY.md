# LIFT-01c-bounded-modp-control: phase 1 - **FAIL**

- lead: Control arm of LIFT-01: the bounded finite-field relations R = c1 P1 + c2 P2, |c1| + |c2| = m, over pairs of base abscissae (no lifting) - the ceiling of what point lifting can return
- cryptanalysis: `e0d6d0e4d5943151bcca251ee71535048b0e7147`
- registry sha256: `e840213ad5cfcc8c`; memory ceiling 11.88 GiB
- next: record as a measured negative at this phase (lead atlas / dead end); do not promote

- no m beat the baseline arm on every instance of the phase

| cell | m | status | pairs | speed-up (geomean) | 95% CI | lead S / matched rho | peak GiB |
|:--|--:|:--|--:|--:|:--|--:|--:|
| bench-prime-16 | baseline | ok | | 1 | | 10.115 | 0.058 |
| bench-prime-16 | 2 | ok | 6 | 0.125 | [0.089, 0.177] | 89.803 | 0.058 |
| bench-prime-16 | 3 | ok | 6 | 0.206 | [0.181, 0.238] | 50.009 | 0.058 |
| bench-prime-16 | 4 | ok | 6 | 0.173 | [0.141, 0.207] | 60.483 | 0.058 |
| bench-prime-16 | 5 | ok | 6 | 0.227 | [0.193, 0.256] | 45.410 | 0.058 |
| bench-prime-16 | 6 | ok | 6 | 0.156 | [0.133, 0.176] | 65.773 | 0.058 |
| bench-prime-16 | 7 | ok | 6 | 0.185 | [0.160, 0.215] | 55.657 | 0.058 |
| bench-prime-16 | 8 | ok | 6 | 0.152 | [0.129, 0.179] | 67.666 | 0.058 |
| bench-prime-16 | 9 | ok | 6 | 0.185 | [0.147, 0.230] | 56.665 | 0.058 |
| bench-prime-18 | baseline | ok | | 1 | | 12.328 | 0.058 |
| bench-prime-18 | 2 | ok | 6 | 0.073 | [0.062, 0.090] | 174.504 | 0.058 |
| bench-prime-18 | 3 | ok | 6 | 0.139 | [0.119, 0.161] | 90.045 | 0.058 |
| bench-prime-18 | 4 | ok | 6 | 0.101 | [0.069, 0.150] | 136.721 | 0.058 |
| bench-prime-18 | 5 | ok | 6 | 0.109 | [0.095, 0.127] | 114.159 | 0.058 |
| bench-prime-18 | 6 | ok | 6 | 0.094 | [0.078, 0.109] | 133.750 | 0.058 |
| bench-prime-18 | 7 | ok | 6 | 0.104 | [0.090, 0.120] | 120.097 | 0.058 |
| bench-prime-18 | 8 | ok | 6 | 0.109 | [0.095, 0.129] | 114.508 | 0.058 |
| bench-prime-18 | 9 | ok | 6 | 0.118 | [0.101, 0.141] | 106.552 | 0.058 |

`oom_killed` / `timeout` are resource limits, not negative results (PROTOCOL.md section 5). Ratios are paired within this run only.
