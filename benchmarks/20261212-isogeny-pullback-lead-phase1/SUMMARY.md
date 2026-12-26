# LEAD-isogeny-pullback-base-20261212: phase 1 - **FAIL**

- lead: Factor base of a horizontal-isogenous curve pulled back to the instance curve (isogeny-pullback): does any curve of the F_p-isogeny class decompose better than the registry prime-abscissa base?
- cryptanalysis: `64b5c9ace8e324d44ceb86913f15cd91ccca4bb3`
- registry sha256: `e840213ad5cfcc8c`; memory ceiling 11.9 GiB
- next: record as a measured negative at this phase (lead atlas / dead end); do not promote

- no m beat the baseline arm on every instance of the phase

| cell | m | status | pairs | speed-up (geomean) | 95% CI | lead S / matched rho | peak GiB |
|:--|--:|:--|--:|--:|:--|--:|--:|
| bench-prime-16 | baseline | ok | | 1 | | 10.176 | 0.058 |
| bench-prime-16 | 2 | ok | 6 | 0.717 | [0.692, 0.744] | 14.194 | 0.058 |
| bench-prime-16 | 3 | ok | 6 | 0.590 | [0.558, 0.625] | 17.235 | 0.058 |
| bench-prime-18 | baseline | ok | | 1 | | 12.749 | 0.058 |
| bench-prime-18 | 2 | ok | 6 | 0.784 | [0.762, 0.804] | 16.261 | 0.058 |
| bench-prime-18 | 3 | ok | 6 | 0.635 | [0.612, 0.667] | 20.088 | 0.058 |

Not run (the lead's plug-in does not take this summand count): m in ['4', '5', '6', '7', '8', '9'].

`oom_killed` / `timeout` are resource limits, not negative results (PROTOCOL.md section 5). Ratios are paired within this run only.
