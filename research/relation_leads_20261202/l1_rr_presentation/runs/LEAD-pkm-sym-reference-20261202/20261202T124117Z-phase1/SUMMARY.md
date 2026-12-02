# LEAD-pkm-sym-reference-20261202: phase 1 - **PASS**

- lead: Reference rerun of the symmetrised presentation (current pilot flag --tower-presentation sym), for a same-run descriptive comparison with the rr presentation; its raw baseline arm replays the rr sweep's
- cryptanalysis: `0323b22c71f5d93baf7fd0c3b61c232cf1159d1e`
- registry sha256: `e840213ad5cfcc8c`; memory ceiling 11.87 GiB
- next: promote: run phase 2

- lead better than the reference at m in [2, 3, 4], including m = 2, with no cell lost

| m | status | ref max N | lead max N | ref peak GiB | lead peak GiB | ref run | lead run | pairs | speed-up | 95% CI |
|--:|:--|--:|--:|--:|--:|:--|:--|--:|--:|:--|
| 2 | ok | 16 | 16 | 2.528 | 2.095 | ok | ok | 134 | 1.659 | [1.525, 1.807] |
| 3 | ok | 12 | 12 | 5.904 | 2.305 | timeout | ok | 45 | 2.170 | [1.850, 2.540] |
| 4 | ok | 8 | 12 | 4.491 | 4.772 | ok | ok | 18 | 1.336 | [0.817, 2.134] |
| 5 | unsupported | - | - | - | - | - | - | - | - | - |
| 6 | unsupported | - | - | - | - | - | - | - | - | - |
| 7 | unsupported | - | - | - | - | - | - | - | - | - |
| 8 | unsupported | - | - | - | - | - | - | - | - | - |
| 9 | unsupported | - | - | - | - | - | - | - | - | - |

`oom_killed` / `timeout` are resource limits, not negative results (PROTOCOL.md section 5). Ratios are paired within this run only.
