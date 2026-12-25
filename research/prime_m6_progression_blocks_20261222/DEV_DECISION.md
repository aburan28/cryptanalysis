# Development decision before final holdout

Frozen on 2026-12-22 after reading only the three development screens in `candidate-dev.json`; the final holdout candidate has not run. Selection and protocol were previously committed at `25e228104f`, and the counted probe source at `06e0d71dc7`. These are producer observations `[pcc:unverified]`.

| Prime order r | L | Block T / S / hits | Paired T / S / hits | Block one-hit Fp proxy | Paired one-hit Fp proxy |
|---:|---:|---:|---:|---:|---:|
| 12,161 | 2 | 40 / 196 / 18 | 56 / 462 / 39 | 44,742 | 24,176 |
| 48,163 | 3 | 70 / 364 / 12 | 165 / 2,934 / 68 | 140,947 | 37,452 |
| 191,141 | 4 | 100 / 532 / 2 | 364 / 12,194 / 75 | 509,569 | 72,789 |

Each hit count is among 1,024 identical-mask, coordinate-only natural-target probes per curve. `T` and `S` are distinct full-group-point supports; they are not matrix ranks. The optimistic proxy includes charged base/table setup, mean counted Fp source/query/verification primitives, and failures via exact `S/r`. It omits any linear algebra and descent, so adding those costs worsens it. The block arm's exact `S` equals the upper bound `28(6L-5)` on all three rungs; its `T=10(3L-2)`. Even an ideal constant-time membership test waits at least `r/S=Omega(r/L)=Omega(r^(5/6))` source probes when `L=Theta(r^(1/6))`. This is a scoped negative for this three-block family; it says nothing about a new target-adaptive implicit method. [pcc:unverified]

**Decision:** Do not build full candidate solver plumbing. Keep the frozen final holdout `p=768013, L=5`, all four targets, both arms and 256 masks per target untouched. Run it solely to test the exact mechanism prediction and the implementation. Then complete independent replay, directed exceptions, and same-Q cold BSGS/rho controls before reporting. No choice of arm, curve, target or sample size changes after seeing development outcomes. [pcc:unverified]
