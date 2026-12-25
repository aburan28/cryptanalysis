# Tiered target-root ECC2K-130 ordinary panel

The [prospective protocol](PROTOCOL.md) was committed at `e3e4051a6` after the [controls](../ecc2k130-tiered-bridge-20261225/RESULT.md) passed and before any ordinary build or query. Four coordinate-only targets came from the frozen [panel](../ecc2k130-two-arm-ordinary-20261225/panel.json), SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`. Each ran once in order, a fresh process under 35 s wall/4 GiB with an internal 100-conflict budget. All four hit the wall cap and wrote no result file. A timeout is censored, not UNSAT. These are producer measurements [pcc:unverified].

The isolated Rust 1.88 release [cold example build](cold-build.receipt.json) passed in 440.762 s wall, 1,151.800 s child user, 53.275 s child system and 4,123,756 KB peak RSS. The initially absent target directory grew to 427,585,194 bytes; the binary was 1,439,752 bytes with SHA-256 `41cfd5b41dcb1e62b5b57714cc503adb23a3c7001e4f5e9c8bf0c1353f97b864`. Cold-build receipt SHA-256: `985dbe90856c6abb07b50b2119abea6a136d03c1e66e5c88ea735e6e00e5689f`.

| Target | Result | Wall s | Peak KB | Logged three-leaf activations | Last logged decisions | Last logged XOR passes |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| [blind-0](blind-0.receipt.json) | timeout, no result | 35.070 | 813,980 | 7 | 2,563 | 132 |
| [blind-1](blind-1.receipt.json) | timeout, no result | 35.249 | 813,976 | 6 | 2,467 | 129 |
| [blind-2](blind-2.receipt.json) | timeout, no result | 35.058 | 813,956 | 7 | 2,615 | 137 |
| [blind-3](blind-3.receipt.json) | timeout, no result | 35.077 | 814,080 | 8 | 3,336 | 175 |

All four built the same 214,464-variable, 608,528-CNF, 11,836-XOR circuit as the prior target-root panel. Target-root theory logged its first activation with two roots on each target. Three-leaf theory logged at least 7/6/7/8 activations, respectively, all with zero finite roots and one guarded blocking clause each. Logs intentionally suppress activations after the first eight; the counts above are observed lower bounds, not full run counts. Final solver statistics were unavailable because the processes were killed at the wall cap. The blind-0 predeclared prediction passed: at least one three-leaf activation, versus zero in the prior untiered target-root run at its conflict budget. No activation yielded a relation. [pcc:unverified]

Four queries cost 140.454 s wall, 132.077 s child user and 7.799 s child system. Cold example build plus queries cost 581.217 s sequential wall, 1,283.877 s child user and 61.074 s child system. The original query/build receipts and streams occupy 39,455 bytes; these are copied here. Query receipt SHA-256s in order: `58ae2bc829b2fcec01e148d5dae3a8df9518ec13c3636cb7873fb4cf56b2c681`, `c806093322c66b7434eede7ec15bc39adc003f4f50795d703c70f750ac516746`, `71e09de16ee9524f65c37e9d5dc824de76126dc2a4364c7580d96a52f4700491`, `9899a0367217aedc9d9e2cf6d100f27682c2e79d407ab8dacbbe6a6555e3b69b`. [pcc:unverified]

The completed [weight-five census](../ecc2k130-weight5-census-20261225/README.md) counted 1,181,807 signed Frobenius factor-log columns and 619,266,868 original/adjacent signed points. It separately cost 546.910 s shard wall, 2.461 s merge wall, about 0.958 s audit wall and 133,704,268 bytes of outputs, excluding its own builds and pilot controls. Adding those processing phases to this candidate's cold build and queries gives about 1,131.546 s wall before the separate census builds and controls, a component sum across historical runs rather than a matched single cold execution. Verification cost in this panel is zero because no witness returned. [pcc:unverified]

Verified ordinary-target relation yield: **0/4**; independent relation rank: **0**. Tiering reaches exact group-root theory sooner than the prior mode, but the panel gives no positive relation yield, matched signed-Frobenius rho speedup, ECC2K-130 scalar or `p^{o(1)}` oracle. [pcc:unverified]
