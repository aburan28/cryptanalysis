# Correlated Frobenius product: exact circuit gain, no ordinary relation

This result follows the [prospective circuit protocol](PROTOCOL.md) and the [prospective ordinary-target protocol](ORDINARY_PROTOCOL.md). ECC2K-130 is over `GF(2^131)`, not a prime field. The method is an exact quadratic encoding of the existing `[4]` projection product `u^4*u^8`, with common normal-coordinate inputs. It is an encoding improvement, not a new index-calculus complexity bound or a solved challenge. [pcc:unverified]

## Exact controls and blind-0 circuit

The Rust1.88 release control checked zero, singleton, pair and weight-five source seeds against native field multiplication, rejected a one-bit-mutated output, accepted a constructed five-point sum after exact group/S6/signed-original-column-row replay, and rejected the same fixed wires with an altered target. One 120-second/4-GiB process passed in 22.29 seconds wall, 11.68 seconds user, 10.59 seconds system, with 2,433,372 KiB maximum RSS; see [control receipt](control.receipt.json). The initial timing wrapper failed before launching a test because `/usr/bin/time` was unavailable; the Python resource wrapper then launched the single frozen control without a code or cap change. [pcc:unverified]

The build-only coordinate-input `blind-0` census bound the existing panel by SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`. Both circuits used the same five-leaf mask, threshold-128 products outside `u^4*u^8`, and XOR arity-at-most-four lowering. [pcc:unverified]

| Circuit | Variables | CNF clauses | Retained XOR rows | Setup |
| --- | ---: | ---: | ---: | ---: |
| Prior static baseline | 311,248 | 888,561 | 16,415 | 10.78 s |
| Correlated source product | 285,908 | 819,151 | 13,910 | 3.73 s |
| Reduction | 25,340 | 69,410 | 2,505 | 7.05 s |

The [census](census.json) took 14.80 seconds process wall, 9.35 seconds user, 5.40 seconds system, and at most 1,323,096 KiB RSS including both sequential builds; see [cost receipt](census-cost.json). The threshold predicted in advance was at least 10,000 fewer variables, 25,000 fewer clauses, and no XOR-row increase. It passed. [pcc:unverified]

The baseline was built first and candidate second in one process. The setup-time difference is descriptive, not a repeated paired speedup estimate. The machine was a KVM guest exposing five AMD EPYC 9V74 CPUs and one NUMA node; [hardware manifest](hardware.json) records cgroup limits and unknown memory technology. Page placement and co-runners were not captured. [pcc:unverified]

## Frozen ordinary targets

Each of the four coordinate-only panel targets was queried in a fresh process with `conflict_budget=100`, a 35-second whole-process wall cap and 4-GiB address-space limit. All four timed out during search, after encoding setup and before producing a result or witness. The stderr and create-new receipts are retained for [blind-0](blind-0.receipt.json), [blind-1](blind-1.receipt.json), [blind-2](blind-2.receipt.json), and [blind-3](blind-3.receipt.json). Setup times were 9.19, 4.68, 4.59 and 4.61 seconds; whole-process walls were 35.10, 35.12, 35.13 and 35.15 seconds. Combined query wall was 140.51 seconds, user 131.10 seconds and system 9.15 seconds. The maximum observed child RSS bound was 1,261,140 KiB. There were no target-result files, candidate seeds or verification processes. [pcc:unverified]

**Verified ordinary-target yield: 0/4. Independent relation rank: 0.** No signed Frobenius rho comparison is interpretable from this panel. The previously completed [full weight-five census](../ecc2k130-weight5-census-20261225/README.md) counted exactly **1,181,807 signed Frobenius factor-log columns**, 309,633,434 original signed points and 619,266,868 original/adjacent signed points. The present query reused that implicit source without rematerializing the census. Its separate historical processing cost was 546.910 seconds shard wall, 2.461 seconds merge, about 0.958 seconds audit and 133,704,268 bytes of outputs, excluding census builds and pilot controls. Adding those processing stages to the present build and query wall gives about 1,752.48 seconds as a cross-run component sum, not a matched single cold execution. This bounded timeout says nothing about existence of a five-summand decomposition for the four targets. [pcc:unverified]

The [build receipt](build.receipt.json) records a cold release test build of 10 minutes 51 seconds, a cached census example build of 6 minutes 47 seconds, a cached query example build of 3.64 seconds, binary hashes and 489,165,515 bytes of isolated target artifacts. No external solver or hidden scalar was used in the query. [pcc:unverified]

The required `ca-icx` release build passed in 6 minutes 38 seconds. Touched-file rustfmt and prose lint passed. Required Clippy exited 101 with the same 167 existing library errors and byte-identical stderr SHA-256 as the prior baseline; see [quality receipt](quality.receipt.json). [pcc:unverified]
