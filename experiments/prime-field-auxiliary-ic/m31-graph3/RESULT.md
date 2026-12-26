# Graph-derived M31 basis: frozen local screen

Source and protocol were frozen at `b07ce1bd9` before the 75-arm run. The host was one Apple M4 Pro macOS process environment. `MANIFEST.json` pins the fixture, Rust/C++ control sources, runner, protocol and built binaries. `RAW.jsonl.gz` stores the byte-identical raw JSONL. The uncompressed stream SHA-256 is `5e4fa77d3077495e86940adcd5bd8226285ea2c0cde9eb0f16a57b015e0d5348`. The compressed file SHA-256 is `bfadb23333f57af11b28a32cf37739a87647988e5e014c006f3f3d2701c8bac2`. There were five public targets, three deterministic seeds each and five fresh-process arms per block, without retry or replacement. All 75 processes returned a scalar independently verified by Python generator multiplication; all 15 graph certificates had all 348 seed rows independently replayed in Python affine arithmetic.

Median times below are milliseconds. Wall spans process start through JSON parsing and independent answer verification. Child CPU counts the worker process, excluding parent Python parsing/replay. Compilation and frozen fixture loading were excluded. All IC timings include basis construction, pair-index setup, relation collection, elimination and certificate replay.

| Arm | Wall median | Child CPU median | Median queries | Seed rows |
| --- | ---: | ---: | ---: | ---: |
| Graph3 B384, 36 roots | 24.842 | 21.920 | 1,881 | 348 |
| Interval m3 B384 | 83.196 | 80.579 | 10,188 | 0 |
| Grouped m2 B384 | 9.116 | 6.644 | 13,269 | 383 |
| Archived C++ rho | 10.818 | 7.397 | — | — |
| Batched BSGS | 5.358 | 3.563 | — | — |

Median **paired control/graph3** ratios and graph3 win counts across 15 blocks:

| Control | Wall ratio | Wall wins | CPU ratio | CPU wins |
| --- | ---: | ---: | ---: | ---: |
| Interval m3 | 3.256 | 14/15 | 3.538 | 15/15 |
| Grouped m2 | 0.365 | 0/15 | 0.308 | 0/15 |
| Rho | 0.439 | 2/15 | 0.343 | 2/15 |
| Batched BSGS | 0.220 | 0/15 | 0.161 | 0/15 |

The graph reduces the number of target-dependent rows and gives a large same-target improvement over the unseeded three-summand collector. It fails the frozen cold single-target gate against grouped m2, rho and BSGS. This is a component-level relation-collection result, not evidence of a new best end-to-end algorithm. The graph has no known generator shifts in its seed rows, but the measured pair index still carries 25,196 collision witnesses at B384 versus six for the interval basis. The indexed online path performs a median 1,423,027 pair lookups and 1,428,736 generated candidates, contributing a median 14.805 ms online; median pair-index setup is 4.272 ms. The dense additive graph creates identities among pair sums, so pair-index collision overhead is a plausible explanation for part of the remaining cost. The result does not isolate that overhead causally.

The graph structure limits what a topology change alone can do. Parsing the first graph certificate gives 36 root vertices and 348 distinct edges, with degrees 18–20 and 6,386 unordered pairs of edges sharing a root. Any simple graph with 36 vertices and 348 edges has at least 6,384 such pairs: its degree sum is 696, and the convex sum of `choose(degree, 2)` is minimized by twelve degree-20 and twenty-four degree-19 vertices. Each shared-root edge pair gives an additive identity `R_ij + P_k = R_ik + P_j`, although the pair index's 25,196 collision-witness count uses its own signed-orbit conventions and is not identical to that combinatorial count. This construction is already within two shared-root identities of the degree-balanced minimum. Reducing the measured cost substantially requires a different representation or probe algorithm, or a different number of roots/edges; rewiring this graph at fixed size cannot remove the structural identities.

A development-only parameter screen on the first public target and seed 17 tried graph roots 29–192 at B384, and B256–1280 with near-minimal root counts. B384 with 36 roots had the lowest observed cold process time in that screen; those runs were used only to choose the frozen configuration. They are not pooled with the frozen panel. A follow-up should change the representation or probe algorithm and measure its full cold cost with the same strong controls.
