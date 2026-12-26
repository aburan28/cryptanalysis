# Three-leaf exact group-root ordinary ECC2K-130 panel

The [prospective protocol](PROTOCOL.md), native Rust `query-three-leaf`
mode and [runner](../../../../../tools/ecc2k130_three_leaf_ordinary_runner.py)
were committed before the cold build and queries at `a6e2c1c11`. The
unchanged [coordinate-only panel](../ecc2k130-two-arm-ordinary-20261225/panel.json)
has SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`.
No generating scalar entered a worker. The projected normal-weight-five
source has 1,181,807 signed Frobenius columns; its original and adjacent
image union contains 619,266,868 signed points. No persistent factor-base
table was built. [pcc:unverified]

The isolated Rust 1.88 release [cold build](cold-build.receipt.json)
started with an absent target directory and passed in 447.866 s wall,
1,149.804 s child user and 50.991 s child system, at 4,023,728 KB peak
RSS. Binary SHA-256:
`32b27593e608e683bf3601e29a5413a25cb3bf782f3d24b49c629931c7124b9a`.
The binary occupies 1,409,088 bytes and the isolated target directory
427,618,462 bytes. Build receipt SHA-256:
`b5086c75348377b0d76bdbc313279a4b9d2056878e89d65f055a297636404481`.

All four IDs were queried **once, in order**, in fresh children with
35 s wall, 4 GiB address space and 100-conflict internal budget. Every
process exited 124 without a model or result file. These are censored
timeouts, **not UNSAT**. Each circuit had 228,178 variables, 647,955 CNF
clauses and 12,599 XOR rows. Short-XOR conversion lowered 4,287 rows
to 18,846 clauses. Each query logged one exact three-leaf theory
activation with four roots, 16 guard literals and 516 guarded clauses.
Solver and further theory counters were unavailable because no query
returned. [pcc:unverified]

| ID | Setup s | Conversion s | Complete wall s | Child user / sys s | Peak RSS KB | Receipt SHA-256 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| blind-0 | 5.045 | 0.076 | 35.079 | 31.772 / 3.222 | 917,556 | `5c645567000464752b23ae635a10345efd3aae6f30c1e7cc3e00449162876cab` |
| blind-1 | 3.267 | 0.074 | 35.082 | 33.553 / 1.415 | 917,604 | `98c6842da1585dbb75c98eb0e7d5a572b64adcb3301fd6cb64ed92d09ab932ea` |
| blind-2 | 3.600 | 0.088 | 35.096 | 33.094 / 1.855 | 917,016 | `e2049b68315f95b29271092e3595db2cc0305bfddab0618efe66c5e7ccbb9431` |
| blind-3 | 4.405 | 0.080 | 35.072 | 33.209 / 1.719 | 917,876 | `8459be83a54ad8f94010e2a03e25e1d25df344d8d8a44d5e4a721760f570f9dc` |

All eleven raw streams and receipts are committed in this directory;
they occupy 9,840 bytes. Every receipt records the command, caps, return
code, costs and stream hashes. The panel occupies another 621 bytes,
excluding the binary and target directory above. Four queries cost
140.328 s sequential wall, 131.628 s child user and 8.210 s child
system. Cold build plus queries cost 588.194 s wall, 1,281.432 s child
user and 59.201 s child system. No separate verification process ran
because no query returned a witness. [pcc:unverified]

On identical targets and limits, the original schoolbook, fixed-target
schoolbook, one-split mixed-XOR and lazy first-bridge panels also timed
out all four IDs. The three-leaf circuit and peak query RSS were smaller
than the first-bridge circuit (228,178 versus 269,713 variables; 647,955
versus 768,258 clauses; 917,016–917,876 versus 1,224,048–1,224,348 KB),
but completed relation yield did not improve. The measured yield is
**zero independently replayed rows from four capped attempts**, independent
relation rank **zero**. There is no public-target relation, challenge
scalar, matched signed-Frobenius rho speedup or `p^{o(1)}` relation
oracle. This bounded result does not prove a decomposition impossible
at larger budgets. [pcc:unverified]

## Decision

The exact three-leaf theory passed constructed controls but did not make
this SAT search an affordable ordinary-target oracle. Retain it as an
exact-parameter component and stop scaling this bounded panel. A
successor must change the search structure or factor-base coverage;
every new candidate still needs a prospective protocol and independently
replayed ordinary witnesses before rank or rho comparisons.
