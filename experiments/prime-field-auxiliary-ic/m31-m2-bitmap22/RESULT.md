# Cold M31 m2 x-bitmap width result

`PROTOCOL.md` and the runner were committed at `c4d5e1c8f` before the run.
`MANIFEST.json` pins the source, public fixture and binaries; the IC binary
SHA-256 is `b52e9d7b4d2bfbbd7fc21b973da4d68e30430ab285347918a6a9a6fe9666f671`.
`RAW.jsonl` contains all 45 fresh-process arms, SHA-256
`a57acf88441d5a4f65c4ef84b4dff4ded83804c6ea62cc61de8ec4ddb7a8b957`.
All 15 target/seed blocks completed under every arm. Independent public
generator multiplication verified all 45 answers, and the recovered scalar
matched across 20-bit, 22-bit and rho arms in each block. There were no
failures, timeouts, censored outcomes or replacement runs. Within every
20/22-bit pair the ordered basis, complete certificate, scalar, work counts
and pair-index counters were identical. [pcc:unverified]

| Arm | Median charged wall ms | Median charged CPU ms | Median pair-index setup ms | Median online ms | Median queries | Median relations |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20-bit bitmap | 29.748 | 26.081 | 3.121 | 20.384 | 1,367,798 | 210 |
| 22-bit bitmap | 26.883 | 24.166 | 3.164 | 18.605 | 1,367,798 | 210 |
| Archived rho | 11.054 | 8.466 | — | — | — | — |

The median paired 20/22 ratios were **1.0642 wall** and **1.0869 CPU**;
the 22-bit bitmap won 15/15 blocks on each clock. Target-level paired wall
medians were 1.052, 1.036, 1.056, 1.171 and 1.064; CPU medians were 1.069,
1.062, 1.072, 1.134 and 1.088. The prespecified 1.15 threshold was missed,
so this screen does not select 22 bits as the default. Its improvement is a
local lookup effect, with no change in relation probability or matrix work.
The 22-bit arm still cost **2.4091 times rho wall** and **2.8154 times rho
CPU** by median paired ratios. [pcc:unverified]

Wall and child CPU charged the complete fresh process, basis generation,
pair-index construction, relation collection, elimination, certificate
replay, result parsing and independent answer check; rho input preparation
was charged too. Compilation and frozen fixture loading were outside the
clock. This was a single Apple M4 Pro host with uncontrolled scheduling and
OS cache state. The same numeric seed identifies matched cases, but Rust and
C++ walks do not use identical random traces. This result is producer-run
evidence for these public targets, not an independently replicated speedup.
