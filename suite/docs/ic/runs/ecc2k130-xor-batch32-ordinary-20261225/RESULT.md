# Exact batch-32 parity ordinary ECC2K-130 panel

The [prospective protocol](PROTOCOL.md), distinct native Rust
`query-three-leaf-batch32` mode and [runner](../../../../../tools/ecc2k130_xor_batch32_ordinary_runner.py)
were committed at `588ddc48d` before build or queries. The same
[coordinate-only panel](../ecc2k130-two-arm-ordinary-20261225/panel.json)
has SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`.
No generating scalar entered a query. The factor-base source has
1,181,807 signed Frobenius columns, and its original/adjacent image
union contains 619,266,868 signed points. No persistent factor-base
table was built. The circuit, projected normal-weight-five source,
adjacent mask, 100-conflict budget and independent verifier matched the
eager three-leaf panel; only XOR scheduling and one-second telemetry
changed. [pcc:unverified]

The isolated Rust 1.88 release [cold build](cold-build.receipt.json)
started with an absent Cargo target directory and passed in 455.291 s
wall, 1,165.840 s child user, 51.834 s child system and 4,039,508 KB
peak RSS. Binary SHA-256:
`a8a64a389b4e449e75ef1ec60b45f53ad6342a5da2497b453cb9c035a577e8f0`;
binary size 1,413,000 bytes, isolated target-directory file bytes
427,639,957. The build receipt SHA-256 is
`00599c77f24a684c971497374cd0114f38345621ddee9fae63ab69cd6388a6c9`.

The four targets were queried **once each, in order**, in fresh children
under 35 s wall and 4 GiB address space. All four returned process code
zero with status `unknown_or_rejected`, no witness, at the exact
100-conflict internal budget. The solver's budget check returns
`Unknown` at that count, so these are **budget exhaustion**, not SAT,
UNSAT or proof that a decomposition does not exist. Every circuit had
228,178 variables, 647,955 CNF clauses and 12,599 XOR rows; 4,287
short rows became 18,846 clauses. Every query logged one three-leaf
theory activation with four roots and 516 guarded clauses. No separate
verifier ran because no model was returned. [pcc:unverified]

| ID | Setup s | Complete wall s | Child user / sys s | Peak RSS KB | Decisions / conflicts / XOR passes / row scans | Receipt SHA-256 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| blind-0 | 3.885 | 18.659 | 15.532 / 3.088 | 918,268 | 3,456 / 100 / 151 / 382,310 | `8306cb75e3f805fe718fc743ae7dbe70ca8b165cec66e0f991b0239fad929925` |
| blind-1 | 3.629 | 20.095 | 17.572 / 2.392 | 918,212 | 3,456 / 100 / 151 / 382,310 | `18ec8013cd881dbe736f96d984ea448f1791b83ba97b8e60b539635cb21758fc` |
| blind-2 | 2.361 | 16.079 | 14.913 / 1.090 | 918,204 | 3,456 / 100 / 151 / 382,310 | `960606c118f34a18a6a905a2c416f8719b2fa4c04f9cc16eb592ce9d9f47186d` |
| blind-3 | 2.786 | 18.540 | 17.028 / 1.417 | 918,324 | 3,456 / 100 / 151 / 382,310 | `9e772195b4e6f61574e7d013e746ad8f1003e9c2231f5d8aca34b35249623b79` |

All raw streams, result JSON and receipts are committed in this
directory and occupy 28,122 bytes, plus the 621-byte panel and build
outputs above. The four queries cost 73.374 s sequential wall, 65.045 s
child user and 7.987 s child system. Cold build plus queries cost
528.665 s wall, 1,230.885 s child user and 59.822 s child system.
The receipt/result/stream SHA-256s and exact commands are retained.
[pcc:unverified]

The frozen blind-0 prediction used a telemetry snapshot at 30.021 s
of search. Batch-32 completed at about 14.6 s of search, so that
specific 30-second comparison was **not observable**. At matched
approximately 14-second snapshots, batch-32 had 2,944 decisions,
83 conflicts, 135 XOR passes and 382,310 row scans; eager three-leaf
had 77 decisions, zero conflicts, 94 XOR passes and 797,710 row scans.
Thus batching advanced search and cut row scans at that time, but did
**not** reduce pass count at matched time. The full batch-32 run reached
100 conflicts in 16.079–20.095 s complete wall; the eager panel timed
out at 35 s before the 100-conflict budget. All four batch runs reported
the same solver counters, consistent with a shared search prefix not yet
meaningfully distinguished by target constraints; counters alone do
not prove that the targets are equivalent. [pcc:unverified]

The observed ordinary-target yield is **zero independently replayed
rows from four bounded attempts**, independent relation rank **zero**.
Improved conflict throughput does not establish a relation oracle or a
matched signed-Frobenius Pollard-rho speedup. No public-target relation,
ECC2K-130 scalar or `p^{o(1)}` algorithm was obtained. The next test
must target the algebraic search structure or target coupling, not just
raise the conflict budget without evidence. [pcc:unverified]

## Repository checks

The Rust 1.88 release [ca-icx build](ca-icx-build.receipt.json) passed
after the frozen queries in 364.858 s wall, 929.079 s child user,
32.127 s child system and 4,035,724 KB peak RSS. Its receipt SHA-256
is `4fc3804c4d7a39f8fe3c1ab2791f98c21088bddce65ac4cde4c7d2ed4c5b0bda`.
The required [whole-suite Clippy](clippy.receipt.json) exited 101 after
105.220 s on 167 existing library diagnostics, with none in the changed
SAT or three-leaf module; lint stopped before the example. Its complete
log remains under `.resume/xor-batch32-qa/`, SHA-256
`c0ef27bad9803b85e2c69a17871422ca05da2b781a59888a8cf2b44657075b2e`.
The receipt SHA-256 is
`48887e2ecfa459b409760d1f0825bfa4f32b9573b496ef8a6f8af2189083bdde`.
The research and artifact prepush gates passed. These checks add
470.078 s wall and 1,779 committed bytes to the costs above, without
changing the target outcomes. [pcc:unverified]
