# One-split Karatsuba two-arm gate

The [prospective threshold-128 protocol](PROTOCOL.md) was committed at
`2615eca07` before implementation or outcomes. Opt-in Rust code and exact
controls were committed at `ddbe6b1c3` before the release build and tests.
The backend makes one Karatsuba split for 131-bit polynomial products,
using schoolbook leaves of widths 65, 66 and 66. The curve, factor-base
family, adjacent mask, fixed-target S3, branch priority and exact
group/S6/signed-row verifier were unchanged. [pcc:unverified]

The Rust1.88 release test [build](build.receipt.json) passed in 504.413 s
wall, 1,242.700 s aggregate child user, 46.411 s child system, and
5,321,640 KB peak child RSS, with cached dependencies. Its binary SHA-256
was `d00ccc5ddbb1967c16c3f562f107c55290fbb405d439577428067274b06136e5`.
Build receipt SHA-256:
`a159f2bd03d9cf1ddf651fa3df509c61bc2341c7a95cb9a40e6d5fcbb2914501`.

The [field-product control](product.receipt.json) passed on all four fixed
operand pairs. Every native product output was SAT and its bit-zero-flipped
output UNSAT. These four checks are not an exhaustive proof. The isolated
one-product systems, including input/output registers, were:

| Encoding | Variables | Stored CNF clauses | XOR rows | Construction s |
| --- | ---: | ---: | ---: | ---: |
| Schoolbook | 17,554 | 51,483 | 131 | 0.031324 |
| Threshold-128 | 13,976 | 38,811 | 777 | 0.024588 |

The candidate has 12,937 coefficient AND leaves versus 17,161 schoolbook.
The capped field control took 0.471 s whole wall, 0.178 s child user,
0.090 s child system and 37,796 KB peak child RSS. Receipt SHA-256:
`a1abd66cc0ce627dce2bc0d9ba5cab15cd287769efde825e431606ed66b1ffc7`.

The [constructed five-point control](two_arm_fixed.receipt.json) built a
311,248-variable circuit with 861,975 stored CNF clauses and 22,596 XOR
rows in 9.025 s. The process then aborted during solving with
`memory allocation of 38912 bytes failed` under the frozen 4-GiB
address-space limit. Its exit was `-6` after 35.019 s whole wall,
21.402 s child user, 13.518 s child system and 3,579,324 KB peak child
RSS. Receipt SHA-256:
`285df6a58e7a99e05ed9dbbced5d1b53ce75593214d133f7d33bf6461b427043`.
Raw stream hashes are in the receipt and the streams remain in
`.resume/karatsuba128/`. RSS is below 4 GiB because the address-space
limit also includes virtual mappings and reservations.

The complete cached-dependency build and both controls cost 539.903 s
sequential wall time. Their nine raw streams/receipt files occupy 4,275
bytes; this excludes the compiled binary and Cargo cache. No factor-base
setup, ordinary query or replay storage was incurred by this gate.

The positive fixed witness never returned SAT, so no group/S6/signed-row
replay occurred and the altered-target negative was not reached. This is a
bounded solver resource failure, not a finding that the constructed or
ordinary target lacks a decomposition. The prior default schoolbook path
passed its constructed positive and altered-target negative under the
same cap at 389,964 variables, 1,140,759 clauses, 8,384 XOR rows and
2,166,100 KB peak RSS. The one-split variant reduces CNF but still exceeds
the solver memory limit. Per protocol, it received no ordinary-target
query. It produced **zero ordinary relations and no rank, matched rho
speedup, public scalar or `p^{o(1)}` oracle**. Another multiplier
threshold alone is not supported by these resource results; the next
candidate should change the relation-search/solver memory structure.
[pcc:unverified]

The final Rust1.88 release `ca-icx` build passed. Touched-source rustfmt,
Python syntax, diff, research, artifact, checkpoint and new-report PCC
prose lint gates passed. Required whole-suite release Clippy still exits on
167 existing library diagnostics, none naming either changed Rust module;
its retained log is `.resume/karatsuba128/clippy.stderr.txt`.
