# Cold M31 seeded graph factor-base result

Source was committed at `170682c92`; `PROTOCOL.md` and `run.py` were
committed at `e246597ed` before the panel. `MANIFEST.json` pins source,
fixture and binary hashes. `RAW.jsonl` retains all 90 fresh-process arms,
SHA-256 `e01a37da0b26579c0f760ae093827884d1049ad0a338a9743a754a1591702b69`.
All six arms solved on all 15 same-target/seed blocks. Independent Python
generator multiplication verified every scalar, and all six answers agreed
within each block. The runner independently replayed every target-independent
seed row for each grouped arm in Python affine arithmetic, outside the timing
window. The Rust certificate verifier checked all seed and collected rows
inside the timed worker. There were no failures, timeouts, censored outcomes
or replacement arms. [pcc:unverified]

| Arm | Charged wall median ms | Charged child CPU median ms | Pair-index setup median ms | Online median ms | Query median | Seed rows | Pair-key classes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Interval B384, 22-bit bitmap | 26.646 | 24.456 | 3.166 | 18.793 | 1,367,504 | 0 | 147,450 |
| Grouped 16 | 16.120 | 13.091 | 6.508 | 3.089 | 211,454 | 360 | 95,494 |
| Grouped 64 | 13.517 | 11.282 | 6.070 | 1.473 | 66,711 | 378 | 102,961 |
| Grouped 384 | 9.729 | 7.252 | 3.513 | 0.957 | 13,701 | 383 | 146,689 |
| Archived C++ rho | 12.309 | 9.548 | — | — | — | — | — |
| Batched BSGS | 5.471 | 3.564 | — | — | — | — | — |

Median paired interval/grouped384 ratios were **2.707 wall** and **3.379
CPU**, with grouped384 winning all 15 blocks on both clocks. The median
paired rho/grouped384 ratios were **1.248 wall** and **1.298 CPU**, but
grouped384 won only **11/15** on each clock, below the frozen 12/15 gate.
Median paired BSGS/grouped384 ratios were **0.571 wall** and **0.488 CPU**;
grouped384 won only 1/15 wall and 0/15 CPU. It therefore fails the strong
control gate, and no fresh-seed confirmation was run. Ratios are medians of
paired ratios, not quotients of displayed arm medians. [pcc:unverified]

This construction changes the algorithmic workload: for grouped384, 383
certified b=0 rows identify all factor-base points as known shifts of one
unknown point, leaving only a few target-dependent rows to collect. The
reduction from 1.37 million to 13,701 median queries is genuine for these
runs, but it must not be interpreted as a faster general index-calculus
relation predicate. In particular, opposite-sign pairs cancel the unknown
point and have known generator logarithms. `ShiftRelations.lean` kernel-checks
this algebra and shows same-sign pairs retain twice that unknown point. The
route is therefore closely related to classical meet-in-the-middle, and the
matched BSGS result is decisive against claiming a new DLP method here.
The Lean proof is about group equations, not Rust memory behavior or timing.

`ShiftRelations.lean` compiled with Lean 4.35 and Mathlib. Its three
theorems have no `sorryAx`; the printed axioms are `propext` and `Quot.sound`.
The new Rust `seeded.rs` integration test accepts a valid public b=0 row and
rejects an incorrect generator coefficient, a target-dependent row and a
duplicate row. Local release test and all-target Clippy passed. These checks
support the row contract; they do not turn this empirical result into a
formal performance theorem.

The wall clock charged fresh processes, basis construction, pair index,
seed-row validation and elimination, target relation search, certificate
replay, output parse and independent scalar verification; rho input
construction was also charged. The reported CPU value is child CPU from
`RUSAGE_CHILDREN`: it charges worker setup through exit, but excludes parent
Python parsing and answer-check CPU. This clarifies the frozen protocol's
"child CPU clock" wording without changing its timing boundary or data.
Compilation and fixture loading were outside the clocks.
The 383 Python seed-row audits per grouped384 arm ran after its timing
record was closed. All runs used one shared Apple M4 Pro host with
uncontrolled scheduling and OS caches. BSGS is deterministic for a fixed Q,
so its three repetitions per target are repeats, not independent problems.
Rust and C++ receive the same numeric seed but use different walks.
[pcc:unverified]
