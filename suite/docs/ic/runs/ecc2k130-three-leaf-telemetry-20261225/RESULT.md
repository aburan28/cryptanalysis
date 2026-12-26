# Native SAT phase telemetry on ECC2K-130 blind-0

The [prospective protocol](PROTOCOL.md) was committed at `a3f900014`
before telemetry code or outcomes. Rust `Solver::enable_telemetry`, the
distinct `query-three-leaf-telemetry` mode and create-new runners were
committed at `d4c4f834f` before builds or controls. Telemetry was opt in;
the base, adjacent mask, circuit, short-XOR cutoff, branch priority,
100-conflict budget and exact witness verifier were unchanged. The
coordinate-only target came from the committed [panel](../ecc2k130-two-arm-ordinary-20261225/panel.json)
with SHA-256 `1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`.
No generating scalar entered the query. [pcc:unverified]

The Rust 1.88 release [test build](build.receipt.json) passed with cached
dependencies in 476.275 s wall, 1,156.430 s child user, 45.544 s child
system and 5,306,660 KB peak RSS. Test binary SHA-256:
`a231e864d9b5556b4142acbb034f6adc326ea7a5bc3a6f8231a460dfff284d0f`;
binary size 58,805,864 bytes. The [small SAT/UNSAT equivalence unit](telemetry_sat.receipt.json)
passed in 0.241 s wall/7,544 KB peak. The
[constructed positive and altered-target control](telemetry_fixed.receipt.json)
passed in 13.891 s wall/1,793,428 KB peak, with exact group/S6/signed-row
replay and negative UNSAT. Its log contains periodic snapshots from an
initial XOR pivot pass. These are correctness controls, not ordinary
relation yield. [pcc:unverified]

The isolated Rust 1.88 release [cold example build](cold-build.receipt.json)
began with an absent target directory and passed in 443.532 s wall,
1,136.911 s child user, 49.746 s child system and 4,022,880 KB peak RSS.
Query binary SHA-256:
`d60c63f7b3ae2960a040dd52c60a49695ee123f30cebdb84b31ac216d9576e2d`;
binary size 1,412,952 bytes, isolated target-directory file bytes
427,640,656. [pcc:unverified]

The sole [blind-0 query](blind-0.receipt.json) exited 124 at the frozen
35 s wall limit, 4 GiB address-space limit, without a model or result
file. It cost 35.062 s wall, 31.829 s child user, 3.130 s child system
and 917,084 KB peak RSS. Setup was 4.239 s; short-XOR conversion
0.085 s. The circuit had 228,178 variables, 647,955 CNF clauses and
12,599 XOR rows, of which 4,287 short rows became 18,846 clauses.
The prior uninstrumented blind-0 also timed out, at 35.079 s wall,
5.045 s setup and 917,556 KB peak RSS. Both outcomes are censored, not
UNSAT. No verifier ran because no witness returned. [pcc:unverified]

The query [stderr snapshots](blind-0.stderr.txt) contain 31 periodic
lines, from 0.004 through 30.021 s after telemetry started. Twenty-seven
lines show XOR pivot work, three XOR scan work and one the initial CNF
phase. At the last snapshot, **29.925 s of completed XOR propagation**
versus **0.058 s of completed CNF propagation** had accumulated: XOR was
99.81% of these two completed phase timings. The then-current XOR pass
was uncharged until completion, so 29.925 s is a lower bound on XOR time
at that instant. Counters were 353 XOR passes, 587,016 XOR row operations,
2,626,979 row scans, 186,110 clause visits, 308 decisions and zero
conflicts. By 19 s, row operations had reached 573,930, while many more
full row scans followed; repeated parity scans, rather than CNF conflict
analysis, consumed the later budget. This supports the frozen prediction
that XOR propagation used at least half the post-setup wall time. The
telemetry itself may add overhead; this is a phase diagnosis, not a
speed comparison. [pcc:unverified]

Both builds, two controls and one query cost 969.001 s sequential wall,
2,332.641 s child user and 104.724 s child system. The nine control
files originally occupied 5,786 bytes; seven are committed here and the
two nonempty stdout files remain under `.resume/three-leaf-telemetry-controls/`
with hashes in their receipts. All six cold-build/query raw files and
receipts are committed here and occupy 12,811 bytes. Thus 18,160 bytes
are committed here, plus the 621-byte panel, binaries and target
directory. Receipt SHA-256s, in test build/unit/constructed/cold build/
query order, are
`07b25c9c6293a886a6392c661cfe66163185544db0a7e79ca2c3c913d638d36a`,
`f7179917b98b55963e5b5c78c7d580d6e2feec9e401b11d1677e2747a354d540`,
`b03b6b933806c12bc4131c1578d68e5f75c362691d8b8660b639113282178a30`,
`4051fb27eb0b661cf71ea6e7831d78ef6ecc26263cada4e3013bbb1f0f82774a`,
and `ca3ee7df4f2d18a679a71b76058a3b920226c6d3a57a713feed932cad3154ec2`.

## Decision

The ordinary relation yield remains zero verified rows and rank zero.
The evidence identifies a concrete solver bottleneck: parity propagation
revisits roughly 12,599 rows across hundreds of passes before even the
100-conflict budget is approached. The next candidate should batch or
incrementally schedule exact XOR propagation while preserving SAT/UNSAT
answers and full parity checking before any accepted model. Freeze its
controls and ordinary panel separately before implementation. No matched
signed-Frobenius rho speedup, public-target scalar or `p^{o(1)}` oracle
follows from this diagnostic run. [pcc:unverified]

## Repository checks

The Rust 1.88 release [ca-icx build](ca-icx-build.receipt.json) passed
after the experiment in 334.755 s wall, 884.234 s child user, 29.807 s
child system and 4,035,284 KB peak RSS. Its receipt SHA-256 is
`5a4b450249389d8f6fedef9c803edc3a9f1be453bad7fdf92db9f40be1141269`.
The required [whole-suite Clippy](clippy.receipt.json) exited 101 after
99.887 s on 167 existing library diagnostics; none referred to the
changed SAT or three-leaf modules, and lint stopped before checking the
example. The complete log remains under `.resume/three-leaf-telemetry-qa/`
with SHA-256
`c0ef27bad9803b85e2c69a17871422ca05da2b781a59888a8cf2b44657075b2e`.
Its receipt SHA-256 is
`ad36a9a72f41fd18129c9d8f35afb2dc2f3014c4b1e2b9cd1deed955bc27eef7`.
The research and artifact prepush gates passed. These checks add 434.642 s
wall and 1,778 committed bytes to the costs above; they do not change
the frozen target outcome. [pcc:unverified]
