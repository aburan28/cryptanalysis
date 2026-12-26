# Prospective native SAT phase telemetry

Status: frozen after the [three-leaf ordinary result](../ecc2k130-three-leaf-ordinary-20261225/RESULT.md)
and before telemetry code, build or run. That result timed out all four
coordinate-only targets at 35 s/4 GiB. Its first target receipt SHA-256
is `5c645567000464752b23ae635a10345efd3aae6f30c1e7cc3e00449162876cab`.
The exact search bottleneck is unknown because timeout kills the solver
before it returns final counters. [pcc:unverified]

Add opt-in native Rust telemetry to the existing CDCL/XOR solver, with
monotonic elapsed time, current phase/progress, and current decisions,
conflicts, clause visits, XOR passes/row operations/scans, and cumulative
finished CNF/XOR propagation time. Emit at most one line per second,
including from long CNF or XOR propagation loops. Keep the normal solver
path off by default; telemetry must not alter a clause, branch priority,
conflict budget or answer. Expose a distinct `query-three-leaf-telemetry`
mode in the coordinate-only example. Before target work, run a small
SAT result-equivalence unit and the exact constructed positive/altered-
target control with telemetry enabled; preserve failures. Use Rust 1.88
release builds and record all build/test costs and binary hashes.
[pcc:unverified]

Then query **only blind-0 once** from the committed panel SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`,
with a fresh process, 35 s wall and 4 GiB address-space limits, and the
same 100-conflict budget, base, adjacent mask, circuit, short-XOR cutoff
and independent replay as the ordinary three-leaf panel. Retain
create-new stdout/stderr/result/receipt and complete cold setup/query/
verification/storage costs. Compare status and setup with the earlier
blind-0. If a relation returns, run the separate coordinate-only native
verifier and count it only after exact replay. Timeout remains censored.

Prediction: after circuit setup, at least half of the observed solver
wall time is spent inside XOR propagation. Falsify this if phase snapshots
or finished timing counters show CNF propagation, analysis or another
phase dominating. If periodic lines do not appear before timeout, report
the instrumentation failure; do not infer a phase. Choose the next
search reduction from observed phase and operation counts, not from the
smaller circuit alone. A telemetry run is diagnostic and makes no
relation-yield, rho-speedup, scalar or `p^{o(1)}` claim. [pcc:unverified]
