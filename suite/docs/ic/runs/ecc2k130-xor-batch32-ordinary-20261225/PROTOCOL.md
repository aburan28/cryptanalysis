# Prospective exact batch-32 ordinary ECC2K-130 panel

Status: frozen after the [batch-32 constructed controls](../ecc2k130-xor-batch32-20261225/RESULT.md)
passed and before any ordinary query using this schedule. Reuse the
four coordinate-only targets and order from
`../ecc2k130-two-arm-ordinary-20261225/panel.json` (SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`).
No generating scalar enters a worker or verifier. [pcc:unverified]

Add a distinct native Rust `query-three-leaf-batch32` mode to the
ordinary example, preserving other modes. Use the same exact three-leaf
group-root theory, projected normal-weight-five base, adjacent mask
`[false,true,false,true,false]`, threshold-128 products for remaining
S3 links, short-XOR cutoff four, 100-conflict budget and independent
group/S6/signed-row replay. Change only the solver's opt-in XOR schedule
to 32 decisions; enable one-second native phase telemetry for diagnosis.
The initial, level-zero and pre-SAT full parity fixpoints are mandatory.
Record setup, circuit size, conversion, theory and solver counters on
return, telemetry snapshots, complete process cost and storage. Commit
the mode and create-new runner before build or query. [pcc:unverified]

Build Rust 1.88 release example in an initially absent isolated Cargo
target directory, recording wall, child CPU, peak RSS, binary SHA-256
and bytes, target-directory bytes and all failures. Query blind-0 through
blind-3 **once each, in order**, in fresh processes capped at 35 s wall
and 4 GiB address space. All target validation, construction, theory,
SAT, replay and output count toward the cap. Preserve create-new
stdout, stderr, result and receipt. No retry, skipped ID, changed cap
or post-outcome model selection. Timeout/OOM is censored, not UNSAT.

For blind-0, predict fewer than 353 XOR passes and more than 308
decisions at the last telemetry snapshot at or before 30.021 s of
search, versus the prior eager telemetry. If that timestamp is not
reached, report the closest available snapshot without a matched
claim. Record phase timings, parity scans/row operations and relation
status by ID; lower pass counts alone are not relation yield. If any
query returns `verified_relation`, run the separate native `verify`
mode on that target and output under 35 s/4 GiB. Count only independently
replayed rows and rank modulo the published prime subgroup order.
Report complete cold setup/query/verification/storage costs and compare
with eager three-leaf and other frozen panels. A speed claim needs a
matched signed-Frobenius rho workload including full costs; a scalar
claim needs independent `[d]G=Q` verification. No asymptotic oracle
claim follows from this bounded panel. [pcc:unverified]
