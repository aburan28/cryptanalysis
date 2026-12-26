# Prospective lazy first-bridge ordinary panel

Status: frozen after the [amended constructed control](../ecc2k130-lazy-first-bridge-20261225/RESULT.md)
passed, before any ordinary query with this candidate. Reuse the four
coordinate-only targets and order from
`../ecc2k130-two-arm-ordinary-20261225/panel.json` (SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`).
No generating scalar enters the query or verifier.

Add an explicit native Rust `query-lazy-bridge` mode to the existing
ordinary example while preserving `query`, `query-mixed` and `verify`.
It uses the new exact group-root first-bridge theory, threshold-128
products for remaining S3 links, `lower_short_xors_to_cnf(4)`, the same
projected normal-weight-five base, adjacent mask
`[false,true,false,true,false]`, 100-conflict budget and independent
group/S6/signed-row replay. Record circuit variables/CNF/XOR, short-XOR
conversion, theory activation/root/guard/clauses/work, solver counters,
setup and full process costs. Commit mode and runner before the cold build.

Build the Rust1.88 release example in an initially absent isolated Cargo
target directory. Record complete cold build wall, child CPU, peak RSS,
binary SHA-256, binary bytes and target-directory bytes. Query
`blind-0`, `blind-1`, `blind-2`, `blind-3` in order, once each in a fresh
child capped at 35 s wall and 4 GiB address space. Include target
validation, construction, conversion, group-root theory, SAT, replay and
output in the cap. Retain create-new stdout, stderr, result and receipt.
No retry, skipped ID, changed cap, or post-outcome model selection.
Timeout/OOM is censored, not UNSAT.

If any output is `verified_relation`, run the separate native `verify`
mode on that coordinate-only target and output under 35 s/4 GiB. Count
only independently replayed rows and compute their rank modulo the
published prime subgroup order. Report every failure and complete
cold setup/query/verification/storage cost. Compare status and cost by
ID with the prior schoolbook, fixed-target and mixed-XOR panels.
A speed claim needs a matched signed-Frobenius Pollard-rho workload,
including setup and exact solution verification; a scalar claim needs
independent `[d]G=Q` on the public challenge. No asymptotic claim
follows from four bounded queries. [pcc:unverified]
