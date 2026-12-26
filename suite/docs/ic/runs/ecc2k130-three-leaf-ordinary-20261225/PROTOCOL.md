# Prospective three-leaf ordinary ECC2K-130 panel

Status: frozen after the [constructed control](../ecc2k130-three-leaf-lazy-bridge-20261225/RESULT.md)
passed, before any ordinary query with this candidate. Reuse the same
four coordinate-only targets and order in
`../ecc2k130-two-arm-ordinary-20261225/panel.json` (SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`).
No generating scalar enters the query or verifier. [pcc:unverified]

Add a distinct native Rust `query-three-leaf` mode to the existing ordinary
example and create-new runner. Preserve the other modes. Use the exact
three-leaf group-root theory, projected normal-weight-five base, adjacent
mask `[false,true,false,true,false]`, threshold-128 multiplication for
the remaining S3 links, short-XOR cutoff four, 100-conflict budget and
independent group/S6/signed-row replay. Record circuit variables/CNF/XOR,
conversion, theory activations/root/guard/clauses/work and solver stats
when returned, full process setup/query/replay costs and storage. Commit
the mode and runner before the cold build or query.

Build the Rust 1.88 release example in an initially absent isolated Cargo
target directory, recording wall, child CPU, peak RSS, binary SHA-256 and
bytes, and target-directory bytes. Query blind-0 through blind-3 once each,
in order, in fresh children capped at 35 s wall and 4 GiB address space.
Target validation, construction, theory, SAT, independent replay and
output all count toward the cap. Keep create-new stdout, stderr, result
and receipt files. Do not retry, skip an ID, change the cap or select a
model after seeing outcomes. Timeout/OOM is censored, not UNSAT.

If any query returns `verified_relation`, run the separate native `verify`
mode on its coordinate-only target and output under 35 s/4 GiB. Count only
independently replayed rows and compute their rank modulo the published
prime subgroup order. Report every failure and complete cold setup/query/
verification/storage cost. Compare by target with the prior schoolbook,
fixed-target, mixed-XOR and one-bridge panels. A speed claim needs a
matched signed-Frobenius Pollard-rho workload including full costs; a
challenge-scalar claim needs independent `[d]G=Q` verification. Four
capped queries alone cannot establish an asymptotic oracle.
[pcc:unverified]
