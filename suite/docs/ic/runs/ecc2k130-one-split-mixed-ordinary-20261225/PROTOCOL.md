# Prospective one-split mixed-XOR ordinary panel

Status: frozen after the constructed [mixed-XOR control](../ecc2k130-one-split-mixed-xor-20261225/RESULT.md)
passed, before any ordinary query with this encoding. Reuse exactly the
four coordinate-only targets and order from
`../ecc2k130-two-arm-ordinary-20261225/panel.json` (SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`).
No generated scalar is supplied to the query or verifier.

Add an explicit `query-mixed` mode to the existing native Rust ordinary
example while preserving `query` and `verify`. It uses the same masked
two-arm normal-weight-five source, adjacent mask
`[false,true,false,true,false]`, fixed-target S3, normal-seed branch
priority and 100-conflict budget. The only encoding change is the
threshold-128 one-split field product plus one call to
`lower_short_xors_to_cnf(4)` before search. Record rows lowered, clauses
added, conversion/setup time and resulting circuit size. Commit this
mode and the process runner before building or querying.

Build the Rust1.88 release example in an initially absent isolated Cargo
target directory. Record complete cold build wall, child CPU, peak RSS,
binary hash and disk size. For `blind-0`, `blind-1`, `blind-2`, `blind-3`
in order, start one fresh `query-mixed` child per target under 35 s wall
and 4 GiB address space, including target validation, construction,
conversion, search, replay and output. Use create-new stdout, stderr,
result and receipt; do not retry, skip, reorder or change limits after
outcomes. A timeout or OOM is censored, not UNSAT.

For each `verified_relation` output, run the separate native `verify`
process on the same coordinate-only panel/ID under 35 s/4 GiB, requiring
exact group addition, S6 and signed original-column row equality. Count
only independently replayed rows and compute their rank modulo the
published prime subgroup order. Report all four statuses, failures,
setup/query/replay costs and retained bytes, including cold build. Compare
per-ID with the prior schoolbook and fixed-target receipts using the same
panel and limits. A speed claim also requires a matched signed-Frobenius
Pollard-rho workload including its full setup and verification costs;
do not infer one from a four-target panel. A scalar claim requires exact
`[d]G=Q` checking on the public target. [pcc:unverified]
