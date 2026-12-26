# Prospective fixed-target S3 ordinary-query A/B

Status: frozen before any new ordinary-target query. The earlier masked
two-arm circuit's four 35-second/4-GiB queries all timed out. This A/B uses
the **same committed coordinate-only panel** at
`../ecc2k130-two-arm-ordinary-20261225/panel.json` (SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`),
the same projected normal-weight-five source, adjacent mask
`[false,true,false,true,false]`, native XOR, normal-seed branch priority,
100-conflict budget and target-ID order. Only the final S3 link is
specialized to a fixed target as tested in
`../ecc2k130-fixed-target-s3-20261225/RESULT.md`.

Build the Rust1.88 release query example in an initially absent isolated
Cargo target directory. Record complete build wall, aggregate child CPU,
peak RSS, binary hash and disk size. For each of the four IDs start a fresh
native query child under 35 seconds wall and 4 GiB address-space cap,
including validation, circuit construction, solve, witness replay and
output. Create-new per-ID stdout, stderr and receipt; no retry, omitted
target, changed limit or model selection. Report setup and whole process
costs, memory, output/storage and all status codes. A timeout is censored.

If a witness is returned, invoke the separate native Rust `verify` process
on the coordinate-only target and reported seeds/branches. Count it only
after exact group addition, S6 and signed original-column row replay, and
report independent row rank. Compare per-ID status/cost with the frozen
prior four-target receipts, including build costs. A speed or rho claim
requires a verified ordinary relation source and a matched full workload;
four negative queries alone establish neither. [pcc:unverified]
