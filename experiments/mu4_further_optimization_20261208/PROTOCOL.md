# Prepared μ4 factor-base local diagnostic

Compare the previous word-sized solver with the prepared factor-base solver
on the same public K0 curve over GF(2^9), G=(0x160,0x1d2),
Q=(0x6e,0x12f)=[3]G. Use seed 42, factor index 0, two summands,
5,000 maximum trials, a single worker and a 30-second process timeout.

One warmup and five measured rounds run native A, old native, previous fast μ4,
prepared fast μ4, and native B. Reverse arm order on alternate rounds. Native
A/B use the new binary and identical enumeration strategy; old native uses the
old binary to detect differences unrelated to the μ4 preparation change. The
old and new binaries come from different revisions, so residual changes remain
a confounder even with that control. Compare medians of
relation time and process wall and CPU time. The new backend must report
positive fast attempt count and zero fallbacks. Preserve every output, return
code, command, hash and failure; stop on a failed known-answer check. There
are no retries. Repeated measurements of the same seed are not independent
instances; this is an unisolated shared-host debug-build toy diagnostic.

The previous binary is `/tmp/mu4-word-exact-ca-ic`, SHA-256
`f9c4fe92354c3f42792e469b52b8161432c0af6848ef4bae77338d6c9af867c1`.
Record the new source revision and binary hash before execution. The user
previously authorized local diagnostics without the unavailable S3
checkpoint and with isolated PR storage rather than shared registry/S3.
