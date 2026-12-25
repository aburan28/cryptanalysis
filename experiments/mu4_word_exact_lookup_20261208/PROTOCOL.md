# Local exact-key μ4 optimization diagnostic

This is a separate local run of the exact-key revision after the first
word-sized μ4 diagnostic. All four arms use the same public K0 target over
GF(2^9): `G=(0x160,0x1d2)`, `Q=(0x6e,0x12f)=[3]G`, seed 42, factor
index 0, two summands, at most 5,000 trials and one worker. The debug executable
is `/tmp/mu4-word-exact-ca-ic`, SHA-256
`f9c4fe92354c3f42792e469b52b8161432c0af6848ef4bae77338d6c9af867c1`, built from
cryptanalysis commit `1c98f7bd353815ffe10e1854c1a22a1533a5aa95` with
`CARGO_PROFILE_DEV_DEBUG=0 cargo build --locked --bin ca-ic -j 1`.

The arms are native A, checked μ4, exact-key word μ4 and identical native B.
Reverse the entire order on alternate rounds, with one warmup and five measured
rounds. Each process has a 30-second limit; stop on the first error, timeout,
hash mismatch or incorrect public answer. No automatic retries. Retain all raw
output and exit codes. Report medians for process wall, CPU and relation time,
A/A variation and trial counts. This is an uncontrolled shared-host,
single-target debug-build diagnostic, not a general or NIST-size speed claim.

The user authorized local diagnostics without the unavailable S3 checkpoint
and an isolated PR record rather than the reserved shared registry and disabled
S3 bucket. The local `.benchrec.json` keeps the record and progress here; retain
all raw output in this PR and mark S3 uploads unavailable.
