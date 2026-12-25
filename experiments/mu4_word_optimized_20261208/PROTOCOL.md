# Local word-sized μ4 optimization diagnostic

Compare native enumeration, the checked μ4 reference and the new word-sized μ4
path on the exact public toy workload from the earlier local diagnostic:
K0 over GF(2^9), `G=(0x160,0x1d2)`, `Q=(0x6e,0x12f)=[3]G`, seed 42,
factor index 0, two summands, at most 5,000 trials and one worker. All arms use
the same debug-build executable `/tmp/mu4-word-optimized-ca-ic`, SHA-256
`f1d8a867d077a91a8f52d83384e0b33dd5b21b100c82768d384c58d2070ec640`, built from
cryptanalysis commit `f64d153bf7b6a67e0a02b8ab03ddf48f599bfbaa` with
`CARGO_PROFILE_DEV_DEBUG=0 cargo build --locked --bin ca-ic -j 1`.

Each round runs native A, reference μ4, optimized μ4 and native B; the two
native arms are identical A/A controls. Reverse arm order on alternate rounds.
One warmup precedes five measured rounds. Each process has a 30-second limit;
stop on the first error, timeout, hash mismatch, or incorrect public answer.
No automatic retries. Preserve all raw output and exit codes. Report medians
for whole-process wall, CPU and relation collection, the A/A variation and
trial counts. This is an uncontrolled shared-host, single-target, debug-build
diagnostic, not a general cryptographic or NIST-size performance claim.

The user authorized local diagnostics without the unavailable S3 checkpoint
and an isolated PR record rather than the reserved shared registry and disabled
S3 bucket. The local `.benchrec.json` keeps the record and progress here; retain
all raw outputs in this PR and mark S3 uploads unavailable.
