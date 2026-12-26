# Local paired μ4 diagnostic

The user explicitly authorized a bounded local diagnostic without the S3 resume
checkpoint. Compare the existing `enumerate` and `mu4-enumerate` paths in the
previously verified debug executable `/tmp/mu4-known-answer-ca-ic`, SHA-256
`91eec5390c342a9dac477b3754dae00549764b3f2203ddf7332d3acf1a5e5813`, built from
cryptanalysis commit `35c8194fd56d42261051881f22c1aff5176220b7`. This executable
predates the later generic ecbench adapter and higher-arity extension.

Use public K0 over GF(2^9), `G=(0x160,0x1d2)`, `Q=(0x6e,0x12f)=[3]G`,
seed 42, factor index 0, two summands, at most 5,000 trials, one thread, and
the same input for all arms. Each round runs native A, μ4, and an identical
native B A/A control; reverse the native order in alternating rounds. Discard
one warmup round and retain five measured rounds. Each process has a 30-second
deadline; stop at the first failure, timeout, invalid point verification or
binary hash mismatch. No automatic retries. Preserve all raw outputs and exits.

Report medians of complete process wall time, CPU time and relation-collection
time separately, alongside native A/A variation and trial/relation counts.
The non-isolated shared host, debug build, single toy curve and one target make
this a local diagnostic, not a general cryptographic speedup or NIST result.

After committing and pushing the protocol, source, and Cargo.lock, build this
small harness with `cargo build --release --offline --locked --manifest-path
experiments/mu4_local_paired_20261208/Cargo.toml`. Run it under the required
benchmark-record wrapper with the frozen executable and a new output directory.
Attempt raw artifact upload and record any storage or benchmark-record blockers.

For this diagnostic the user approved retaining the record and raw outputs in
this dedicated PR instead of the shared registry and unavailable S3 bucket.
Pass this directory as `--root` to `tools/benchrec.py` so its record and local
progress stay here; do not modify the reserved shared registry. Mark raw S3
uploads as unavailable and retain every raw file in the PR, without claiming
that an S3 archive exists.
