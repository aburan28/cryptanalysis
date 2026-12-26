# Pre-outcome launch amendment

The first launch exited 127 before the Rust census started because this
environment has no `/usr/bin/time`. Its stderr is preserved locally at
`.resume/adjacent-union/stderr.txt`; stdout was empty and no `result.json`
exists. No projected key was processed and no mathematical outcome was seen.

Use `tools/ecc2k130_adjacent_union_runner.py` for the single census attempt.
It launches the unchanged release Rust binary with `timeout 1200s`, a 2-GiB
`RLIMIT_AS`, create-new stdout/stderr files, monotonic wall timing, child
user/system time and kernel peak child RSS. The original shard inputs,
frozen acceptance criteria and 1,200-second/2-GiB caps remain the same. The
runner writes a create-new receipt even on failure. This amendment and runner
must be committed and checkpointed before that attempt. [pcc:unverified]
