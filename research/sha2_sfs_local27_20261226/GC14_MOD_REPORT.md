# Carry-aware 14-step local-path probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_MOD_PROTOCOL.md), source and [manifest](GC14_MOD_MANIFEST.json) were committed before execution. No 14-step local pair or new SHA-256 SFS record was found. The verified lab count remains 25 steps.

Two focused Rust controls passed: modular carry pruning with render/parse roundtrip, and exact bit-condition projection against brute force for every 7^4 four-bit input pattern and all 16 four-bit deltas. The 9-step search control then returned a direct and IR-verified `Pair` in 0.383 seconds and 949 decisions.

The 14-step `{4,12,13}` target stopped `Budget` at 120.001 seconds after 130,087 decisions, 64,126 contradictions and 12 restarts. It reached phase 2 and returned no pair. The terminal primary-bit census was 13 open, 0 unsigned difference, 1,373 equal and 214 fully fixed. The exact carry-state compatibility checker confirms that this terminal branch remains compatible with the required modular differences at W4, W12, W13, A5 and E9. Compatibility does not establish that the remaining SHA-256 constraints can all be satisfied. This branch is retained as `runs/gc14_mod/resume_start.txt` for the separately frozen [continuation](GC14_RESUME_PROTOCOL.md).

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_mod/stdout.jsonl` | `e5130931eb07b23a6808f1d9b2463a136032fccd17f81a54807e252de920b1f4` |
| `runs/gc14_mod/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_mod/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_mod/mod_compat.json` | `d0b9918b0d2c405651e974651802b9b948facead195eecdf386046261af9afff` |
| `runs/gc14_mod/resume_start.txt` | `aaf0026f9bd7e019caac43b5fc7db524a768629e8257f58b740e8e1470a38d35` |
