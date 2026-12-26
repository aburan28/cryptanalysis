# First-round modular-difference probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_EARLY_MOD_PROTOCOL.md), [manifest](GC14_EARLY_MOD_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step positive control returned a direct and IR-verified `Pair` in 0.490 seconds. The 14-step `{4,12,13}` target stopped `Budget` with `exhausted=false` after 120.002 seconds, 137,519 decisions, 67,842 contradictions and 12 restarts, reaching phase 2. Its terminal primary-bit census was 24 open, 1 unsigned difference, 1,366 equal and 209 fixed. An exact carry-state checker finds W4, W12, W13, A4, E4, A5 and E9 individually compatible with the required modular differences. This does not establish a pair. The prior seed-1 StepOrder run without explicit A4/E4 conditions also reached `Budget`; different search paths prevent a speed or feasibility conclusion from the decision counts.

The first-round conditions are necessary by SHA-256's round equations. The separately frozen [root comparison](GC14_ROOT_COMPARE_REPORT.md) found zero changed primary bit masks after adding them, so they did not narrow the root before branching. That does not rule out later cross-bit pruning.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_early_mod/stdout.jsonl` | `90e20517c2623ba36c41990ea3554a01bee2d3fd8da7d5afc2e0db8d5e36fa76` |
| `runs/gc14_early_mod/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_early_mod/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_early_mod/mod_compat.json` | `e930caae928899e0bcadfa67cce4c5e885aee9b59e5667d5d13a62c65c56b7ab` |
