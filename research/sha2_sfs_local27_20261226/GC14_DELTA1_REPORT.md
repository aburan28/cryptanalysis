# Selected delta-one 14-step local-path probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_DELTA1_PROTOCOL.md), [manifest](GC14_DELTA1_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step positive control returned a direct and IR-verified `Pair` in 0.527 seconds. The `{4,12,13}` target with `delta=1`, `dW12=-0x02004000` and `dW13=-1` stopped `Budget` with `exhausted=false` at 120.000 seconds after 300,755 decisions, 150,138 contradictions and 15 restarts. It reached phase 3 for one decision, after 40,524 phase-1 and 110,093 phase-2 decisions. Its terminal primary-bit census was 81 open, 1 unsigned difference, 1,419 equal and 99 fixed. An exact carry-state checker confirms W4, W12, W13, A4, A5, E4 and E9 remain individually compatible with their required modular differences. This does not establish a jointly feasible characteristic or a pair.

Reaching phase 3 suggests inspecting that particular signed characteristic, but it is not evidence of a collision or a success probability. A separately frozen trace replay can retain the phase-3 transition for focused refutation or continuation.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_delta1/stdout.jsonl` | `5829401903ea2ea6b245d44245893bd71ac02bf67c43b777cfd4d00666dc9809` |
| `runs/gc14_delta1/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_delta1/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_delta1/mod_compat.json` | `e930caae928899e0bcadfa67cce4c5e885aee9b59e5667d5d13a62c65c56b7ab` |
