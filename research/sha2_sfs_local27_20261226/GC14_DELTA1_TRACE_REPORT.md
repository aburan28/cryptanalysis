# Delta-one phase-3 trace replay

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_DELTA1_TRACE_PROTOCOL.md), [manifest](GC14_DELTA1_TRACE_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found.

The 9-step control returned a directly and IR-verified `Pair` in 0.389 seconds. The target returned `Budget` with `exhausted=false` at 150.000 seconds after 381,719 decisions, 190,603 contradictions and 16 restarts. It entered phase 3 once at decision 78,530, restart 11, with a primary-bit census of 0 open, 0 unsigned difference, 1,413 equal and 187 fixed, and 381 in-memory two-bit edges. The phase-3 render is retained exactly as `runs/gc14_delta1_trace/phase3_start.txt`. The next two decisions led to a phase-cross restart after `E7` bit 25 reported `modular sum unsatisfiable`. This refutes the in-memory branch explored there; it does not refute all delta-one paths.

The rendered characteristic retains primary-bit conditions and exact modular differences, but parsing it drops auxiliary-word conditions and the 381 two-bit edges. A continuation from the rendered form therefore tests a weaker branch and needs its own frozen protocol. The replay is not an independent replicate of the earlier seed-1 search.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_delta1_trace/stdout.jsonl` | `a87f4a7d45f99b162109ba20d79e41062b261b00eb563c5e943edb2cddf271c1` |
| `runs/gc14_delta1_trace/stderr.log` | `aee103a664149290555764b057757c6022c1177ee15334561df53c54000c65aa` |
| `runs/gc14_delta1_trace/stderr.log.gz` (retained complete log) | `9bb1a0f4b590edff796394c82a2a96f5be0f2b9aef9a83b04a8f4118ffa83f94` |
| `runs/gc14_delta1_trace/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_delta1_trace/phase3_start.txt` | `46a320f7b21937ba06f9801d17ae37eec2a20d0cebb132ba20ba4e5e0028e88d` |
