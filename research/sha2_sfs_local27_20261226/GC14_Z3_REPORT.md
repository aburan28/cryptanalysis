# Exact bit-vector local-path screen

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_Z3_PROTOCOL.md), [manifest](GC14_Z3_MANIFEST.json), source, solver and inputs were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The Python SHA-256 implementation passed published full-hash vectors. A retained verified 9-step pair then produced matching compression values through both the Python and Z3 round encodings. This fixed-witness control checks encoding agreement; it does not calibrate Z3's ability to search for a new pair.

The 14-step `{4,12,13}` bit-vector solve returned `unknown`, reason `timeout`, after 120.078 seconds against a 120,000 ms internal limit. Peak reported RSS was 255,784 KiB. There was no model or infeasibility verdict. The next exact-solver screen can remove the four shared prefix rounds using invertibility, as the earlier CNF reduction did; a budget increase alone lacks a convergence signal.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_z3/stdout.jsonl` | `89eee9fb940e120415f40d6ffe67260d16de3dd0021b3596c30e3c7d30e11258` |
| `runs/gc14_z3/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_z3/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
