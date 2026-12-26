# Exact bit-vector screen after shared-prefix removal

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_Z3_SUFFIX_PROTOCOL.md), [manifest](GC14_Z3_SUFFIX_MANIFEST.json), source and solver hashes were committed locally before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The independent Python SHA-256 passed published full-hash vectors. The retained 9-step pair passed direct and bit-vector encoding checks. Concrete checks also confirmed the 4-round suffix trace and inverse zero-message prefix. These are fixed-witness encoding tests, not a solver-search calibration.

The reduced 10-round `{4,12,13}` Z3 screen returned `unknown`, reason `timeout`, after 123.762 seconds against its 120,000 ms internal limit. Peak reported RSS was 654,568 KiB. The higher RSS and timeout compared with the unreduced screen do not establish that the reduction is worse: Z3 may choose a different search path and memory use depends on its internal simplification. Neither screen yielded a model or an infeasibility verdict. A further wall-budget increase has no observed convergence basis; a materially different constraint or search strategy is needed.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_z3_suffix/stdout.jsonl` | `603f1e016eb7e3dea056c4a21b7af71e7df68d79d25b7a7426fd06ca3fbf2d25` |
| `runs/gc14_z3_suffix/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_z3_suffix/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
