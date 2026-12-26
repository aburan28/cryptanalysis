# Root propagation comparison

Status: diagnostic, `[pcc:unverified]`. The [protocol](GC14_ROOT_COMPARE_PROTOCOL.md), [manifest](GC14_ROOT_COMPARE_MANIFEST.json), source and binary were committed before execution. This comparison does not produce a SHA-256 semi-free-start pair or a feasibility verdict.

Both 14-step `{4,12,13}` roots propagated without contradiction. The base root and the root additionally imposing `dA4=dE4=delta` had identical primary-bit censuses `[314 open, 6 unsigned difference, 1248 equal, 32 fixed]` and **zero changed A, E or W bit masks**, including zero at A4 and E4. The strengthened root required 147 constraint revisions versus 143 for the base. Thus the added necessary modular constraints did not narrow any primary generalized-condition bit before branching. The retained cross-bit modular relations could still affect later branches; this diagnostic does not prove they are operationally redundant throughout search.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_root_compare/stdout.jsonl` | `f899a538c771701e49ce62aedf5530cda080d97cc5965da6ef3f3b62857d159b` |
| `runs/gc14_root_compare/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_root_compare/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
