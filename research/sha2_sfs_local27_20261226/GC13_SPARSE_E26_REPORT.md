# Sparse E-register 26-step subpath root result

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_SPARSE_E26_PROTOCOL.md), [manifest](GC13_SPARSE_E26_MANIFEST.json), source, seed and binary were committed before execution. The 9-step positive control returned a direct and IR-verified pair in 0.372 seconds.

The restricted delta-one `{3,11,12}` root with E4=E5=E6 equal and `dE7=2` contradicted during propagation at `CH_11` bit 1 (`bitwise constraint unsatisfiable`). Its last primary-bit census was `[201,7,1259,37]`; no target search was run under the frozen protocol. This refutes the chosen sparse E subpath only. It does not refute the broader 26-step route, which stopped at a time budget without a pair. The verified lab count remains 25 steps.

The next diagnostic is a frozen leave-one-condition-out root panel on the four added E conditions. It can identify a smaller inconsistent subset before another search path is chosen.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_sparse_e26/stdout.jsonl` | `42c1498fa704944e26c2daa3cc135a330e5393681e0f2ce75a02a534f8d2a51b` |
| `runs/gc13_sparse_e26/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_sparse_e26/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
