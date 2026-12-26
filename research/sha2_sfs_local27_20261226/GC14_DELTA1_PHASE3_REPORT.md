# Parsed delta-one phase-3 continuation

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_DELTA1_PHASE3_PROTOCOL.md), [manifest](GC14_DELTA1_PHASE3_MANIFEST.json), driver, binary and exact input characteristic were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found.

The 9-step control returned a direct and IR-verified `Pair` in 0.423 seconds. The parsed 14-step branch returned `Contradiction` with `exhausted=true` after 36 decisions, 19 contradictions and 0.050 seconds, all decisions in phase 3. Its starting primary-bit census was 0 open, 0 unsigned difference, 1,413 equal and 187 fixed. Parsing dropped auxiliary conditions and the 381 two-bit edges from the trace; exhausting this weaker parsed branch refutes this particular retained signed characteristic under the six exact modular differences. It does not refute the unrestricted `delta=1` `{4,12,13}` template.

The first phase-3 branch in the delta-one search was therefore not a hidden local pair. A future search needs a different signed characteristic or stronger joint register/carry propagation before phase 3, rather than continuing this branch.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_delta1_phase3/stdout.jsonl` | `9cc5eb0fc66ebdc943fd47f997395a4ad9587e4c4db42c2f8201a8eff33fb4d7` |
| `runs/gc14_delta1_phase3/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_delta1_phase3/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
