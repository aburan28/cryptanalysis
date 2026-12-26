# Frozen carry-aware branch continuation

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_RESUME_PROTOCOL.md), [manifest](GC14_RESUME_MANIFEST.json), driver and exact input characteristic were committed before execution. No 14-step local pair or new SHA-256 SFS record was found.

The 9-step positive control returned a directly and IR-verified pair in 0.375 seconds. The parsed 14-step branch returned `Contradiction` with `exhausted=true` after 12 decisions, 7 contradictions and 0.015 seconds. Its starting primary-bit census was 13 open, 0 unsigned difference, 1,373 equal and 214 fixed. Parsing drops auxiliary-word conditions and two-bit edges from the earlier in-memory search, so the resumed input is weaker; exhausting it refutes this particular retained primary-bit branch under the exact modular differences. It does not refute the unrestricted `{4,12,13}` template, whose earlier run stopped on a wall budget.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_resume/stdout.jsonl` | `2512538c982430ce6d1828a116ea9f37f3a6e08055531910c1620056e3f6a32e` |
| `runs/gc14_resume/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_resume/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
