# Alternate-order branch continuation

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_DEFAULT_RESUME_PROTOCOL.md), [manifest](GC14_DEFAULT_RESUME_MANIFEST.json), driver, binary and exact input characteristic were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found.

The 9-step control returned a directly and IR-verified pair in 0.547 seconds. The parsed 14-step branch returned `Contradiction` with `exhausted=true` after 4 decisions, 3 contradictions and 0.012 seconds. Its starting primary-bit census was 16 open, 1 unsigned difference, 1,367 equal and 216 fixed. Parsing discarded auxiliary-word conditions and two-bit edges from the prior search, so this weaker parsed branch's exhaustion refutes the retained primary-bit assignment. It does not refute the unrestricted `{4,12,13}` template.

This is the second budget-terminal branch to exhaust quickly when restarted from its rendered primary-bit conditions. The observation motivates retaining and learning branch refutations during the full search, or handing a characteristic to an exact solver, rather than extending a single budget-terminal branch. It is not a measured probability or a proof about all other branches.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_default_resume/stdout.jsonl` | `fe33b2ad358126297a218aec922c60d4ba4027b8a3e93165509e87167c06d0c9` |
| `runs/gc14_default_resume/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_default_resume/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
