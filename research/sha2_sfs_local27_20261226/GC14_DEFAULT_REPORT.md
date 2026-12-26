# Alternate-order carry-aware 14-step probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_DEFAULT_PROTOCOL.md), [manifest](GC14_DEFAULT_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step control returned a direct and IR-verified `Pair` in 0.621 seconds. The `{4,12,13}` target stopped `Budget` with `exhausted=false` at 120.007 seconds after 88,951 decisions, 43,603 contradictions and 11 restarts, in phase 2. Its terminal primary-bit census is 16 open, 1 unsigned difference, 1,367 equal and 216 fixed. The exact carry-state checker finds W4, W12, W13, A5 and E9 modular differences compatible. This does not establish an SHA-256 pair. The lower decision count than the seed-1 StepOrder run is not a quality or speed comparison because the two heuristics explore different branches and propagation costs vary.

The terminal rendered characteristic is retained for a separate branch continuation. Parsing drops auxiliary-word conditions and two-bit edges; the parsed branch is weaker than the in-memory search state. Exhaustion of that branch would refute only its retained primary-bit conditions, not the full template.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_default/stdout.jsonl` | `28d1cb93010a672bbde4e1210263fddac2dd9de95e0a813fdd06c28cea625ec4` |
| `runs/gc14_default/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_default/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_default/mod_compat.json` | `d0b9918b0d2c405651e974651802b9b948facead195eecdf386046261af9afff` |
| `runs/gc14_default/resume_start.txt` | `cdf5b04a7f8cab7731a44837f80d29527c3827da9e91f38738ba8d02f9a975b9` |
