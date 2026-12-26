# Second carry-aware 14-step probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_MOD_SEED2_PROTOCOL.md), [manifest](GC14_MOD_SEED2_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step positive control returned a directly and IR-verified `Pair` in 1.842 seconds. The 14-step `{4,12,13}` target stopped at its 300-second wall budget after 554,496 decisions, 276,124 contradictions and 16 restarts, in phase 2. It returned no pair and `exhausted=false`. The terminal primary-bit census is 117 open, 1 unsigned difference, 1,356 equal and 126 fixed. The exact carry-state checker finds W4, W12, W13, A5 and E9 modular differences compatible with this branch. Compatibility does not establish a SHA-256 pair. Compared with seed 1, this branch has many more open bits despite more decisions, so a longer continuation of it is poorly motivated. The full template remains unresolved.

The next discriminating work is to improve propagation of signed modular differences through SHA-256 additions or to transfer a constrained characteristic to an exact bit-vector solver. Any resulting pair still needs independent 27-step collision and 28-step divergence checks.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_mod_seed2/stdout.jsonl` | `f72fad626fd62c74833d9ff65f1517863a6a48479ea7275dcf5aab81ba52b48f` |
| `runs/gc14_mod_seed2/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_mod_seed2/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_mod_seed2/mod_compat.json` | `d0b9918b0d2c405651e974651802b9b948facead195eecdf386046261af9afff` |
| `runs/gc14_mod_seed2/resume_start.txt` | `09898b5a7567ce5f626f5eecfcba6c5b274bcebef16f74fa017b34bec776b792` |
