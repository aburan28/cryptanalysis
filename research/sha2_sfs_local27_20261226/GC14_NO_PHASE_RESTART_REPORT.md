# Carry-aware search without phase-cross restarts

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_NO_PHASE_RESTART_PROTOCOL.md), [manifest](GC14_NO_PHASE_RESTART_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step control returned a direct and IR-verified `Pair` in 0.398 seconds. The 14-step `{4,12,13}` target stopped `Budget` with `exhausted=false` at 120.001 seconds after 106,583 decisions, 52,374 contradictions and 12 ordinary restarts. It reached phase 2. As configured, there were zero phase-cross restarts. Its terminal primary-bit census is 20 open, 1 unsigned difference, 1,368 equal and 211 fixed. The exact carry-state checker confirms that W4, W12, W13, A5 and E9 remain compatible with the specified modular differences. This does not establish a pair or rule out the full template.

This policy test did not clear the search bottleneck within the fixed budget. It backtracks across phase boundaries but does not retain refutations across ordinary restarts. The next discriminating method is an exact bit-vector solve of the constrained 14-step path or a solver with retained nogoods; extending this single run is not justified by a found witness or measurable convergence.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_no_phase_restart/stdout.jsonl` | `e5f2d95b17395c4bd11a8cc467ffff92b23dadcde2e49c277fe461c36f2ad95f` |
| `runs/gc14_no_phase_restart/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_no_phase_restart/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_no_phase_restart/mod_compat.json` | `d0b9918b0d2c405651e974651802b9b948facead195eecdf386046261af9afff` |
