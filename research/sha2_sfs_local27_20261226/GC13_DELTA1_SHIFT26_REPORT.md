# Schedule-corrected delta-one 13-step probe for 26-step SFS

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_DELTA1_SHIFT26_PROTOCOL.md), [manifest](GC13_DELTA1_SHIFT26_MANIFEST.json), source, seed and binary were committed before execution. An independent zero-base schedule expansion confirmed `dW11=-0x02004000`, `dW12=-1`, equal W13..W25 and unequal W26. This is a necessary schedule property for the proposed extension, not a collision.

The 9-step positive control returned a direct and IR-verified `Pair` in 0.366 seconds. The `{3,11,12}` target with `delta=1` stopped `Budget` with `exhausted=false` at 120.000 seconds after 353,516 decisions, 176,537 contradictions and 15 restarts. It reached phase 2, with 17,229 phase-1 and 159,750 phase-2 decisions, and made no phase-3 decision. The terminal primary-bit census was 169 open, 5 unsigned difference, 1,266 equal and 64 fixed. No 13-step local pair was found, so there was no 26-step candidate to verify. The verified lab count remains 25 steps.

The 26-step path remains open. This run and the prior fixed-point-delta shifted run both ended at time budgets. Their distinct deltas do not establish a success-rate comparison. The next method needs stronger phase-1/2 register constraints or an exact solver that retains useful branch refutations; another root-census selection would not be supported by the earlier panels.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_delta1_shift26/schedule_check.json` | `4d96bf5b49e92054a2716a0758b97295a95dfe3b44a67c9d7595c521c0017c50` |
| `runs/gc13_delta1_shift26/stdout.jsonl` | `8100e3506fc2864380273b3b1e288ec40abbcf6bd447baa2f9ad7ff8ebc93640` |
| `runs/gc13_delta1_shift26/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_delta1_shift26/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
