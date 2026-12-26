# Selected delta-two 14-step local-path probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_DELTA2_PROTOCOL.md), [manifest](GC14_DELTA2_MANIFEST.json), source, seed and binary were committed before execution. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step positive control returned a direct and IR-verified `Pair` in 0.363 seconds. The `{4,12,13}` target with `delta=2`, `dW12=-0x04008000` and `dW13=-2` stopped `Budget` with `exhausted=false` at 120.001 seconds after 266,877 decisions, 133,206 contradictions and 14 restarts. It reached phase 2 but never phase 3: the phase-decision counts were 50,229 and 83,442 for phases 1 and 2. Its terminal primary-bit census was 75 open, 2 unsigned difference, 1,430 equal and 93 fixed. An exact carry-state checker confirms W4, W12, W13, A4, A5, E4 and E9 remain individually compatible with their required modular differences. This does not establish joint feasibility or a pair.

The root panel selected delta two because it had eight fewer open primary bits than delta one. That did not yield a deeper phase: the delta-one probe reached phase 3 once, while this probe did not. Root open-bit count is therefore an inadequate predictor of search depth for these two runs. A `Budget` outcome gives no infeasibility claim. The next method should test a stronger joint register/carry model rather than select another delta by this root metric alone.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_delta2/stdout.jsonl` | `671dd0af1e7cb470add82be57b19d57e8c38d0d828f0681eb0cca23e7c9efd86` |
| `runs/gc14_delta2/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_delta2/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_delta2/mod_compat.json` | `e930caae928899e0bcadfa67cce4c5e885aee9b59e5667d5d13a62c65c56b7ab` |
