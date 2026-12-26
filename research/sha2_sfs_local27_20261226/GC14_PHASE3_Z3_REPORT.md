# Exact bit-vector screen of retained phase-3 branch

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_PHASE3_Z3_PROTOCOL.md), [manifest](GC14_PHASE3_Z3_MANIFEST.json), source and inputs were committed before execution. The independent Python SHA-256 control verified a previously direct/IR-verified 9-step pair; Z3 was version 4.15.4.

The 14-step signed branch check returned `unknown` after its 30.001-second Z3 timeout (`reason_unknown=canceled`, peak RSS 302,748 KiB). It produced no model and no unsatisfiable core. The earlier generalized-condition search exhausted this parsed branch in 36 decisions, and singleton probes refuted both values of 35 of its equal bits. The bit-vector timeout does not weaken or strengthen that branch-specific refutation. It shows that this exact word-tracked encoding did not recover it within the fixed budget.

The next search improvement should use the carry-aware engine directly. A capped failed-literal check at a signed phase transition is testable, but it needs a paired cost comparison because exhaustive probing of this branch took 3.425 seconds versus 0.050 seconds for its ordinary continuation. No new local pair was found; the verified SHA-256 semi-free-start count remains 25 steps.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_phase3_z3/stdout.jsonl` | `5c3421d35e2e152d6e27a186d6b1be222febce9dd696e76012225b9ab35ff847` |
| `runs/gc14_phase3_z3/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_phase3_z3/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
