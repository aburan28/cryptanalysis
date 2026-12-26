# E4–E5-equal 13-step search and 26-step candidate

Status: candidate found and independently checked; PCC claim `PCC-20261226-d1126c` remains `[pcc:unverified]`. The [protocol](GC13_E45_EQUAL_PROTOCOL.md), [manifest](GC13_E45_EQUAL_MANIFEST.json), source, seed and binary were committed before execution. The 9-step control returned a direct and IR-verified pair. The restricted `{3,11,12}` delta-one root reproduced census `[236,6,1229,33]`.

The target returned a 13-step `Pair` in 2.494 seconds after 3,778 decisions, 1,688 contradictions and four restarts. Its raw record reports a shared chaining value, a direct and IR-verified 13-step collision, and satisfaction of the start and final characteristics. This alone was not the acceptance criterion. The actual pair was then checked at 26 and 27 steps as recorded in [VERIFY26_REPORT.md](VERIFY26_REPORT.md): both independent evaluators find a collision at 26 and divergence at 27, and the pinned regression test passes. This improves the lab's locally checked count from 25 to 26 steps. It does not exceed the published SHA-256 SFS frontier. `[pcc:unverified]`

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_e45_equal/stdout.jsonl` | `b0d8a089dafef4021d200c3fc0e03bdb2b39a1866c1416bdc22a59ca72fe2609` |
| `runs/gc13_e45_equal/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_e45_equal/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
