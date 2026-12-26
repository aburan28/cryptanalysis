# E4–E6-equal 26-step local-path search

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_E456_EQUAL_PROTOCOL.md), [manifest](GC13_E456_EQUAL_MANIFEST.json), source, seed and binary were committed before execution. The 9-step positive control returned a direct and IR-verified pair in 0.339 seconds. The restricted delta-one `{3,11,12}` target root propagated with the expected census `[203,6,1259,36]`.

The target returned `Contradiction` with `exhausted=true` after 6 decisions, 4 contradictions, no restart and 0.0069 seconds, all in phase 2. Thus the carry-aware search exhausted this exact `E4=E5=E6`-equal subpath under `delta=1`, even though ordinary root propagation had not detected the contradiction. This does not refute the unrestricted 26-step route; any pair on that route must leave at least one of these three E words unequal under the fixed delta-one template. The next diagnostic probes both signs of the six unsigned-difference bits at the retained root for a shorter independent local refutation.

No pair was found. The verified lab count remains 25 steps.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_e456_equal/stdout.jsonl` | `6e15259d06be71ee39c7b625443990b7cca5359209e4b5893fa81bfcd4e84be7` |
| `runs/gc13_e456_equal/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_e456_equal/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
