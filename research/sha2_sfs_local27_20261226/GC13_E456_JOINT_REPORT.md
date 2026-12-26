# Joint forced-sign propagation at the E4–E6-equal root

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_E456_JOINT_PROTOCOL.md), [manifest](GC13_E456_JOINT_MANIFEST.json), source, input and binary were committed before execution. All four predefined subsets propagated: neither sign, E3 bit-0 `n` only, E8 bit-0 `n` only, and both `n` signs. The joint census was `[200,6,1256,42]`.

Thus the two signs individually forced by failed-literal probes do not yield an immediate joint contradiction. The prior exhaustive six-decision carry-aware search still refutes this fixed E4–E6-equal subpath. Further single-condition root probing is unlikely to replace its short exhaustive continuation. No result here applies to the unrestricted 26-step route, and the verified lab count remains 25 steps.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_e456_joint/stdout.jsonl` | `aa83719587ab402793e7042a724374c24f3982541238f0575fddf762967c6d16` |
| `runs/gc13_e456_joint/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_e456_joint/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
