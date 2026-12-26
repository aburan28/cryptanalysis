# Low-bit root literal probes

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_PROBE_PROTOCOL.md), [manifest](GC14_PROBE_MANIFEST.json), source and binary were committed before execution. The 9-step positive control returned a direct and IR-verified pair. The delta-one and delta-two root censuses reproduced `[300,6,1262,32]` and `[292,6,1270,32]`.

For A5 and E9 bits 0..7, all 60 allowed singleton pair values at the delta-one root and all 56 at the delta-two root survived full propagation. Each complete panel took 0.133 and 0.131 seconds. This does not imply a jointly feasible local characteristic. It shows that this limited form of literal probing did not strengthen the root. The next diagnostic extends the same method to all bits of the seven constrained words; if that also has no refutations, root-level singleton probing is not a promising search accelerator.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_probe/stdout.jsonl` | `1a1d7f59ebc385100dd2a8221d0cf9ee0e80d0a992a5dfc5326a761df181404b` |
| `runs/gc14_probe/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_probe/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
