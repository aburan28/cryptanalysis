# Full constrained-word root literal probes

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_PROBE_FULL_PROTOCOL.md), [manifest](GC14_PROBE_FULL_MANIFEST.json), source and binary were committed before execution. The 9-step positive control returned a direct and IR-verified pair. The delta-one and delta-two root censuses reproduced `[300,6,1262,32]` and `[292,6,1270,32]`.

All 760 allowed singleton pair values in W4, W12, W13, A4, A5, E4 and E9 at the delta-one root survived full propagation. All 748 at the delta-two root also survived. Both panels completed in 1.40 seconds each. Thus this exact root-level singleton diagnostic supplies no pruning for either tested template. It does not establish a jointly feasible 14-step characteristic or a pair. The verified SHA-256 semi-free-start count remains 25 steps.

Next checkpoint: strengthen constraints after phase-1 signing or encode joint register/carry relationships, where the delta-one trace encountered an E7 modular-sum contradiction in phase 3. Do not repeat root-level singleton probes unchanged. A candidate must still undergo independent 27-step feed-forward collision and 28-step divergence checks.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_probe_full/stdout.jsonl` | `21aed2345026b6635de41dec6a7885c1b3d709ecc7a231c9620ab4021ed2ac54` |
| `runs/gc14_probe_full/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_probe_full/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
