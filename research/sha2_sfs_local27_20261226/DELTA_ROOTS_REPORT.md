# Alternative-delta root screen

Status: exploratory, `[pcc:unverified]`. The [protocol](DELTA_ROOTS_PROTOCOL.md), [manifest](DELTA_ROOTS_MANIFEST.json), source and binary were committed before execution. This screen found no SHA-256 semi-free-start pair.

The old `delta=0x27f42515` control reproduced the pinned root census `[314 open, 6 unsigned difference, 1248 equal, 32 fixed]` and `sigma0(delta)=delta`. For `delta=1`, exact schedule corrections were `d12=-0x02004000` and `d13=-1`; the root propagated with census `[300,6,1262,32]`. For `delta=0x80000000`, the carry-aware propagator reported a root contradiction at A5 bit 6 under the exact template. This is an implementation-level contradiction, not a separate UNSAT certificate. Direct schedule expansion of a zero base block confirmed W14..W26 equality and W27 difference for all three deltas.

Under the frozen selection rule, `delta=1` is the one non-contradictory alternative and is selected for a separate bounded local-path search. The root census is a pruning observation, not a probability of finding a pair. The selection deliberately changes the message correction at W12 and does not compare equal-delta paths.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/delta_roots/stdout.jsonl` | `cd447e8741812086d42d34f676375ee35df694e48ce2baeede7cf68649327139` |
| `runs/delta_roots/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/delta_roots/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
