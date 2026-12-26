# Second schedule-corrected delta root panel

Status: exploratory, `[pcc:unverified]`. The [protocol](DELTA_PANEL2_PROTOCOL.md), [manifest](DELTA_PANEL2_MANIFEST.json), source and binary were committed before execution. This deterministic screen found no SHA-256 semi-free-start pair.

The old fixed-point and `delta=1` controls reproduced primary-bit censuses `[314,6,1248,32]` and `[300,6,1262,32]`. Direct schedule expansion for all ten deltas confirmed W14..W26 equality and W27 difference on the zero base block. All eight new roots propagated without contradiction. Their open-primary-bit counts were: `delta=2`: 292; `3`: 300; `5`: 300; `7`: 300; `15`: 314; `0x00010001`: 305; `0x01010101`: 313; `0x55555555`: 314. Each had six unsigned-difference bits at root.

Under the frozen cutoff and tie rule, `delta=2` is selected as the sole follow-up. It has `sigma0(2)=0x04008000`, `d12=-0x04008000` and `d13=-2`. A lower open-bit count is a pruning observation, not evidence of a feasible local pair or a success-rate estimate.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/delta_panel2/stdout.jsonl` | `2eafc661a1a0744ad0f5949219e5126784f7b5546faaa6178ddde425b4d99480` |
| `runs/delta_panel2/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/delta_panel2/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
