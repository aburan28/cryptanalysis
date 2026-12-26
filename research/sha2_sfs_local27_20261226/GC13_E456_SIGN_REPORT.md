# Sign probes at the exhausted E4–E6-equal root

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_E456_SIGN_PROTOCOL.md), [manifest](GC13_E456_SIGN_MANIFEST.json), source, input and binary were committed before execution. All six root unsigned-difference primary bits were tested in both signs, for 12 propagation calls.

The `u` sign at E3 bit 0 and E8 bit 0 was separately refuted; `n` survived at each. Both signs survived at A3 bit 0, A4 bit 0, W11 bit 14 and W12 bit 0. No single bit had both signs refuted. The root therefore gains two necessary sign assignments from one-literal propagation, but this alone is not a local pair or a proof of the full subpath's contradiction. A follow-up conjunction check of the two surviving `n` assignments can locate a shorter joint refutation. The prior exhaustive six-decision result already refutes the fixed restricted subpath.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_e456_sign/stdout.jsonl` | `954a6e2c8538002fa39f74de2c11c3f7754ba0d79768b9dc080586905bee4c5a` |
| `runs/gc13_e456_sign/stderr.log` | `b77b7ccc0c42d20da29c4d2e7abde34cf0b94b39628ce33db9f20ce485fb4c3d` |
| `runs/gc13_e456_sign/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
