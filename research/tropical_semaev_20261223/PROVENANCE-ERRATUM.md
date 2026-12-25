# Provenance erratum: source fields and replay execution

Date: 2026-12-24; r4/r5 supplement added 2026-12-25. This supplements `REPORT.md` and the closed benchmark records. The immutable records are not edited.

The record-initialization `commit` fields name the protocol or previous implementation commit and carry `commit_dirty=true`. They are not the actual evaluator source heads. Launch-checkpoint metadata and patch contents establish the following provenance; the review independently confirmed that the checkpoint patches touch only `.resume/RESUME.md`.

| Run | Raw SHA-256 | Record `commit` field | Actual evaluator source | Launch checkpoint | Active-run checkpoint |
|---|---|---|---|---|---|
| r1 | `d469aa858e8d3b767d6621c65310fcd2984996f1fadbcaf3544fe6cd0b27c799` | `ba3cb8f6fcb5dbb7283fd54b3f3465b45d32925d` | `9524ac6db0` | `snapshots/20261223T063407Z-9524ac6db016/` | `snapshots/20261223T063941Z-9524ac6db016/` |
| r2 | `2882802d12c80d1bcf90389ac926792396a8568d68c240efd6953f288a51cf32` | `9524ac6db0` | `c1870689bc` | `snapshots/20261223T065922Z-c1870689bc74/` | `snapshots/20261223T070444Z-c1870689bc74/` |
| r3 | `8c7bedac8be032a66cc6876e2ac1fa0428742f81cd0f7cde6d3d6c5cfb359d71` | `5cca7172f2` | `5cca7172f2` | `snapshots/20261224T212657Z-5cca7172f2cc/` | `snapshots/20261224T213242Z-5cca7172f2cc/` |
| r4 | `8c7bedac8be032a66cc6876e2ac1fa0428742f81cd0f7cde6d3d6c5cfb359d71` | `5cca7172f2` | `5cca7172f2` | `snapshots/20261224T213507Z-5cca7172f2cc/` | `snapshots/20261224T213507Z-5cca7172f2cc/` |
| r5 | `8c7bedac8be032a66cc6876e2ac1fa0428742f81cd0f7cde6d3d6c5cfb359d71` | `d45a71623e` | `d45a71623e` | `snapshots/20261225T134052Z-d45a71623e2f/` | same as launch; foreground process |

**R4 execution erratum:** its immutable record reports 0.758 seconds and its bytes equal r3. That evidence does not establish a full independent process, so r4 and `replay-summary-r4.json` are retained as historical objects but withdrawn from all replay support. No r4 record or raw bytes are changed. R5 replaces it under A3: record `20261225T1340Z-tropical-semaev-r5` reports 191.698 seconds, exit zero, absent-output and absent-target guards, clean-target compilation in `suite/target-r5-full-replay`, and a new full evaluator process. `replay-summary-r5.json` compares r3/r5 with zero mismatches. The identical hash is a determinism check, not the execution evidence. R5 raw object, Rust analysis, and replay are in merged artifacts PR #27, merge `41c8548bf6b35110058fba39bcae716897f0789baeb0f0f34c1c5ebda1ae9848`. [pcc:unverified]

The r3/r4 dirty flags cover resume/record/report bookkeeping; their evaluator source is the named commit and r4 is byte-identical to r3. Their raw object, Rust analyses, replay, hardware manifest, and r2 figure are in merged artifacts PR #26, merge `4d327e337029ef5f4192690ff8fbfdf04e01c81fb35da54c40ab8c611b7076a9`.

The r1/r2 raw objects and their analyses are content-addressed in merged `isogeny-labs/artifacts` PR #20, merge commit `82fe560abdc8c6e8fc5386cf8c74a98743360a297d1bd601a25757473f56f037`. The record fields remain unchanged. R3/r4 are initialized only after their implementation commit, avoiding this initialization/source ambiguity. [pcc:unverified]
