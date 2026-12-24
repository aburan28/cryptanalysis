# Provenance erratum: r1/r2 source fields

Date: 2026-12-24. This supplements `REPORT.md` and the closed benchmark records. The immutable records are not edited.

The record-initialization `commit` fields name the protocol or previous implementation commit and carry `commit_dirty=true`. They are not the actual evaluator source heads. Launch-checkpoint metadata and patch contents establish the following provenance; the review independently confirmed that the checkpoint patches touch only `.resume/RESUME.md`.

| Run | Raw SHA-256 | Record `commit` field | Actual evaluator source | Launch checkpoint | Active-run checkpoint |
|---|---|---|---|---|---|
| r1 | `d469aa858e8d3b767d6621c65310fcd2984996f1fadbcaf3544fe6cd0b27c799` | `ba3cb8f6fcb5dbb7283fd54b3f3465b45d32925d` | `9524ac6db0` | `snapshots/20261223T063407Z-9524ac6db016/` | `snapshots/20261223T063941Z-9524ac6db016/` |
| r2 | `2882802d12c80d1bcf90389ac926792396a8568d68c240efd6953f288a51cf32` | `9524ac6db0` | `c1870689bc` | `snapshots/20261223T065922Z-c1870689bc74/` | `snapshots/20261223T070444Z-c1870689bc74/` |

Both raw objects and their analyses are content-addressed in merged `isogeny-labs/artifacts` PR #20, merge commit `82fe560abdc8c6e8fc5386cf8c74a98743360a297d1bd601a25757473f56f037`. The record fields remain unchanged. R3/r4 are initialized only after their implementation commit, avoiding this initialization/source ambiguity. [pcc:unverified]
