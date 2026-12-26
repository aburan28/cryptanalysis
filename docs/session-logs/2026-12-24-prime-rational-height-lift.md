# 2026-12-24 prime rational-height lift session

Conductor T-664; branch `codex/prime-rational-height-lift-20261224`; PR #3440. First ACTIVE commit `31d7acf78f`; frozen protocol `88db6d3e13`; development source and result committed `7c090b7df6` before final inspection. [pcc:unverified]

Mechanism: primitive rational-point enumeration with growing denominator, then coordinate-only lift screen and explicit six-subset witness. The micro-benchmark preceded rho/solver plumbing. Development useful probabilities were `12/4278`, `15/8758`, `15/10072`; final bases B=0/11 and 1/13 gave no relation. Both cold rho controls solved all 64 final targets. Full counts, scope and negative terms are in the research report. Independent audit checked 23,108 development rows and 128 recovered logs. GCS object digests and download checks are in `ARTIFACTS.md`. [pcc:unverified]

The original O(r^(1/3+o(1))) goal remains open. This fixed-family routine is obstructed by Ω(r^(3/4)) cold enumeration and r^(7/6-o(1)) optimistic trial demand. No production targets were used. [pcc:unverified]
