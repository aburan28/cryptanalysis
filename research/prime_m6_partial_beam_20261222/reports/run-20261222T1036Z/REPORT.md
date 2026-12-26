# Run 20261222T1036Z: initial beam comparison, invalid

The first run followed [PROTOCOL.md](../../PROTOCOL.md), [AMENDMENT.md](../../AMENDMENT.md) and public [seed_manifest.json](../../seed_manifest.json) at source commit `26c2c6f089`. It completed four ordinary prime-field toy curves, 32 coordinate-only targets x 128 public blinds each, four arms per source (16,384 sources and 65,536 arm trials), exit 0, `12.377` s wall on `Adams-MacBook-Pro-4.local` (macOS arm64, 14 online CPUs, isolation unstated). The [benchmark record](../../../../benchmarks/records/20261222T1036Z-prime-m6-partial-beam-gate.json) is closed **invalid**. [pcc:unverified]

![Recorded hits per 4,096 sources](hits.svg)

The plotted counts come from [summary.csv](../../summary.csv). All 16 lossless [raw row shards](../../initial_rows_c0_b0.csv.gz) through `initial_rows_c3_b3.csv.gz` preserve successes and failures; reconstructed CSV SHA-256 is `b62a6cf411b053528ba8a29053b0c752c2ad50189b8a94b2c6271c7b4180cc7b`. Source generation, group arithmetic, M/S/A/I, SHA control ranking and every failed trial were executed; first-run source is not a DLP solver. [pcc:unverified]

The comparison is **invalid for a component gain**: the score's fifth-layer distance to an unused base x exposes exact one-point completion, while the SHA arm can prune the same state before testing at depth six. This was recognized after outcomes. The [correction](../../CORRECTION_PROTOCOL.md) was frozen with fresh public seeds and a shared exact pair-completion table before the corrected run. The first numbers are retained only as a failure and reproducibility record; no superiority statement is drawn. No natural log was solved, and no matched rho run exists. [pcc:unverified]

The quantitative graph source is [render_figures.py](../../render_figures.py); [PDF](report.pdf) includes the graph. There is no canonical isogeny graph or scoreboard edge to refresh: `docs/index-calculus-scoreboard.html`, `docs/ic/progress-timeline.json`, `experiments/ic-candidate-catalog/curves.yaml`, and study-local figures were checked for affected conclusions; this invalid component run changes none. [pcc:unverified]
