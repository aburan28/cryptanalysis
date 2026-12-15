# Resume: cryptanalysis @ research/prime-presentation-sweep-20261214

## Goal
Decide whether the prime-field F4 "wall" (solving degree, Macaulay width, msolve
cost) of an m-summand summation-polynomial decomposition system is a function of
the factor-base *size* |V| and arity m only, or whether it also depends on the
*presentation* used to express membership `x in V` and on the algebraic
structure of the set V. This is Conductor task T-736, PR #2827 (brief
`briefs/LEAD_F_PRESENTATION.md`).

## State (final, 2026-12-15T18:05Z)

- **Complete.** Decision word **OPEN LEAD** (`REPORT.md`): the brief's P3
  (RANDOM within ±10 % of TOWER and FLAT in `D` and columns on every cell)
  fails in 13 of 24 cells on the reproducible first-Gröbner-basis width (16 of
  24 on the receipt width); every failure at m = 2 is the Kummer tower (the
  squaring chain on `mu_N`, closing equation `y^2 - 1`) standing apart from
  RANDOM/FLAT/KERNEL, which agree with each other; the brief's lead falsifier
  (≥1 degree or ≥25 % columns below RANDOM at three consecutive sizes) does
  not fire. Under the frozen protocol H0's falsifier fires at (m = 2, N = 16)
  and H1's does not. Every number `[pcc:unverified]`; no `PCC-*` id minted.
- Frozen sweep of 288 cells run 2026-12-14T16:22Z-17:34Z (272 ok, 8 censored by
  wall-clock contention on the shared host, 8 `not_constructed`); pilot run kept
  as the replay receipt (135/135 identical D, width, cols); censor-audit re-run
  of the 8 censored cells in `rerun/` (same D 8/8, same first-basis cols 5/5).
- Rust port of the analysis: `presentation-wall report` (68 tests, clippy clean
  under `-D warnings`); `analyze.py` deleted; nothing Python is committed.
- Lean: `lean/PresentationWall.lean` kernel-checked on core Lean 4 v4.35.0
  (`lake build` + `lean`), 24 theorems, 0 `sorry`, axioms
  `propext, Classical.choice, Quot.sound`; receipt `lean/lean-receipt.json`.
- Figure `REPORT.svg` (first-Gröbner-basis width and D against |V| per arm).
- Artifacts store: study `20261214-prime-field-presentation-wall`
  (`cells.jsonl`, `cells-pilot.jsonl`, three msolve logs over 64 KiB), store
  PRs #4 and #6 (merged). Everything else is under the size gate and in Git.

## Instrument finding worth reusing
msolve 0.9.4 restarts F4 several times per run for its rational parametrisation
(up to 11 Gröbner computations in one cell), with the same solving degree and
different matrices; a 300 s cap cuts that sequence short, so a "max columns
over the whole run" is not reproducible for large cells. The FIRST computation
is reproducible at fixed input; `report --logs` reads it from the retained logs.

## Next steps
None for this task: the PR is marked ready with auto-merge; track it to merge,
then `conductor task done T-736`. The open lead's next test is written in
`REPORT.md` §8 (|V| = 16, 32, 64 at m = 2, plus a two-term non-binomial closing
equation to separate shape from `mu_N`'s algebra).

## Stop and success conditions
As frozen in `PROTOCOL.md` §9; met: every cell's solving degree and width are
recorded, censored cells kept, the decisive contrast `random-qrs` vs
`kummer-qrs` is clean and replayable.
