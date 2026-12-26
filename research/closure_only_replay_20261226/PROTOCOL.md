# Closed-relation-only independent replay: protocol v1

Date: 2026-12-26. Branch: `research/closure-only-replay-20261226`, stacked on PR #3590.
Public synthetic prime-field curves only; `docs/ACTIVE.md` untouched. All results are
`[pcc:unverified]`.

## Question

The corrected panel shows independent replay is 37.8–40.7% of charged work by arm. Can a fresh
evaluator replay only every closed rank-bearing relation and the target, while the producer still
checks every partial candidate before graph insertion, reduce total work without changing recovery
or rank semantics?

Unclosed partials are candidates, not emitted rank-bearing relations. They receive no echelon credit.
Every relation inserted for rank and the final target must still pass fresh independent EC replay
before a cell is admitted. This is an engineering comparison, not an asymptotic or sub-rho claim.

## Frozen arms

- **D0/P8:** corrected full-replay baselines from PR #3590. Rebuild base/pool and independently
  replay every closed relation, every partial candidate and extra term, and the target.
- **D0C/P8C:** identical D0/P8 producer streams and documents. Rebuild base/pool and independently
  replay every closed relation and the target with exact counted F_p work; do not independently
  replay unclosed partial candidates.

The producer always calls `verify_partial_relation` before graph insertion. Any graph/cycle error
that creates a false closed relation must fail the fresh closed-relation replay. Skipping a partial
candidate in the second pass must not change producer work, rank, graph, relation bytes, recovery,
or target correctness.

## Required identities and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, B=ceil(r^(1/3)), L=ceil(B^1.10),
inversion weight 16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots.
Every cell needs two clean invocations, raw mathematical stdout/replay equality, rank B+1, correct
coordinate-only target, and total complete work <=100,000,000. CPU cap 120 seconds and memory cap
2 GiB per process. The evaluator alone holds the planted scalar.

D0/P8 must exactly reproduce the corrected full-replay `producer_work`, `independent_replay_work`,
and total from analysis SHA-256
`54d0dcd76c7ad2763875872f63abb69c0ceb41245c4135a3ec2a9fc95a8c8f31`.
Closure arms must have byte-identical replay documents and componentwise identical producer work
to their full counterpart. Their independent replay must cover every closed relation and target,
with zero failures and nonzero exact work. Full arms additionally require every partial/extra replay.
Closure admission deliberately does not require second-pass partial replay; this is the sole changed
admission rule and receives independent review before the full ladder.

Require `work=producer_work+independent_replay_work` with checked addition, full/closure replay-mode
labels, and explicit counts of closed relations replayed and unclosed candidates not replayed.
A closure cell that checks only setup or only the target is invalid.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0C/D0 and P8C/P8 on
identical admitted cells. Report per-cell producer/full-replay/closure-replay/total work, saved work,
paired medians, ranges, win/loss counts, exact two-sided sign tests, and matched aggregate ratios.
Also report admission/cap changes without dropping full-baseline censored rows. Fits are secondary,
finite toy summaries. Any correctness/producer/replay-document mismatch suppresses all comparisons.

A median and matched aggregate below one, with complete closed-relation/target verification and
exact producer parity, is a toy-scope engineering reduction. Anything else is a null/negative result.
No asymptotic, wall-time, or sub-rho claim is preregistered.

Archive smoke, all raw logs/rows/replay documents/manifests, the timed-out or failed attempts, and
analysis under `gs://clyde-frog/artifacts/closure-only-replay-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent semantic, implementation, and measurement review.
Package the result in `isogeny-labs/artifacts` with a scoped verifier.

## Sources checked

- Corrected replay-accounting study at `6d77baefd4`, independent full-panel audit, and analysis
  `54d0dcd76c7ad2763875872f63abb69c0ceb41245c4135a3ec2a9fc95a8c8f31`.
- `verify_partial_relation` producer gate and `BaseCollector::push` closed-relation rank path.
- Atlas `LEAD-ICP-residual-partial-relations` reviewed directly for the collision/birthday floor.
  The atlas CLI lacked its `orchestration` package and research-KB had no executable; these failures
  are not evidence of prior-art absence. No novelty claim is made for avoiding duplicate verification.

## Pre-ladder gate

Implement full and closure replay modes with mutation controls, exact counter identities, and a
12-bit four-arm smoke. Independently review the semantic claim that closed-relation replay is
sufficient for every rank-bearing emitted relation. Do not launch the full panel until that review
clears the mode-specific admission rule and exact full-baseline reproduction.
