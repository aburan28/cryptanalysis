# Independent-replay accounting correction: protocol v1

Date: 2026-12-26. Branch: `research/closure-replay-20261226`, stacked on cryptanalysis PR #3580.
Public synthetic prime-field curves only; `docs/ACTIVE.md` untouched. All results are
`[pcc:unverified]`.

## Defect and question

In source `312bc518c5`, `ReplayDocument::verify` constructs a separate `residual_walk::Curve` and
records only its group-operation count. `complete_work` instead snapshots
`collector.public.curve.work`; the independent replay is not included in that total. The earlier
reports therefore overstate their charged-replay boundary. Producer-side partial and relation checks
are charged through the counted curve.

Question: after charging every independent-replay F_p operation exactly, what are the corrected
D0/P4/P8 complete-work outcomes? Preserve the old raw evidence as historical, but do not promote its
`complete_work` as replay-inclusive.

## Frozen correction

- Replay every relation, every partial including all extra coefficients, and the recovered target
  through a fresh `PublicInstance` counted curve and fresh replay document/process.
- Report `producer_work`, `independent_replay_work`, and total `work` separately. Require
  `work = producer_work + independent_replay_work` componentwise and use total `work` for
  `complete_work` and inversion sensitivities.
- Add componentwise checked addition for `OperationCounts`; no group-op-to-Fmul estimate is allowed.
- Keep coordinate-only target ingestion, the planted scalar in evaluator custody, and all producer
  streams/algorithms unchanged.
- Require a regression control proving nonzero independent replay work and exact total identities.
  Existing mutation controls must still reject every changed relation, partial, extra term, and target.

The independent check is a fresh document/CLI evaluator using exact counted arithmetic. This replaces
the old diagnostic residual-walk group-op counter; it does not claim implementation diversity.

## Panel and admission

Use the frozen primed panel unchanged: bits 12/14/16/18/20/22/24/26, seeds 11/23/37,
B=ceil(r^(1/3)), L=ceil(B^1.10), arms D0/P4/P8, inversion weight 16 and sensitivities 0/32.
There are 72 cells and 144 invocation slots. Each cell needs two clean invocations, raw mathematical
stdout/replay equality, rank B+1, correct target, complete independent relation/partial/extra/target
replay, and total complete work <=100,000,000. CPU cap 120 seconds and memory cap 2 GiB per process.

The old `work` is the producer-only counter. Reproduction requires exact equality of old `work` to
new `producer_work`, plus equality of rank, graph, null, yield, recovery, and other producer fields.
Compare all 24 D0 cells and all 24 P4/P8 cells against the archived primed rows, and the original 12
D0 cells against pinned reference SHA-256
`863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914`.
Any producer mismatch suppresses fits and paired ratios.

## Analysis and evidence

Primary endpoint: corrected total charged work to rank B+1 and correct target. Report per-cell
producer/replay/total work, replay share, complete-work fits, P4/D0 and P8/D0 paired medians,
ranges, win/loss counts, exact two-sided sign tests, and aggregate ratios. Separate any accounting
correction from an algorithmic change. No asymptotic, wall-time, or sub-rho claim is preregistered.

Archive protocol, seeds, source/binary hashes, all logs, rows, replay documents, manifests, smoke,
analysis, and failure/censoring records under
`gs://clyde-frog/artifacts/replay-accounting-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent implementation and measurement review. Publish a
corrected artifacts package and mark the old primed package as accounting-superseded for total-work
comparisons while preserving it unchanged.

## Sources checked

- Primed study `research/primed_multibase_walk_20261226` at `312bc518c5` and its independent audits.
- `suite/examples/dense_2lp_relations.rs:706-795,951-1006` and
  `suite/src/cryptanalysis/quasilinear_relations.rs:39-93,95-216,267-521` for the counter boundary.
- Atlas `LEAD-ICP-residual-partial-relations`: collision/birthday obstruction reviewed directly.
  The atlas CLI could not import its missing `orchestration` package. The research-KB CLI had no
  executable; these tool failures are not evidence of prior-art absence.

## Pre-run review gate

Before the full ladder, independently inspect the exact counter addition and fresh replay evaluator,
run mutation controls and a 12-bit smoke panel, and confirm that total work exceeds producer work by
exactly the recorded independent replay contribution. Do not infer corrected outcomes from old data.
