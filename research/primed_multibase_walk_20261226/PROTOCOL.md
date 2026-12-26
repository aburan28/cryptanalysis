# Setup-primed multi-base 2LP walks: protocol v1

Date: 2026-12-26. Branch: `research/primed-multibase-walk-20261226`.
Parent: reviewed multi-base PR #3551 and failed-budget-confirmation PR #3565 at `2eb24147ca`.
Stacked draft PR before implementation outcomes. Public synthetic curves only; `docs/ACTIVE.md` untouched.
All results are `[pcc:unverified]`.

## Question

Does a fixed setup base offset preserve rank yield while keeping the exact D0 G/Q walk stream?
After 4 or 8 setup base steps, all subsequent steps are the original D0 G/Q increments with the
same initial a,b and natural SplitMix64 stream. No base step occurs after setup, and there is no
restart or reset. This is a controlled comparison with D0, not another periodic-budget schedule.

Primary endpoint: complete charged work to rank B+1 with correct coordinate-only target recovery.
Secondary endpoints: partials/independent, extra width, replay/LA cost, and paired ratios. Raw
width or partial yield alone is not an improvement. No strict-subquadratic or sub-rho claim is
preregistered.

## Frozen inputs and arms

Use bits 12,14,16,18,20,22,24,26 and seeds 11,23,37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`,
corrected dense pool/table/graph/replay/LA, initial natural stream, and independent base stream.
The evaluator alone holds the planted scalar. All arms receive only public coordinates and their
tracked public coefficients.

- **D0:** corrected dense baseline with no setup offsets; exact reproduction of pinned reference
  SHA-256 `863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914`.
- **P4/P8:** after constructing the original D0 initial walk state, apply exactly 4 or 8 signed
  base steps using the independent base stream. Then use only original D0 G/Q steps with period 0.
  Setup `base_steps` is exactly 4/8 and `max_extra_terms<=base_steps`.

Every setup splitmix output, point negation, scalar update, and curve operation is charged. After
setup the natural G/Q stream must match D0 exactly. The planted-scalar witness is never exposed
to the collector.

## Controls and accounting

Reuse all reviewed multi-base accounting, replay, mutation, and D0 controls. Add deterministic
controls for exact setup count, point/coefficient replay, setup-only stream behavior, width bound,
and equality of natural G/Q choices to an unprimed D0 Walk after setup.

Use inversion weight 16 and sensitivities 0/32. Charge setup, natural steps, every extra replay,
graph/DSU/path work, LA, and target recovery. Cap: 100,000,000 complete work, 120 CPU seconds,
2 GiB per process. One identical repeat requires two clean invocations and raw mathematical stdout
and replay-file byte equality; it is not an independent replicate.

## Analysis and evidence

The frozen panel contains 8 bit sizes * 3 seeds * 3 arms = **72 cells/144 invocation slots**.
Admission requires rank B+1, correct target, full producer/independent replay including extras,
cap compliance, two clean repeats, and exact setup/width identities. Report fits only at >=2
distinct B and explicitly label them as finite toy screens. Report P4/D0 and P8/D0 aggregate and
paired medians, ranges, win/loss counts, and exact two-sided sign tests. D0 reproduction is
mandatory before analysis. Report partials/independent, work/independent, duplicates, and aggregate work.

Archive controls, smoke, raw logs, JSONL, replay documents, manifests, source/binary hashes, and
analysis under `gs://clyde-frog/artifacts/primed-multibase-walk-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent review. Retain every cap/failure.

## Sources checked

- Reviewed multi-base PR #3551 and independent measurement audit.
- Budgeted B4/B8 PR #3565 and failed 20–26-bit confirmation.
- `problems/collision-relation-harvest-birthday-bound.md`; this candidate remains representation-dependent
  residual-table work, not plain generic collision harvesting.
No novelty claim is made for setup offsets themselves.

## Pre-panel integration amendment 2026-12-26: primed extras and counters

Independent review found four integration defects before any smoke or scaling-cell outcome.
P4/P8 originally omitted extras, setup was excluded from total steps, yield used old arm names,
and D0 reproduction incorrectly included new rungs. The implementation and analysis now:

- attach extras whenever base_period>0 or priming>0;
- count setup in total_steps so total=natural+base and base_steps=priming;
- use D0/P4/P8 for every aggregate;
- compare only the 12 pinned 12/14/16/18-bit D0 cells, while retaining all admitted 12–26-bit
  D0 rows for P4/P8 comparisons.

A full P4 cell control must complete with nonzero extras, exact counters, and independent replay.
All original controls remain binding. No outcome is claimed from the pre-amendment build.
