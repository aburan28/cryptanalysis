# Prefix-budgeted multi-base 2LP walks: protocol v1

Date: 2026-12-26. Branch: `research/budgeted-multibase-walk-20261226`.
Parent: reviewed multi-base PR #3551 at `b972ef5b8e`; stacked draft PR before outcomes.
Only public synthetic curves. `docs/ACTIVE.md` remains untouched. Results are `[pcc:unverified]`.

## Question

Can the rank-yield benefit of tracked multi-base relations survive a hard bound on row width
without restart setup? After a small prefix of scheduled base steps, continue the ordinary G/Q
walk with the fixed tracked base offset. This avoids new random-start scalar multiplications and
bounds both nonzero extra terms and their coefficient magnitudes.

Primary endpoint remains complete charged work to rank B+1 and correct coordinate-only target
recovery. Secondary endpoints are partials/independent, maximum row width, replay/LA work, and
comparison with both corrected D0 and unlimited M2. Raw width/yield alone is not an improvement.
No strict-subquadratic or sub-rho claim is preregistered.

## Frozen inputs and streams

Reuse bits 12,14,16,18, seeds 11,23,37, `B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, corrected dense
pool/table/graph/replay/LA, initial G/Q state, natural stream, and independent base-selection
stream from multi-base PR #3551. The evaluator alone holds the planted scalar. All arms receive
only public coordinates and their own tracked public coefficients.

One identical repeat per cell requires raw mathematical stdout and replay-file byte equality.
Two successful non-timeout invocations are mandatory for admission. Repeats are not independent
replicates.

## Arms

### D0

Corrected dense baseline with period 0 and budget 0; exact 12-cell reproduction of the pinned
reference SHA-256 `863ad16266bfb518e5b89de665e1ab2fa21e48b0ac4468e250d689c4ca688914`.

### B4 and B8

Use base period 2. Take scheduled base steps only while `base_steps < 4` for B4 or `<8` for B8.
Thus B4 base steps occur at total steps 2,4,6,8 and B8 at 2,4,6,8,10,12,14,16.
After the budget is exhausted, every later step is an original G/Q increment; base coefficients
and the base-selection stream remain fixed. No restart, re-randomization, or coefficient reset occurs.

The exact identities are `total_steps=natural_steps+base_steps` and
`base_steps=min(total_steps//2,budget)`. Every accepted partial has at most budget extra terms.
Base-step selection, signs, negation, coefficient accounting, and extra-coefficient construction
are exactly those of PR #3551.

## Controls and accounting

Reuse all reviewed multi-base correctness, accounting, independent replay, and mutation controls.
Add deterministic controls that:

- stop at exactly budget base steps and freeze coefficients/base stream thereafter;
- preserve exact point/coefficient replay before and after exhaustion;
- prove max_extra_terms<=budget and the exact min-schedule identity;
- leave D0 and unlimited M2/M4 behavior unchanged.

Use complete raw counters with inversion weight 16 and sensitivities 0/32. Charge every base/G/Q
step, coefficient update, negation, scan, graph operation, all extra replay, LA, and target recovery.
Cap: 100,000,000 complete work, 120 CPU seconds, 2 GiB per process.

## Analysis and evidence gates

Admission requires rank B+1, correct target, complete producer/independent replay including extras,
cap compliance, two clean invocations, and both repeat checks. Report fits only at >=2 distinct B.
Report paired B4/D0, B8/D0, B4/M2, and B8/M2 medians, ranges, win/loss counts, and exact two-sided
sign tests. D0 reproduction and the previous M2 reference SHA-256
`254472d4757dc1eb9bd8f4826964039d12b74627ba8587e0f8ed65c42114f48f` are mandatory before analysis.
Report partials/independent, work/independent, extra widths, duplicates, and aggregate work.

Run the full 36-cell/72-invocation panel after a paired smoke. Archive controls, smoke, raw logs,
JSONL, replay documents, manifests, source/binary hashes, and analysis under
`gs://clyde-frog/artifacts/budgeted-multibase-walk-20261226/`; do not commit bulk data. Generate
Markdown/SVG/PDF and obtain independent review. Retain all failures/caps.

## Sources checked

- Reviewed multi-base PR #3551, its protocol amendments and independent measurement audit.
- Corrected dense PR #3535.
- `problems/collision-relation-harvest-birthday-bound.md`; this remains a representation-dependent
  residual-table candidate, not plain generic collision harvesting.
No novelty claim is made for step budgeting itself.

## Post-selection confirmatory extension 2026-12-26: B8 at 20–26 bits

The original 36-cell panel is complete and independently audited. B8 was selected after those
outcomes because its aggregate work ratio to D0 was `8855907/10411573=0.8505830002824741`
and its finite 12-cell OLS slope was below 2. B4 is not selected. This amendment freezes new,
previously unmeasured rungs before any extension invocation.

Run only D0 and B8 at bits 20,22,24,26 with seeds 11,23,37, unchanged B/L schedules, streams,
budget 8, accounting, replay, caps, and two clean raw repeats. This adds exactly 24 cells and
48 invocation slots. Do not tune B8, select seeds, or rerun for a better outcome. Every capped
cell remains non-admitted.

The confirmatory aggregate gate is extension B8 total complete work / D0 total complete work <1
over mutually admitted paired cells. Also report the paired median/range/sign test and per-cell
ratios. Fit D0 and B8 over the combined original+extension admitted rows and separately report
extension-only fits where identifiable. A finite slope below 2 remains a toy screen, not an
asymptotic result. At least 20/22/24-bit admitted rungs are required before any growing-slope
interpretation; 26-bit caps cannot support a slope. No matched rho result or sub-rho claim is added.

Archive extension raw and analysis under a distinct prefix. Preserve the original results hash
`b0d1c45a30bc2db579fe5b9e1ea28247ab789854749f25f14ab12d22db510391` and never overwrite its rows.
