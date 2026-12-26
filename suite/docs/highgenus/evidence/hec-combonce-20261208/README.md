# `--comb-once`: build the fixed-base restart-comb tables once per run — feasibility, negative result

Study `hec-combonce-20261208`. Lever 1 of the owner's eight parallel genus-3
index-calculus levers (2026-12-08). Branch `claude/hec-comb-once-20261208`.

**Outcome: NEGATIVE at the feasibility stage. No code was written, no measured
stage was run.** A bound from existing evidence puts the achievable saving at
**~1.0 % of end-to-end seconds at nb 52** (worst-case point estimate 1.05 %,
assumption-light ceiling 2.29 % under a physically impossible assumption), below
the 2 % floor this lever was given. The lever's output *can* be kept
bit-identical; the kill is on magnitude, not identity. `[pcc:unverified]`

This record follows the process of the predecessor studies
`../hec-restart-20261207/` (the comb, PR #2373) and `../hec-profile-20261208/`
(`--fast-places`): a scratch feasibility step that bounds what the lever can
give, taken *before* any implementation, so that a lever bounded below the noise
floor is recorded as a negative result rather than built and measured
(programme brief, 2026-12-08: "bound the saving first: if the profile shows the
rebuild is below 2 % of end-to-end seconds at nb 52, or the output cannot stay
identical, record a negative result without a measured stage").

## The lever, and why the tables are rebuilt

The decomposition relation path starts each walk from `α·D₁ + β·D₂`. With
`--restart-comb w` (w = 8 on the baseline arm) this start is computed by two
fixed-base windowed combs, one for `D₁` and one for `D₂`
(`RestartComb`/`FixedBase` in `suite/src/highgenus/ic.rs`). A comb for a base
`B` precomputes `tables[i][d-1] = d·2^{w·i}·B` for `1 ≤ d < 2^w` and
`0 ≤ i < ⌈bits/w⌉`, so a start costs a handful of additions instead of two
`bits`-bit scalar multiplications.

The tables are a pure, deterministic function of `(curve, D₁, D₂, N, window)`.
All five are **invariant for the whole run**: `D₁`, `D₂`, `N` are the planted DLP
instance and `window = params.restart_comb` is fixed. Yet both collectors build
the comb at the top of every call:

- `collect_relations_decomp` (ic.rs): `let comb = RestartComb::new(curve, d1, d2, n, params.restart_comb);`
- `collect_relations_lp` (ic.rs): the same, guarded by `dlp.and_then(...)`.

and the pipeline calls a collector **once (or more) per collection round**
(`suite/src/highgenus/pipeline.rs`, `while rounds < max_rounds`; `max_rounds =
24` for the decomposition + large-prime arm, with an inner `loop` that may call
`collect_relations_decomp` more than once per round). So a run that takes several
rounds to clear the large-prime columns rebuilds the identical tables many
times. The comb study measured this directly (its Disclosure 3, independently
fact-checked): the order-14 arm builds the tables **6–7 times at nb 40, 7–8 at
nb 44, 9–10 at nb 48 and 10–14 at nb 52 (median 11)**. The build additions are
counted in `relations.walk.setup_group_ops` / `decomposition.setup_group_ops`
and roll up into `relations.group_ops` and `field_ops.relations`.

**`--comb-once` would** build both combs once at the start of the relation phase
and pass them into every collector call, so the tables are built one time
instead of 6–14. Nothing else about the walk changes.

## Identity (the lever is clean; it is not why it is killed)

Because the tables are a deterministic function of the invariant
`(curve, D₁, D₂, N, window)`, a single build produces byte-identical tables, and
`RestartComb::start` already returns exactly `α·D₁ + β·D₂` (the same element as
two scalar multiplications and an addition; unit test
`restart_comb_gives_identical_relations_in_fewer_group_ops` and
`fixed_base_comb_equals_scalar_mul_in_fewer_ops` in ic.rs). The comb build
consumes **no** randomness, so moving it out of the per-call path does not
perturb the RNG stream, and the per-call step precompute (which does consume the
stream and does group work) stays per-call. The walk starts, relations, matrix,
recovered logarithm and every counted group operation except the comb-build
counters would therefore be identical between the flag off and on. The counters
that would differ, and that an identity gate for this lever would name as
excluded, are exactly the table-build counters: `setup_group_ops` (its comb
portion), and the comb portion of `relations.group_ops` and
`field_ops.relations`. So the identity gate could hold; the lever is **not**
killed by identity. `[pcc:unverified]`

## Feasibility bound (from the predecessor's committed raw archive)

Computed by [`feasbound.py`](feasbound.py) from
`../hec-restart-20261207/restart-runs.tar.gz` (pass 1, f14, comb-off `w0` and
comb-on `w8` arms). The comb-build total per run is
`setup_group_ops(w8) − setup_group_ops(w0)` — the step precompute is identical
between the two arms, so the difference is the comb's table additions — and the
per-build cost is `2·⌈n.bits()/8⌉·(2⁸−1)` additions (two combs). `--comb-once`
leaves one build, saving `(builds−1)·per_build` additions.

| nb | median builds | comb-build ops/run | comb-once saves (ops) | % of relations.group_ops | end-to-end (comb study) |
|---:|---:|---:|---:|---:|---:|
| 40 | 6 | 18,348 | 15,288 | — | 1.3 s |
| 44 | 7–8 | ~24,464 | ~21,404 | — | 3.9 s |
| 48 | 9–10 | ~32,112 | ~28,542 | — | 11.0 s |
| 52 | 11 (10–14) | 39,248 | 35,678 | 3.12 % | 26.3 s |

Time bound at nb 52, at the comb study's measured cost of one group operation
(3.6–3.8 µs, stable at nb 44–52, both families; comb additions are the same
`curve.add` as the walk):

- time saved ≈ **128–136 ms/run**;
- **0.49–0.52 %** of the comb-study end-to-end (26.3 s, no `--fast-places`);
- **0.99–1.05 %** of the current engine's end-to-end at nb 52 (12.95 s, with
  `--fast-places` merged — the baseline arm for this lever's A/B per the brief,
  from `../hec-profile-20261208/`).

The denominator that favours the lever most is the smaller 12.95 s end-to-end,
and even there with the largest unit cost the saving is **1.05 %** — below the
2 % floor. As a robustness check, the comb-build additions are a subset of the
relation group operations, and the comb study found that **more than half** of
the relation time at nb 52 is *not* group-operation time, so the true figure sits
at the low end of this range; the only way past 2 % is the physically impossible
assumption that 100 % of relation time is group-operation time (2.29 %).
`[pcc:unverified]`

## Verdict

| test | result |
|---|---|
| Can the output stay bit-identical? | Yes (pure function of invariant `(D₁,D₂,N,window)`; RNG stream untouched). Identity is not the blocker. |
| Comb-build saving at nb 52, % of end-to-end seconds | ~1.0 % (0.99–1.05 % against 12.95 s; 0.49–0.52 % against 26.3 s). **Below the 2 % floor.** |
| Decision | **Negative result. Lever bounded below the noise floor. No implementation, no measured stage.** `[pcc:unverified]` |

The 2 % floor exists because a sub-2 % change at nb 52 would be inside the
A/A timing noise the predecessor studies reported (the comb study's A/A wall
spread was 0.88–1.11), so a measured A/B could not distinguish the lever from
noise even if the implementation were perfect. Building the combs once is a
correct and cheap engineering change in principle, but on this engine at these
sizes it is not a measurable end-to-end improvement, so under the owner's
success criterion (a *verified, measured* improvement) it is not a success.
`[pcc:unverified]`

This does not close "the comb"; it closes *this* lever (build-once). The
predecessor's own next-candidate list stands and is larger-ticket: a cheaper
smoothness test (the comb study found >½ of nb-52 relation time is the per-trial
non-group-op path — the smoothness/Cantor/root-finding work), explicit genus-3
addition formulas (234 products + 11 inversions per Cantor addition in this
engine), and batched inversions across walks. Those are the levers where the
nb-52 end-to-end time actually sits; the comb rebuild is not.

## Scope and honesty

- Toy/synthetic public benchmark instances only (`y² = c(x⁷+a)`, genus 3,
  group orders 2⁴⁰–2⁵²), as the programme brief restricts.
- No novelty claim is made (and none could be: building a fixed-base comb once
  is textbook). The shared `research-kb` MCP server is unreachable from this
  session, so no "first"/"not tried" statement is made.
- The feasibility bound reuses the predecessor comb study's committed,
  independently fact-checked raw archive; it introduces no new measured run.
  Every per-run number in the table above is recomputed by `feasbound.py` from
  that archive.
- No `[pcc:ID]` is minted: this is a negative feasibility finding, cited as
  `[pcc:unverified]` assertions throughout.

## Blockers recorded, and their resolution (corrected 2026-12-15)

- **Draft PR / push, blocked 2026-12-08, since resolved.** As first recorded:
  the benchmark pre-push hook refused every push from this container, reporting
  707 problems across 108 benchmark records already on `main` whose raw objects
  were not retrievable; the hook's documented opt-out for a non-benchmark push
  (`BENCHREC_SKIP=<reason>`) was then declined by the auto-mode classifier, so
  this record was committed to the branch but could not be pushed and no draft
  PR could be opened at that time.

  **What then happened, so the original wording above does not mislead:** the
  session owner was asked once and approved the `BENCHREC_SKIP` push, after
  which draft PR #2939 was opened and merged (`1e3409ac`), and the ACTIVE.md
  line was ticked in #2945 (`0954682d`). The claim "the draft PR could not be
  opened from here" describes only 2026-12-08 and was overtaken by events.

- **The gate condition has since cleared.** Re-measured on 2026-12-15 in this
  container, on a checkout verified **not** sparse (`core.sparseCheckout` unset,
  150,425 of 150,488 tracked files on disk, `research/` and `experiments/`
  present): `python3 tools/benchrec.py gate` exits **0** — "benchrec: OK, 158
  record(s), progress report current", zero problems. The 2026-12-08 failure was
  real against that day's `main`; the records were completed in the interim. So
  pushes from this container no longer need the opt-out, and a later push in
  this task was made without it. `[pcc:unverified]`

- **Two measurement pitfalls worth recording**, both of this study's own making
  or observed in the same batch. (a) A **sparse** checkout silently inverts this
  gate's verdict: `tools/benchrec.py` finds `.artifacts.json` by `rglob` and
  tests raw files with `is_file()`, i.e. presence **on disk**, not in Git, and
  `git worktree add` inherits sparsity — so a sparse tree that excludes
  `research/` and `experiments/` reports failures a complete tree does not, and
  a tree holding its own run outputs can pass where a clean one fails. Check
  `core.sparseCheckout` and tracked-vs-on-disk counts before trusting either
  verdict. (b) This study reused its 2026-12-08 gate diagnosis in the reason
  strings of pushes made a week later without re-running the gate; the diagnosis
  was stale by then. Re-measure before restating a blocker.

## Reproduce

```sh
# From this directory, stdlib only, reads the predecessor's committed archive:
python3 -I feasbound.py
# or point at the archive explicitly:
python3 -I feasbound.py ../hec-restart-20261207/restart-runs.tar.gz
```

## Sources checked

- `../hec-restart-20261207/` — comb study (PR #2373): README Disclosure 3 (rebuild
  counts 6–14/run, median 11 at nb 52), H5 (setup ops 1.71×, +39,248 ops at
  nb 52, per-op cost 3.6–3.8 µs), and its committed raw archive `restart-runs.tar.gz`.
- `../hec-profile-20261208/` — `--fast-places` study (PR #2435, merged): nb-52
  end-to-end 12.95 s on the current engine, the baseline arm for this lever.
- `suite/src/highgenus/ic.rs` — `FixedBase`, `RestartComb`, `collect_relations_decomp`,
  `collect_relations_lp`, and the two comb unit tests.
- `suite/src/highgenus/pipeline.rs` — the round loop (`while rounds < max_rounds`,
  `max_rounds = 24` for decomp+lp) and the `setup_group_ops` / `relations.group_ops`
  reporting.
- `research-kb` MCP server: unreachable from this session (no novelty claim made).
