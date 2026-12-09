# Resume: cryptanalysis @ claude/hec-comb-once-20261208

## Goal
Lever 1 of 8 in the owner's parallel genus-3 index-calculus programme (2026-12-08,
"All in parallel"): speed up genus-3 hyperelliptic / plane-quartic index calculus.
This lever: build the fixed-base restart-comb tables once per run instead of once
per collector call (flag `--comb-once`, default off), study `hec-combonce-20261208`.
Owner criterion: every verified, measured improvement over the current index-calculus
baseline counts; a null/negative result is reported faithfully with its evidence;
relabelling/accounting is not an improvement.

## Lead / hypothesis
`RestartComb`/`FixedBase` (suite/src/highgenus/ic.rs) rebuild the two fixed-base
combs at the top of every `collect_relations_decomp`/`collect_relations_lp` call;
the pipeline (pipeline.rs, `while rounds < max_rounds`, max_rounds=24 for the
decomp+large-prime arm) calls a collector once (or more) per round, so the identical
tables are rebuilt 6-14 times/run (comb study PR #2373 Disclosure 3; median 11 at
nb 52). The tables are a pure function of the invariant (D1,D2,N,window), so building
once would be bit-identical. Hypothesis under test (feasibility): the saving is a
measurable fraction of end-to-end seconds at nb 52.

## Spec
Process mirrors ../hec-restart-20261207 (comb) and ../hec-profile-20261208
(fast-places). Feasibility gate from the brief: if the comb rebuild is < 2% of
end-to-end seconds at nb 52, or the output cannot stay identical, record a negative
result WITHOUT a measured stage. Evidence dir:
suite/docs/highgenus/evidence/hec-combonce-20261208/ (README.md, feasbound.py).

## State
DONE — NEGATIVE result at the feasibility stage; no code written, no measured stage.
feasbound.py recomputes, from the comb study's committed raw archive
(../hec-restart-20261207/restart-runs.tar.gz), that at nb 52 f14 (median of 3 seeds):
comb-once removes (builds-1)*per_build ~= 35,678 group additions/run (median 11
builds, per_build = 2*ceil(55/8)*255 = 3570) = 3.12% of relations.group_ops (1.144M);
at the measured 3.6-3.8 us/op that is 128-136 ms = 0.99-1.05% of the current
--fast-places nb-52 end-to-end (12.95 s) and 0.49-0.52% of the comb-study end-to-end
(26.3 s). Below the 2% floor (A/A noise). Identity CAN hold (pure function of the
invariant (D1,D2,N,window); RNG untouched), so the kill is on magnitude, not identity.
Prose lint clean; [pcc:unverified] throughout; no pcc id minted.

Two local commits on this branch (unpushed):
  ba509af53  docs(active): track genus-3 comb-once lever
  e8e141d73  hec-combonce: negative feasibility result for --comb-once lever

## Next steps
1. The lever is closed (negative). Nothing further is owed on lever 1 itself.
2. When the owner allows it (parent session is asking), push this branch and open
   the draft PR carrying the evidence dir + ACTIVE.md line. The branch push is
   currently refused by the benchmark pre-push hook over 707 pre-existing broken
   records on main (invalid S3 token, not this task's); the documented BENCHREC_SKIP
   opt-out was denied by the auto-mode classifier; the parent forbade any workaround.
3. Do NOT work around the push block (no BENCHREC_SKIP without owner permission, no
   hook edits, no API commits, no other transport). This checkpoint is only a
   reclaim safety net, not a substitute for the PR, and does not change the git push block.

## Runs in flight
none (feasibility used only the predecessor's committed archive; no new run launched).

## Stop and success conditions
Stopped: the feasibility bound is below the 2% floor, so this lever is a recorded
negative result per the brief. Success for the programme is any verified, measured
improvement; this lever is not one and is reported as a faithful negative. The
next (larger-ticket) levers the predecessor named remain open and are owned by the
other parallel sessions: cheaper smoothness test, explicit genus-3 addition formulas,
batched inversions, plane-quartic Diem line relations, GHS covers, F_{q^6}, O~(q).

## Open questions
S3 is unavailable here (no aws CLI, no upload token), so this checkpoint uses the
git transport. research-kb MCP server unreachable (no novelty claim made; none needed).
Whether the owner will permit BENCHREC_SKIP for non-benchmark pushes or repair the
pre-existing records is pending (parent session is asking).
