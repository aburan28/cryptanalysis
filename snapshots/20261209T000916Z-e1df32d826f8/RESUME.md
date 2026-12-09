# Resume: cryptanalysis @ claude/hec-batch-inv-20261208

## Goal
Lever 4 of 8 of the parallel genus-3 index-calculus speed-up programme (owner
"All in parallel", 2026-12-08): batched inversions (Montgomery's trick) in the
decomposition relation walks and the comb, study `hec-batchinv-20261208`,
intended flag `--batch-inv`. Owner success criterion: every verified, measured
improvement over the index-calculus baseline counts; the gap to matched rho is
distance remaining; accounting/relabelling are not improvements; a faithfully
reported null/negative is a valid outcome.

## Lead / hypothesis
Run K decomposition walks in lockstep so the K independent field inversions at
one lockstep step become one inversion + 3(K-1) products (Montgomery). Per-walk
logical random streams make each walk's output a pure function of (seed, walk
index), so lockstep and serial give byte-identical relations/matrix/log
(identity gate E0); the counted inv/mul split changes by design.

## State (feasibility done; implementation NOT built, by parent direction)
Scratch feasibility measured (not evidence). Branch has TWO local commits,
UNPUSHED: (1) docs/ACTIVE.md lever line; (2) the feasibility README
suite/docs/highgenus/evidence/hec-batchinv-20261208/README.md (pcc lint-prose
clean, every line [pcc:unverified]). Scratch numbers (nb40/44, order-14 baseline
arm `--relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75
--large-primes 2 --restart-comb 8 --fast-places`, single thread, seed 236871456):
relation-path inv 1,491,695 vs FB inv 4,813 (nb40); ~46 inv/trial; ~54% of
relation inversions are inv(1) (812,342/1,486,882 nb40; 54.0% nb44), free in
wall but full S_w weight; S_w share nb40 inv = 23.8% of S_8, 55.5% of S_32.
Verdict: not falsified but bounded — S_8/S_32 gain ~half accounting, wall gain
marginal at q~2^14 (grows with q); bit-identical batching needs a lane-parallel
Cantor+decompose rewrite the parent judged unjustified by the bound. Scratch
instrumentation of Fp::inv was reverted; working tree has no code change.
Raw scratch JSONs + FEASIBILITY.md:
/tmp/claude-0/s/944854088179/scratchpad/batchinv/ (ephemeral).
ca-ic release binary built at suite/target/release/ca-ic.

## Spec
No PREREG (parent accepted the lever as a feasibility result; lane-parallel
inverter not to be built now). The feasibility README is the recorded outcome.

## Next steps
1. BLOCKED: push + draft PR + evidence PR. `git push` is refused by
   .claude/hooks/benchrec-hook.sh while `python3 tools/benchrec.py gate` fails
   (~700-1187 pre-existing record problems on main, invalid S3 token, none
   ours). Hook-sanctioned BENCHREC_SKIP denied by the auto-mode classifier.
   Do NOT retry the skip, edit hooks/settings, commit via REST, or use another
   transport (parent direction). Waiting on owner to allow the skip or fix the
   gate state. When unblocked: push the branch, open the draft PR with the
   ACTIVE line, mark ready (README is evidence-free feasibility, so no measured
   grid owed unless the lever is revived at larger q).
2. If the lever is revived: measure at larger q; the batch inverter MUST skip
   operand in {0,1}; report S_w separately from wall with the inv(1) portion
   labelled accounting.

## Runs in flight
none.

## Stop and success conditions
STOP here (parent direction: lever accepted as feasibility result, implementation
not justified, commits kept local, push blocked on owner). Success for this lever
= the faithful feasibility bound is recorded (done) and the inv(1) finding passed
to the programme (done, to parent for levers 2/3). Not an improvement and not a
falsification; a bounded, honestly reported outcome.
