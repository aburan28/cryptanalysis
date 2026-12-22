# Resume: cryptanalysis @ codex/prime-m6-interpolated-zero-base-20261222

## Goal
Test whether an explicitly interpolated zero-sum factor base gives a cold classical single-target six-summand ECDLP decomposition routine below the square-root boundary on general ordinary prime-field curves. This is one cycle of the active cube-root goal.

## Lead / hypothesis
After PR #3336 found factorial rejection for uniform growing-degree RR functions, force N-1 rational zeros by interpolation in L(NO) and obtain an N-point base with sum O. Check whether its one rank-one relation compresses six-sum lookup or creates independent fixed-base rows. PR #3223 screened a fixed L(7O) five-pin residual, so the new point is the whole structured base and complement lookup.

## Spec
research/prime_m6_interpolated_zero_base_20261222/PROTOCOL.md, frozen fields p=8009,32003,128021,512009 (FactorDB P as of 2026-12-22 19:08:14 UTC), lexicographic curve selection, SHA domain-separated seed/target/mask laws. Development first three curves; last field untouched holdout. Direct 3+3 and same-Q rho controls.

## State
Conductor T-14152 claimed, draft PR #3338 opened after tracking-only commit 86045f0712. Protocol written but not yet committed. No candidate data or target logs generated. Prior PR #3336 remains draft with no-runner parity failure; its result is not part of this branch.

## Next steps
1. Commit and push PROTOCOL.md and docs/ACTIVE.md PR link in this worktree; checkpoint via CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push.
2. Implement curve/base selector and counted interpolation/direct six-sum probe, commit source, checkpoint, run fixed development panel under benchrec.
3. Freeze development decision before holdout. Freeze holdout before cold controls; then independent replay, report/ledger/PDF/SVG, close records, gates and PR update.

## Runs in flight
none

## Stop and success conditions
Stop solver plumbing if exact/optimistic complete cold gate cannot beat sqrt(r). Every retained target must be natural coordinate-only; controls recover logs cold. A positive algorithm would need rigorous growing-size full-cost evidence, sparse rank, descent and memory; this cycle cannot claim that from toy data.

## Open questions
Does the one all-ones divisor relation produce any usable six-sum compression beyond N<=12 toy complements? Does the structured base change exact six-sum support or rank relative to direct 3+3?
