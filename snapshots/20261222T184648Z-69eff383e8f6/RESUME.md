# Resume: cryptanalysis @ codex/prime-m6-rr-zero-base-20261222

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone.
     Replace every placeholder line below; keep it current as the work moves. -->

## Goal
Test whether uniformly sampled growing-degree Riemann–Roch functions can manufacture B=ceil(r^(1/6)) rational zero points cheaply enough for the conditional six-summand oracle in the active cold cube-root ordinary prime-field ECDLP goal.

## Lead / hypothesis
Sample nonzero f in L((B+1)O), use its rational zeros as a factor base. The exact factorial-moment calculation predicts Pr(at least B zeros) <= binom(r-1,B)*(p-1)/(p^(B+1)-1) ~1/B!, a superpolynomial rejection floor. This differs from PR #3265's target-conditioned fixed L(7O) relation sampler. A concrete counted root-recovery screen will validate the model and decide this sampled mechanism.

## Spec
research/prime_m6_rr_zero_base_20261222/PROTOCOL.md committed at 99eb3d0659 in draft PR #3336. Fields 1601,6421,25621,102461 were FactorDB P at 18:39:49 UTC. Curve selection, 256 SHA-sampled nonzero functions per curve, four coordinate-only Q per curve, resultant/root procedure, exact p_base bound, BSGS/rho controls and holdout custody are frozen there.

## State
Conductor T-14151 claimed in this worktree. Tracking PR #3336 and frozen protocol pushed. No candidate outcome yet. The mathematical factorial-moment bound is derived but unverified. Source and curve-selection implementation is next.

## Next steps
In /Users/adamburan/.codex/worktrees/prime-m6-rr-zero-base/cryptanalysis: implement research/prime_m6_rr_zero_base_20261222/screen.py; run `scripts/checkpoint.sh gate` and `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push` before `python3 research/prime_m6_rr_zero_base_20261222/screen.py select`. Freeze selection, then use `python3 tools/benchrec.py run RECORD -- python3 research/prime_m6_rr_zero_base_20261222/screen.py dev` and later holdout after committed decision. After output freeze, independent direct evaluator, cold BSGS/rho, report/PDF/SVG, negative ledger, closed benchrec and PR update.

## Runs in flight
none

## Stop and success conditions
No full solver plumbing if the favorable measured per-test cost divided by the theorem's p_base upper bound exceeds sqrt(r). Record exact rejection term and leave the overarching cube-root goal active. No budget requested.

## Open questions
Whether the implementation finds exceptional factors or a meaningful finite tail beyond the exact uniform law. The theorem applies only to uniform f; structured/adaptive choices remain open.
