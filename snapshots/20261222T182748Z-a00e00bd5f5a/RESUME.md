# Resume: cryptanalysis @ codex/prime-m6-coordinate-character-20261222

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone.
     Replace every placeholder line below; keep it current as the work moves. -->

## Goal
Test a native-field coordinate-character filter for six-summand point decomposition on general ordinary prime-field curves, as one cycle toward an explicit cold cube-root ECDLP algorithm. Do not promote a toy component result to an attack.

## Lead / hypothesis
Try the checksum sum x(P_i) mod p = x(sum P_i). If it retains a high fraction of exact six-sum relations while cheaply rejecting wrong candidates, a coordinate FFT/sieve might be useful. The x-only character obstruction predicts poor recall. Semaev 2004 and Petit 2016 motivated the decomposition problem; prior local PRs #3204/#3324/#3333 are nearby but distinct.

## Spec
research/prime_m6_coordinate_character_20261222/PROTOCOL.md is committed at 881aa9825c in draft PR #3334. Fields 1429,5741,22961,91867 were FactorDB P at 18:16 UTC. Curve selection, SHA streams, 8 bases, B=N and 2N, four coordinate targets, exact p_rel, 3+3/IC/rho comparison boundaries and holdout custody are frozen there.

## State
Conductor T-14149 claimed. Tracking PR #3334 and frozen protocol pushed. No experimental outcomes yet. A sparse-checkout parity failure was resolved by adding the missing shared files to the checkout; lab-parity and prepush gate now pass. Candidate screen implementation is next.

## Next steps
In /Users/adamburan/.codex/worktrees/prime-m6-coordinate-character/cryptanalysis: implement research/prime_m6_coordinate_character_20261222/screen.py; run `scripts/checkpoint.sh gate` and `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push` before `python3 research/prime_m6_coordinate_character_20261222/screen.py select`, then freeze selection and run `... screen.py dev` through benchrec. Commit decision before `... screen.py holdout`; then independent audit and same-target cold rho. Render report, close benchrec records, run pcc/prepush gates, push PR #3334 and update its body.

## Runs in flight
none

## Stop and success conditions
Stop before full solver plumbing unless measured per-test cost divided by retained relation yield clears the cold sqrt(r) gate on growing sizes and all natural-target/rho controls pass. If the checksum destroys true relations, record a scoped negative with exact failure term and keep the overarching goal active.

## Open questions
Whether any nonhomomorphic coordinate checksum yields meaningful true-relation recall at a cost below direct 3+3 lookup. The frozen toy panel can falsify this checksum only; it cannot settle all coordinate sieves.
