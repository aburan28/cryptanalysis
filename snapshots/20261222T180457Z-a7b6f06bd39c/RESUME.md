# Resume: polynomial graph factor-base ECDLP screen

## Goal
Test whether target-dependent polynomial graph bases P_i=iG+i^dQ supply explicit cold six-summand relation generation below sqrt(r) on general ordinary prime-field curves, toward the active r^(1/3+o(1)) ECDLP goal.

## Lead / hypothesis
A low-degree coefficient graph might compress six-sum support enough for rapid lookup. Exact coefficient bounds may instead reduce useful relation yield. Related prior work: research/base-point-independence-20261108/README.md, prime_m6_korobov_20261222/REPORT.md, prime_m6_coordinate_prefix_20261221/REPORT.md. This specific target-dependent graph screen is frozen in PR #3333.

## Spec
research/prime_m6_polynomial_graph_20261222/PROTOCOL.md and screen.py at commit f67eebde20. Fresh p=1237,5003,20011,80021; last is holdout. FactorDB-first lexicographic prime-order curve selection, SHA coordinate-only Q, d=1,2,3 and B=N,2N where N=ceil(r^(1/6)). Exact support, 16 source shifts per arm, candidate log recovery, cold M/S/A/I and memory.

## State
Draft PR #3333 and Conductor T-14148 exist; protocol and script committed but curve selection completed with p/r=(1237/1231),(5003/5081),(20011/19927),(80021/80309), and all four target coordinates frozen; development candidate arms completed and recovered logs; candidate-dev.json, freeze, and DEV_DECISION.md committed at 2e35abee9d and checkpointed remotely before holdout. Holdout relation outcome has not run. All selected p/r values returned FactorDB P. Research-kb executable is unavailable and local lead atlas encrypted. Main checkout is busy; this sparse worktree contains only this task's branch changes.

## Next steps
1. Run `python3 tools/benchrec.py run benchmarks/records/20261222T1759Z-polynomial-graph-holdout-20261222.json -- python3 research/prime_m6_polynomial_graph_20261222/screen.py holdout`. Freeze output before rho/audit.
2. Independently verify candidate logs and run same-Q cold rho, finish report/negative ledger, close records, push PR.

## Runs in flight
Pending local run: `python3 tools/benchrec.py run benchmarks/records/20261222T1759Z-polynomial-graph-holdout-20261222.json -- python3 research/prime_m6_polynomial_graph_20261222/screen.py holdout`. Output is candidate-holdout.json in the research directory; check the command session and collect that file.

## Stop and success conditions
Stop before full IC plumbing when the exact `S+r/S` explicit-table term fails the sqrt(r) pre-solver gate. A positive end-to-end claim would require held-out candidate log recovery, matched cold rho and strongest IC controls, full setup/memory/root/LA/descent accounting and independent verification. Never infer an exponent from the toy panel.

## Open questions
Whether an implicit polynomial-graph membership circuit can avoid materializing S while preserving useful target-log coverage; the explicit-table screen cannot settle this.
