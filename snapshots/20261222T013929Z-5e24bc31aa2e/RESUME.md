# Resume: cryptanalysis @ research/prime-m6-coset-multirow-20261222

## Goal
Find an explicit classical cold single-target cube-root ECDLP algorithm on general ordinary prime-field curves. This cycle tests translated coordinate seed-coset factor bases for multirow six-summand decomposition, a remaining possibility after PR #3243.

## Lead / hypothesis
A base F={H_j+[i]G} might compress triple-sum storage and yield many raw six-label decompositions per source. The canonical seed-count/offset row map may collapse these decompositions to one independent equation. Under a collision-free model with N=HL=Theta(r^(1/6)), predicted table and one-row source trial minimax is Omega(r^(7/18)); actual group collisions and matrix ranks require exact census.

## Spec
Frozen PROTOCOL.md, PANEL.json, SEEDS.json in research/prime_m6_coset_multirow_20261222/, pushed as 5e24bc31aa before harness execution. Four reused public ordinary full-group prime-order toys, coset and same-N flat arms, exact triple/six supports, canonical row classes and native rank, 32 coordinate-only upper-third target checks per arm. FactorDB p/r status P checked 2026-12-22 UTC. Draft PR #3244. Conductor task T-14068, claimed but lease expires around 2026-12-22T01:42:26Z; reclaim if needed.

## State
Tracking commit 49927db10f and frozen protocol commit 5e24bc31aa pushed. New Rust harness suite/examples/prime_m6_coset_multirow.rs has been written but not yet compiled or executed. It uses the previous PR #3243 affine Fp ledger, new coset construction, six-subset canonical census, rank diagnostic, and flat control. The current file is untracked; verify/fix tests before a measured run. No outcomes or solver plumbing yet.

## Next steps
Run scripts/checkpoint.sh gate before executing harness. Compile tests with rustc -D warnings, fix errors, run controls; compile optimized harness. Create benchrec record and run under record, then independent Rust audit, source-linked negative or inconclusive report with quantitative SVG/PNG/PDF, visual PDF inspection. Recheck FactorDB before final reporting, run prose lint/research gate/benchrec report/diff checks, commit/push PR #3244 and mark ready/auto merge if complete. Update scheduled PR heartbeat. Keep overarching goal active.

## Runs in flight
None. No detached process or benchmark job started.

## Stop and success conditions
This cycle completes when the exact mechanism gate, independent replay, record, report, and PR are published. Do not claim a general ECDLP result without an explicit cold algorithm, fully charged complexity, natural held-out log recovery and matched Fp-counted rho. If the gate fails, record an exact scoped negative and continue to a distinct next mechanism in a future cycle.
