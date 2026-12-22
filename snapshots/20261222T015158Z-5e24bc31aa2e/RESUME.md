# Resume: cryptanalysis @ research/prime-m6-coset-multirow-20261222

## Goal
Find an explicit classical cold single-target cube-root ECDLP algorithm on general ordinary prime-field curves. This cycle tests translated coordinate seed-coset factor bases for multirow six-summand decomposition, a remaining possibility after PR #3243.

## Lead / hypothesis
A base F={H_j+[i]G} might compress triple-sum storage and yield many raw six-label decompositions per source. The canonical seed-count/offset row map may collapse these decompositions to one independent equation. Under a collision-free model with N=HL=Theta(r^(1/6)), predicted table and one-row source trial minimax is Omega(r^(7/18)); actual group collisions and matrix ranks require exact census.

## Spec
Frozen PROTOCOL.md, PANEL.json, SEEDS.json in research/prime_m6_coset_multirow_20261222/, pushed as 5e24bc31aa before harness execution. Four reused public ordinary full-group prime-order toys, coset and same-N flat arms, exact triple/six supports, canonical row classes and native rank, 32 coordinate-only upper-third target checks per arm. FactorDB p/r status P checked 2026-12-22 UTC. Draft PR #3244. Conductor task T-14068, claimed but lease expires around 2026-12-22T01:42:26Z; reclaim if needed.

## State
Tracking commit 49927db10f and frozen protocol commit 5e24bc31aa pushed. An initial unpublished closed benchrec record was removed after final byte-replay found random hash-map iteration changed rank_mod_ops on one flat row. Harness now sorts row signatures before rank arithmetic; new open record benchmarks/records/20261222T0151Z-prime-m6-coset-multirow-gate.json awaits the corrected repeat run. Previous raw.csv has eight rows and phase-separated Fp M/S/A/I; it will be overwritten by the deterministic run. Coset free/actual six-support values are 40,644,644,1965; all four coset arms have maximum one canonical row and zero multi-rank sources despite raw multiplicities up to 230. Flat controls have larger support and some rank>1 source buckets, in separate column spaces. Independent Rust audit.rs matches all eight support/canonical/rank rows and produces 256 target flags. REPORT.md, NEGATIVE_RESULTS.md, SVG, PNG and two-page PDF are present; both pages visually inspected. No target scalar or DLP/rho claim.

## Next steps
Run scripts/checkpoint.sh gate before the deterministic corrected run. Compile optimized harness, run through the new benchrec record, rerun a second time and byte-compare to raw.csv. Recheck audit/support, rebuild PDF if numbers change, attach raw/audit and close record. Then final tests, standalone Clippy, session log, ACTIVE tick, FactorDB recheck, prose lint/research gate/benchrec report/diff checks, commit/push PR #3244, ready/auto merge, heartbeat update. Keep overarching goal active.

## Runs in flight
None. No detached process or benchmark job started.

## Stop and success conditions
This cycle completes when the exact mechanism gate, independent replay, record, report, and PR are published. Do not claim a general ECDLP result without an explicit cold algorithm, fully charged complexity, natural held-out log recovery and matched Fp-counted rho. If the gate fails, record an exact scoped negative and continue to a distinct next mechanism in a future cycle.
