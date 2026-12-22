# Resume: flat-base six-point addition-chain screen

## Goal
Pursue the user's strict classical single-target prime-field ECDLP cube-root goal. Current component: a bounded-degree sparse Macaulay screen for a full-point affine six-point chain. Draft PR https://github.com/isogeny-labs/cryptanalysis/pull/3239, Conductor T-14063, worktree /Users/adamburan/.codex/worktrees/prime-m6-addition-chain/cryptanalysis.

## Lead / hypothesis
Auxiliary coordinates and slopes make addition links quadratic. The proposed bounded-degree shortcut fails if signed flat-base selection equations are absent from the degree-3 Macaulay matrix. The first run deviated in Q selection; its result is preserved separately.

## Spec
Frozen research/prime_m6_addition_chain_20261221/PROTOCOL.md at a96d0982e4. Correction research/prime_m6_addition_chain_20261221/AMENDMENT-20261222.md: panel Q must be first canonical even-y point in upper third. Rust harness suite/examples/prime_m6_addition_chain_gate.rs reconstructs panel factor base and Q and verifies signed interpolation degree. Four reused public toy rungs, fourth retained holdout for corrected implementation.

## State
Initial deviating run is closed in benchmarks/records/20261221T2357Z-prime-m6-chain-d3.json and raw.csv; do not cite as frozen result. Corrected code compiled, three unit controls passed before interpolation check was added, and new record benchmarks/records/20261222T0004Z-prime-m6-chain-d3-panel-corrected.json is open. First report will be updated after corrected run. FactorDB P status checked on 2026-12-21 UTC for all p,r. No PCC or end-to-end performance claim.

## Next steps
Run scripts/checkpoint.sh gate, then `python3 tools/benchrec.py run benchmarks/records/20261222T0004Z-prime-m6-chain-d3-panel-corrected.json -- /bin/sh -c '/tmp/prime_m6_chain_gate_v2 > research/prime_m6_addition_chain_20261221/raw-v2.csv'`. Inspect interpolation degrees and exact Q values. Replace report's table with v2, regenerate PDF and inspect visually. Close the new record, then commit and push, run checks, ready/auto-merge only if evidence is complete.

## Runs in flight
None.

## Stop and success conditions
Component success requires all four exact modular rank ledgers under the frozen panel, signed interpolation degree above three, and correct report/record provenance. A full ECDLP claim additionally needs a terminating solver, cold held-out log recovery and matched rho with complete costs. Do not treat censoring as failure or this component as an attack.

## Open questions
Full-degree sparse solving, root recovery, all exceptional branches, common rank and cold log recovery remain untested. The proposed bounded-degree result must be scoped narrowly.
