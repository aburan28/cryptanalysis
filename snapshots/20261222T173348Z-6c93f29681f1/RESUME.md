# Resume: cryptanalysis @ codex/prime-m6-conic-residual-20261222

## Goal
Test whether target-pinned conic residual intersection supplies an explicit cold ordinary-prime-field six-summand ECDLP collector below the rho boundary, as one cycle of the user's cube-root ECDLP goal.

## Lead / hypothesis
A plane conic through a target shift and four factor-base points has a sixth elliptic intersection, which could be checked for factor-base membership. This is a fresh geometric mechanism after negative hashed-base and collision-tree tests, but the divisor identity predicts acceptance B/r and B relations requiring Theta(r) trials. Kill if the counted cost/yield gate is above r^(1/2).

## Spec
research/prime_m6_conic_residual_20261222/PROTOCOL.md, frozen in commit b93161dfec. Inputs p=1019,4079,16381; curve selection via FactorDB-first lexicographic a,b search; B=ceil(r^(1/6)); SHA-256 target, source and tuple streams; 5000/10000/20000 trials. The script is research/prime_m6_conic_residual_20261222/probe.py. Matched control is cold signed-point rho on the same coordinate-only Q. Draft PR #3331 and Conductor T-14147.

## State
Tracking and protocol commits exist, and selected curves p/r=(1019/1033),(4079/4129),(16381/16567) with full 84-candidate FactorDB trail; no relation run has started. FactorDB returned P for all six selected p/r values. The shared research-kb executable is unavailable and the local lead atlas is encrypted. Raw results will be curve-selection.json and raw.json in the research directory.

## Next steps
1. In this worktree, run `python3 tools/benchrec.py run benchmarks/records/20261222T1732Z-conic-residual-20261222.json -- python3 research/prime_m6_conic_residual_20261222/probe.py run`; inspect raw.json, independent residual checks, math gate, and negative ledger.
2. Close the benchmark record, run the repository pre-push checks, push and update PR #3331.

## Runs in flight
Pending local run: `python3 tools/benchrec.py run benchmarks/records/20261222T1732Z-conic-residual-20261222.json -- python3 research/prime_m6_conic_residual_20261222/probe.py run` on this Mac; raw output is research/prime_m6_conic_residual_20261222/raw.json. Check with `ps` or the session ID, then inspect that file.

## Stop and success conditions
Stop solver plumbing if `(cost_per_trial / p_rel) * B` does not trend below r^(1/2), or the exact identity already rules it out. A positive claim requires a full cold solver, independent logarithm checks, rank, sparse LA, descent, memory and matched rho, none of which this screen presupposes. For a negative, preserve exact failure term and full raw accounting.

## Open questions
Whether conic construction admits any nontrivial shared-work batching beyond this one-residual-per-trial design is left open; do not claim a general lower bound on all conic methods.
