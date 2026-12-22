# Resume: cryptanalysis @ codex/prime-m6-conic-residual-20261222

## Goal
Test whether target-pinned conic residual intersection supplies an explicit cold ordinary-prime-field six-summand ECDLP collector below the rho boundary, as one cycle of the user's cube-root ECDLP goal.

## Lead / hypothesis
A plane conic through a target shift and four factor-base points has a sixth elliptic intersection, which could be checked for factor-base membership. This is a fresh geometric mechanism after negative hashed-base and collision-tree tests, but the divisor identity predicts acceptance B/r and B relations requiring Theta(r) trials. Kill if the counted cost/yield gate is above r^(1/2).

## Spec
research/prime_m6_conic_residual_20261222/PROTOCOL.md, frozen in commit b93161dfec. Inputs p=1019,4079,16381; curve selection via FactorDB-first lexicographic a,b search; B=ceil(r^(1/6)); SHA-256 target, source and tuple streams; 5000/10000/20000 trials. The script is research/prime_m6_conic_residual_20261222/probe.py. Matched control is cold signed-point rho on the same coordinate-only Q. Draft PR #3331 and Conductor T-14147.

## State
Tracking and protocol commits exist, and selected curves p/r=(1019/1033),(4079/4129),(16381/16567) with full 84-candidate FactorDB trail; the frozen 35,000-trial relation run completed with 15/8/7 conic hits, exact potential B/r yield and matched rho log recovery 181/2014/5543. FactorDB returned P for all six selected p/r values. The shared research-kb executable is unavailable and the local lead atlas is encrypted. Raw results, independent trial ledger, exceptional controls, REPORT.md/PDF/SVG and NEGATIVE_RESULTS.md are in the research directory. Candidate output freeze SHA-256 is bb2fe1ad094ec157ea43393179ee9b7e0f73c586658688879ae09d1dcb9089c6. Local benchmark-record gate is blocked by 3,186 errors across 172 historical records unavailable in the sparse checkout; both new records were CLI-closed and schema-checked in an isolated root.

## Next steps
1. Commit the report, ledger, two closed benchmark records and raw files. Run `python3 tools/prepush_research_gate.py --base upstream/main` and `python3 tools/pcc/pcc.py lint-prose research/prime_m6_conic_residual_20261222/*.md`.
2. Push to upstream branch with a documented local sparse-checkout benchrec bypass; update PR #3331. Check CI and mark ready only when gates pass.

## Runs in flight
none; the invalid pilot and valid 16-jump rho run have finished. The measured record is benchmarks/records/20261222T1733Z-conic-residual-r2-20261222.json.

## Stop and success conditions
Stop solver plumbing if `(cost_per_trial / p_rel) * B` does not trend below r^(1/2), or the exact identity already rules it out. A positive claim requires a full cold solver, independent logarithm checks, rank, sparse LA, descent, memory and matched rho, none of which this screen presupposes. For a negative, preserve exact failure term and full raw accounting.

## Open questions
Whether conic construction admits any nontrivial shared-work batching beyond this one-residual-per-trial design is left open; do not claim a general lower bound on all conic methods.
