# Resume: bounded-height modular chord-slope six-sum screen

## Goal
Test whether rational-height representatives of chord slopes give an explicit cold six-summand decomposition routine with cost below r^(1/2) on general ordinary prime-field curves, toward the active r^(1/3+o(1)) single-target ECDLP goal.

## Lead / hypothesis
Enumerate modular slopes a/b with small rational height, intersect their lines through low-x factor-base points, retain full-point pairs, then combine one selected pair plus one base point against a precomputed three-sum table. The slope sieve may cut query probes but might lose relation yield by the same factor. Source context is workspace PR #354 and the distinct rational Xedni integral-chord study.

## Spec
Frozen protocol research/prime_m6_slope_height_20261221/PROTOCOL.md and SEEDS.json at commit 2260f06f53 on draft PR #3236. Four public ordinary prime-order toy curves, two height cutoffs each, 128 uniform sources per curve shared across arms. FactorDB p/r status P checked before work 2026-12-21 UTC. No ECDLP performance claim before cold held-out logs and matched rho.

## State
Conductor cryptanalysis task T-647 claimed; check clear. Its configured repository is aburan28/cryptanalysis, so link-pr rejected the isogeny-labs PR URL. Worktree /Users/adamburan/.codex/worktrees/prime-m6-slope-height/cryptanalysis, branch research/prime-m6-slope-height-20261221, draft PR #3236. Rust source and thin example are uncommitted; direct rustc -D warnings build and 3/3 unit tests pass. No benchmark outcomes yet. Sparse checkout is necessary for disk space.

## Next steps
Commit and push Rust source and this resume state. Run scripts/checkpoint.sh push and gate before any benchmark. Initialize a benchrec record, run the Rust example under benchrec, retain stdout/stderr and peak RSS, audit exact support and pair replay. Derive the cold cost/yield bound, write a negative-results ledger, visual report and PDF. Close benchmark records, run prose/research/progress gates, push PR and mark ready if checked.

## Runs in flight
none

## Stop and success conditions
The component gate is a justified exponent strictly below 1/2 with full setup, failed probes, roots and memory charged. If it fails, stop before solver plumbing and keep the global cube-root goal open. No toy exponent extrapolation. A positive component must still pass a separately frozen cold held-out ECDLP and same-target rho trial before a performance claim.

## Open questions
Whether any selected pairs survive the two frozen height cutoffs; zeros are censored at the finite-panel level. Checked Sage launcher is absent on this host; Rust direct-pair and six-sum replay will be used.
