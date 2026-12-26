# Resume: bounded-height modular chord-slope six-sum screen

## Goal
Test whether rational-height chord slopes yield an explicit cold six-summand decomposition routine below r^(1/2) on general ordinary prime-field curves, toward the active r^(1/3+o(1)) single-target ECDLP objective.

## Lead / hypothesis
Enumerate modular slopes a/b of bounded rational height, recover full-point factor-base chord pairs by quadratic root solving, then combine a selected pair and one base point with an explicit three-sum table. The frozen run finds the setup and relation-yield tradeoff negative for this matcher. Workspace PR #354 remains the objective baseline.

## Spec
Frozen protocol research/prime_m6_slope_height_20261221/PROTOCOL.md and SEEDS.json at commit 2260f06f53, draft PR #3236. Four public ordinary prime-order toy curves, two height cutoffs each, 128 uniform sources per curve paired across arms. FactorDB p/r status P checked 2026-12-21 UTC. No end-to-end performance claim is made.

## State
Conductor cryptanalysis task T-647, epoch 2 claimed with scopes, check clear. Its configured repository is aburan28/cryptanalysis, so link-pr rejected the isogeny-labs PR URL. Worktree /Users/adamburan/.codex/worktrees/prime-m6-slope-height/cryptanalysis, branch research/prime-m6-slope-height-20261221, PR #3236. Frozen run 20261221T2257Z-prime-m6-slope-height is measured and closed; raw CSV and stderr, report, negative ledger, diagram and inspected two-page PDF are in research/prime_m6_slope_height_20261221. Rust -D warnings build and 3/3 tests pass; all eight runtime direct-pair and six-sum exact support replay assertions pass. Largest-rung H=32 and H=100 each select one pair and support 715/999377; setup rises 753949 to 6910598 Fp M/S/A. Exact matcher lower bound Omega(N^3+r/N^2), optimized exponent at least 3/5. Peak process RSS 3145728 bytes. New record is closed and progress regenerated. No cold log/rho claim.

## Next steps
In this worktree: run pcc prose lint, pre-push research gate, benchrec progress check and full gate; record any base-only historical gate failure. Recheck FactorDB before final report. Commit raw files, report, visuals, benchrec record/progress and active line. Push PR #3236, update its body with exact evidence, mark ready and enable auto-merge. Follow at scheduled repository cadence. The next research cycle must test a different algebraic elimination mechanism that avoids the explicit three-sum/probe floor.

## Runs in flight
none

## Stop and success conditions
This component failed the frozen sub-square-root gate; it is a scoped negative, not a general ECDLP impossibility. The global r^(1/3+o(1)) cold single-target objective remains open. Any future positive component needs independently verified natural arbitrary-target cold log recoveries alongside matched rho before an end-to-end performance claim.

## Open questions
Full historical benchrec gate is red on missing base artifacts in sparse worktrees; validate this run's closed receipt and raw files. Checked Sage launcher is absent on this host, but the Rust direct-pair and multiset support replay passed. S3 upload lacks AWS credentials; small raw files are committed for CI upload.
