# Resume: cryptanalysis @ codex/prime-m6-progression-blocks-20261222

## Goal
Find and verify an explicit classical cold single-target O(r^(1/3+o(1))) ECDLP routine on general ordinary E(Fp), replacing PR #354's six-summand oracle. This cycle tests a distinct compact scalar-progression factor base, then preserves either a supported gain or a scoped negative. Full goal remains open.

## Lead / hypothesis
Three short public scalar progressions make triple-sum keys into intervals, potentially compressing materialized 3+3 lookup. The counter-hypothesis is that six-sum support falls faster than enumeration cost. This mechanism differs from the prior split horizontal-line RR pencil in draft PR #3344. The exact support bound in PROTOCOL.md predicts even an ideal membership oracle needs Omega(r^(5/6)) source probes at L=Theta(r^(1/6)), so the frozen minimal screen should stop before solver plumbing.

## Spec
research/prime_m6_progression_blocks_20261222/PROTOCOL.md at commit f6565f89fb, draft PR #3345. Development p=12011,48017,192007; untouched holdout p=768013; FactorDB P check 2026-12-22T20:14:31Z. Curve choice is first full prime group order from lexicographic A=1..16,B=1..256, with FactorDB queried for every order. Bblocks=3, L=2,3,4,5; 4 coordinate-only natural targets and 256 identical SHA masks per target per curve. Paired random known-log base and cold BSGS/rho controls. Domain prime-m6-progression-blocks-v1.

## State
Conductor T-14154 claimed in this worktree, draft PR #3345. Protocol, selection, development decision, counted probes, and untouched holdout output are committed/pushed through d9f69ce370. Selection p/r pairs are 12011/12161, 48017/48163, 192007/191141, 768013/769007, all selected via FactorDB P status. Development block T/S/hits: 40/196/18, 70/364/12, 100/532/2; paired: 56/462/39, 165/2934/68, 364/12194/75. Holdout block 130/700/1 and paired 680/38036/45 in 1024 probes; raw SHA frozen in HOLDOUT_FREEZE.md. Exact ideal source-probe floor Omega(r/L)=Omega(r^(5/6)) rules out this three-block family. No control log or independent audit has run yet. Cold BSGS/rho control source committed at 077da7c572. .conductor/WORKFLOW.md absent. Worktree/PR app attachments failed due chat identity count over 100; do not retry.

## Next steps
In /Users/adamburan/.codex/worktrees/prime-m6-progression-blocks/cryptanalysis: checkpoint push and gate, then benchrec-init/run solve_controls.py; close its record with PDF/raw. Next implement independent affine audit without producer imports, directed exceptions, report/negative ledger, local gates, push PR. Track exact-head CI at repository cadence. Do not change frozen candidate outputs.

## Runs in flight
none.

## Stop and success conditions
Do not build solver plumbing if the exact or measured cost/yield gate misses cube root. For this cycle success is a validated explicit routine beating the required exponent with full cold accounting; otherwise record the exact asymptotic failure term and continue the broad goal. No synthetic oracle, planted performance target, extension field, or multi-target amortization. No finite compute budget declared.

## Open questions
Can a more general block-count schedule avoid the support collapse without returning to Theta(N^3) table size? An implicit target-adaptive representation is outside the frozen measured routine.
