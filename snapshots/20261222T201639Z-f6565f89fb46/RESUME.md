# Resume: cryptanalysis @ codex/prime-m6-progression-blocks-20261222

## Goal
Find and verify an explicit classical cold single-target O(r^(1/3+o(1))) ECDLP routine on general ordinary E(Fp), replacing PR #354's six-summand oracle. This cycle tests a distinct compact scalar-progression factor base, then preserves either a supported gain or a scoped negative. Full goal remains open.

## Lead / hypothesis
Three short public scalar progressions make triple-sum keys into intervals, potentially compressing materialized 3+3 lookup. The counter-hypothesis is that six-sum support falls faster than enumeration cost. This mechanism differs from the prior split horizontal-line RR pencil in draft PR #3344. The exact support bound in PROTOCOL.md predicts even an ideal membership oracle needs Omega(r^(5/6)) source probes at L=Theta(r^(1/6)), so the frozen minimal screen should stop before solver plumbing.

## Spec
research/prime_m6_progression_blocks_20261222/PROTOCOL.md at commit f6565f89fb, draft PR #3345. Development p=12011,48017,192007; untouched holdout p=768013; FactorDB P check 2026-12-22T20:14:31Z. Curve choice is first full prime group order from lexicographic A=1..16,B=1..256, with FactorDB queried for every order. Bblocks=3, L=2,3,4,5; 4 coordinate-only natural targets and 256 identical SHA masks per target per curve. Paired random known-log base and cold BSGS/rho controls. Domain prime-m6-progression-blocks-v1.

## State
Conductor T-14154 claimed, task branch off upstream/main 459465ca8c. Tracking line and frozen protocol committed/pushed; draft PR https://github.com/isogeny-labs/cryptanalysis/pull/3345 at f6565f89fb. No curve-selection or candidate outcomes yet. .conductor/WORKFLOW.md is absent in this sparse checkout and upstream main. Worktree/PR attachment failed due chat identity count over 100; do not retry.

## Next steps
In /Users/adamburan/.codex/worktrees/prime-m6-progression-blocks/cryptanalysis: implement selection-only source under research/prime_m6_progression_blocks_20261222; commit/push source. Before run execute CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push and scripts/checkpoint.sh gate. Use benchrec for each executed run, freeze selection manifest before probe, do development then committed decision then untouched holdout. Run cold controls and independent replay, report/PDF/SVG, close records, local gates, push and update PR. Track exact-head CI at repository cadence.

## Runs in flight
none.

## Stop and success conditions
Do not build solver plumbing if the exact or measured cost/yield gate misses cube root. For this cycle success is a validated explicit routine beating the required exponent with full cold accounting; otherwise record the exact asymptotic failure term and continue the broad goal. No synthetic oracle, planted performance target, extension field, or multi-target amortization. No finite compute budget declared.

## Open questions
Can a more general block-count schedule avoid the support collapse without returning to Theta(N^3) table size? An implicit target-adaptive representation is outside the frozen measured routine.
