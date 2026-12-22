## Goal
Test a rational 2-isogeny quotient as an explicit six-summand decomposition filter.

## Lead / hypothesis
A degree-two image may merge enough triple keys to reduce lookup cost; torsion recovery may erase that gain.

## Spec
Frozen in research/prime_m6_isogeny_quotient_20261222/{PROTOCOL.md,PANEL.json,SEEDS.json}, pushed as 6d4c5af45b.

## State
Draft PR #3245 open. Conductor T-14070 claimed. No benchmark outcomes yet.

## Next steps
Implement minimal Rust arithmetic and support/query gate, independently replay, benchmark record, report and negative ledger, run checks, push PR.

## Runs in flight
None.

## Stop and success conditions
Stop before solver plumbing unless cold relation cost can trend below r^1/2 with exact useful rows and full accounting.
