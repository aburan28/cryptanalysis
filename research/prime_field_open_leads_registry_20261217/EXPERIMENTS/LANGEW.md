# Experiment LANGEW — Lange-Winterhof (COCOON 2002, LNCS 2387 pp. 137 ff.): record the theorem statement and scope

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_lange_winterhof_statement_20261217/`
**Origin:** Two atlas records blocked on the unread paper (LEAD-EXO-lange-winterhof-interpolation, LEAD-EXO-invertible-hint-subset).
**Depends on:** none.

## Question
What exactly do the Lange-Winterhof theorems give for interpolation with invertible hints, and does any prime-field IC lead fall inside their scope?

## Mechanism
Desk: obtain the paper; transcribe the statements; map the two records.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: the records are out of scope (constants only).

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- an exponent consequence inside scope.

## Decision rule
Desk.

## Cost and tools
Cost: Desk. · Tools: BLOCKED: the paper text.

## Lean obligation
none.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
