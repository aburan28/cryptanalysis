# Experiment X — Graeffe membership identity (in flight: cryptanalysis#2884)

**Lane:** in flight · **Status:** in flight · **Repository:** isogeny-labs/cryptanalysis · **Directory:** `research/prime_field_graeffe_membership_20261217/`
**Origin:** wave 3
**Depends on:** #2884

## Question
See PR #2884.

## Mechanism
See PR.

## Instances (frozen before any measurement)
See PR.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- (see PR)

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- (see PR)

## Decision rule
pending

## Cost and tools
Cost: n/a · Tools: n/a

## Lean obligation
n/a

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
