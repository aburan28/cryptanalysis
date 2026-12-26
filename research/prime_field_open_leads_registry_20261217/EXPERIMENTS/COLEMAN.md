# Experiment COLEMAN — Coleman integrals versus the E^nat cocycle coordinates (IDEA-20261109-e2592b); needs Sage

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_coleman_enat_20261217/`
**Origin:** Atlas: Claim A needs Sage's p-adic Coleman integration.
**Depends on:** none.

## Question
Do Coleman integrals from O equal the E^nat cocycle coordinates c_nat?

## Mechanism
Six prime-order curves 10^3 < p < 10^4; compare c_nat (plain Python/Rust) with Sage Coleman integrals at precision p^6.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: agreement to p^6.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- disagreement.

## Decision rule
Closure or lead.

## Cost and tools
Cost: Blocked on tool. · Tools: BLOCKED: Sage.

## Lean obligation
none.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
