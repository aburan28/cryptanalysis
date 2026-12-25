# Experiment ROOTNO — Root number of the lifted curve as a bit of k (IDEA-20261109-d9715b); needs PARI ellrootno

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_root_number_bit_20261217/`
**Origin:** Atlas: 'needs PARI ellrootno on about 6N lifted curves.'
**Depends on:** none.

## Question
Does the root number of the curve through prescribed lifts of G, Q = kP distinguish k (a bit of k)?

## Mechanism
Three primes in [2^12, 2^14]; lift E~_{P,kP} for all k plus the representative; root numbers via PARI; test independence from k.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: root number independent of k beyond the constant.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a k-dependent bit.

## Decision rule
Closure or lead.

## Cost and tools
Cost: Blocked on tool (6N curve computations: heavy). · Tools: BLOCKED: PARI/GP (ellrootno).

## Lean obligation
none.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
