# Experiment B4-GAP — The t >= 2 joint equidistribution gap behind the low-degree-query bound (B4 remainder)

**Lane:** atlas (desk) · **Status:** desk · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_b4_joint_equidistribution_20261217/`
**Origin:** crypto research/b4_low_degree_query_bound_20261213: only local-work charging captures the full-rank attack; it is blocked on joint character sums for adaptively chosen tuples ((a_i + b_i k)P).
**Depends on:** crypto#8098.

## Question
Can Kohel-Shparlinski-type bounds be extended to t >= 2 adaptively chosen tuples, or is there a counterexample?

## Mechanism
Desk: state the bound; test the t = 2 case numerically on toy curves for the needed uniformity; attempt partial results.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: partial results only.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a counterexample tuple family.

## Decision rule
Desk.

## Cost and tools
Cost: Desk. · Tools: Rust for the numeric check.

## Lean obligation
statement only.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
