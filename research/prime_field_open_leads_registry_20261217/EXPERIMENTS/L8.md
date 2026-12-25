# Experiment L8 — Repetition-free smooth set: density and decoder cost with and without the distinctness constraint (L8)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l8_repetition_free_20261217/`
**Origin:** L8: 'compare S_m and S_m^rep at m = 3, 4: density ratio, doubling quotient, and the cost of the cheapest decoder on each; close if ratio in [0.99, 1.01] and decoder-cost ratio in [0.9, 1.1].'
**Depends on:** none.

## Question
Does dropping the distinct-summand constraint change delta_m or T_D?

## Mechanism
Exact enumeration of S_m and S_m^rep at m = 3, 4; the cheapest decoder (MITM) run with and without the constraint.

## Instances (frozen before any measurement)
p = 100003, 131071, 199999.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
constrained vs repetition-allowed.

## Metrics
density ratio; decoder cost ratio.

## Pre-registered predictions
- P1: density ratio in [0.99, 1.01]; P2: cost ratio in [0.9, 1.1].

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- repetition-free >= 2x cheaper to decode.

## Decision rule
Closure or lead.

## Cost and tools
Cost: < 1 CPU-h. · Tools: Rust.

## Lean obligation
`RepetitionFree.lean`: |S_m^rep \ S_m| <= (number of tuples with a repeated index) = O(m^2 B^{m-1}) (a counting bound).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
