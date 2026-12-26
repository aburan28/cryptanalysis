# Experiment LIFT-GLOBAL — Global lift small-height selector at r = 7..9 (LEAD-TRF-global-lift-small-height, CL-A8, LEAD-EXO-global-lift-height)

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_global_lift_small_height_20261217/`
**Origin:** Atlas: 'open only in the sense of being unmeasured'; the Weierstrass path stops at r = 6; naive box-height lifts need B50 ~ p^1.7.
**Depends on:** none.

## Question
Does an explicit public small-height lift selector exist for r = 7..9 on a 24-28 bit prime-order curve, and what heights does it produce?

## Mechanism
Desk first: write the selector; then measure selected-lift heights with canonical-height machinery (needs PARI/Sage gp).

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: no selector beats box height by a factor that changes p^1.7.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- heights within the Theorem X bound (which excludes only from ~265 bits up).

## Decision rule
Desk, then blocked on tool.

## Cost and tools
Cost: Desk. · Tools: BLOCKED for the measurement: PARI/Sage (ellheight).

## Lean obligation
none.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
