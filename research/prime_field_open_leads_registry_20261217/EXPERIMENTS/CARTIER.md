# Experiment CARTIER — Cartier defect of the third-kind form vs the zeta function (IDEA-20261109-0b50ea); needs Sage

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_cartier_defect_20261217/`
**Origin:** Atlas: neither prediction run; needs Sage's Cartier operator.
**Depends on:** none.

## Question
Is delta(kP) a function of the curve's zeta only, and is the interpolation degree of k -> delta(kP) generic (>= N-3)?

## Mechanism
delta(P) via C(f dx) = (d^{p-1} f / dx^{p-1})^{1/p} dx on E; affine fit of delta against c(P); interpolation degree.

## Instances (frozen before any measurement)
20 prime-order curves p <= 2^12 (half j = 0).
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: interpolation degree >= N-3 (generic).

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- degree <= N/2 (a lead).

## Decision rule
Closure or lead.

## Cost and tools
Cost: Blocked on tool. · Tools: BLOCKED: Sage (Cartier operator).

## Lean obligation
none until run.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
