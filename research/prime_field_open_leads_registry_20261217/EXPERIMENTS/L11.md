# Experiment L11 — Split-Jacobian pair representation: a mutual-information screen (L11)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l11_split_jacobian_mi_20261217/`
**Origin:** L11: 'is decomposability of P + Q visible as an l-divisibility or theta-null condition on a divisor of a (2,2)-split genus-2 Jacobian?'
**Depends on:** none.

## Question
Does I(1_{S_3}; theta-null pattern) or I(1_{S_3}; l-divisibility vector) exceed the null p99 on (2,2)-split genus-2 curves?

## Mechanism
Three genus-2 curves with split Jacobian at p ~ 10^5; Mumford representation of (P, Q) pairs; compute the two statistics per pair; section-6 estimator of the smoothness-representation note with a 200-permutation null.

## Instances (frozen before any measurement)
p in {100003, 131071, 199999}.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
theta-null pattern; 3- and 5-divisibility vectors.

## Metrics
MI in bits vs null p99.

## Pre-registered predictions
- P1: both MIs <= null p99.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- >= 0.05 bits (then build a divisor-level decoder).

## Decision rule
Closure or lead.

## Cost and tools
Cost: < 2 CPU-h. · Tools: Rust.

## Lean obligation
`SplitJacobian.lean`: the (2,2)-isogeny criterion for a genus-2 Jacobian split over a field (Richelot) in the special case of a product of elliptic curves: a divisor of the graph type induces the split; state precisely what is proved.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
