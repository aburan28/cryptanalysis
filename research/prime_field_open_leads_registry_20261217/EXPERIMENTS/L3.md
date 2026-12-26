# Experiment L3 — Measured compression budget of the smooth set (L3)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l3_compression_budget_20261217/`
**Origin:** L3 of research/smoothness_representation_leads_20261210: 'a sound label may compress by at most m!; is the true budget m!, smaller, or larger?'
**Depends on:** none.

## Question
For random hash labels h: G -> [L], what is the largest L at which two distinct smooth points collide with probability <= 1 %, and is the budget within [1, m!] of Corollary 1.2?

## Mechanism
Enumerate S_3 and S_4 on toy curves; for L in {N/2, ..., N/256} measure the collision rate on S_m and on its complement; report the largest admissible L.

## Instances (frozen before any measurement)
p = 100003, 131071; m = 3, 4.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
random labels.

## Metrics
budget ratio L_max / (N/m!).

## Pre-registered predictions
- P1: ratio within [1, m!].

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- budget exceeds m! by >= 2x (a symmetry compresses S_m: name it).

## Decision rule
Closure of L3 or a lead.

## Cost and tools
Cost: < 1 CPU-h. · Tools: Rust.

## Lean obligation
`CompressionBudget.lean`: the pigeonhole bound behind Corollary 1.2 (a label that decides membership and recovers the witness needs at least log(N/m!) bits).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
