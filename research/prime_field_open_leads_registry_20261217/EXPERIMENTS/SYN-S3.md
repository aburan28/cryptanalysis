# Experiment SYN-S3 — No-wrap closedness screen: does the no-wrap ideal space stay non-closed for six presentations at D = 3, 4, 5? (LEAD-SYN-S3)

**Lane:** atlas · **Status:** runnable (build-heavy) · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_syn_s3_closedness_20261217/`
**Origin:** Atlas LEAD-SYN-S3 (unexamined): 'closure-free necessary criterion for bounded LFD: the no-wrap ideal space must stay non-closed, an evaluation-matrix kernel'; Tier 1 <= 5 CPU-h.
**Depends on:** notes: `docs/ic/factor-base-encyclopedia` section 0 for the presentations.

## Question
For the Kummer, coset, t = 0, map-image and Dickson presentations on the existing tower engine, at which depth does the no-wrap ideal space first become closed under multiplication by the variables?

## Mechanism
Using `src/cryptanalysis/f4_fp_tower.rs` (crypto) or a standalone Rust port of its rewrite rule: build the degree-D monomial multiples of the presentation's equations, compute the rank of the evaluation matrix on the closure points, and test whether the product of the no-wrap space by each variable stays inside; record the first depth of closure per presentation.

## Instances (frozen before any measurement)
p = 2683, 6571 (small, exact); D = 3, 4, 5; |V| = 2^t with t = 3, 4, 5 for Kummer/Dickson.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
six presentations.

## Metrics
closedness depth; kernel dimension.

## Pre-registered predictions
- P1: Kummer and Dickson stay non-closed through D = 5 at t = 5.
- P2: t = 0 (dense) closes at D = 4.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a tower presentation closing at D <= 3 at t = 5 (would bound its LFD low: a lead).

## Decision rule
Instrument result; a lead only via the falsifier.

## Cost and tools
Cost: <= 5 CPU-h plus the engine build (release build of crypto is ~80 min on this shared host; prefer the standalone port). · Tools: Rust; optional msolve for rank cross-checks.

## Lean obligation
`NowrapClosed.lean`: the evaluation rank equals the dimension of the space of functions of degree <= D restricted to the closure points (a standard rank/dimension lemma); keep it to finite-dimensional linear algebra over a field.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
