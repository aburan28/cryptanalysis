# Experiment SHA2 — Phantom points of Sha[2] (IDEA-20261109-d448ce); needs mwrank/PARI

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_sha2_phantom_points_20261217/`
**Origin:** Atlas: minimal test needs mwrank second descent and Hensel lifting of quartic points.
**Depends on:** cryptanalysis#2592 lane 9a.

## Question
Do everywhere-locally-soluble quartics of rank-3 lifts of 571a1 yield usable points at good primes p < 10^5?

## Mechanism
Run mwrank/PARI second descent; reduce the quartics at good primes; test relation liftability.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: no new independent lift (consistent with #2592 lane 9a: every lift relation is a mod-p line alias).

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a non-alias relation.

## Decision rule
Closure or lead.

## Cost and tools
Cost: Blocked on tool. · Tools: BLOCKED: PARI/GP with mwrank.

## Lean obligation
none.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
