# Experiment L12 — Level-structure congruence test for decomposability (L12)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l12_level_structure_20261217/`
**Origin:** L12: 'classify R by its mod-N_div torsion pattern of the lift; chi-square test of independence from 1_{S_3} with Bonferroni.'
**Depends on:** none.

## Question
Is decomposability independent of the mod-N_div (N_div = 3, 5, 7) reduction type of the lifted pair (E, R)?

## Mechanism
Lift E and R to Q; compute the reduction type of R modulo N_div (which N_div-torsion coset the reduction lands in, via the division polynomial values); chi-square vs 1_{S_3}; Bonferroni over classes.

## Instances (frozen before any measurement)
p = 100003, 131071; N_div in {3, 5, 7}.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
per N_div.

## Metrics
chi-square p-values (Bonferroni).

## Pre-registered predictions
- P1: no class deviates at corrected p < 0.01.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a deviation replicating on a second curve.

## Decision rule
Closure or lead.

## Cost and tools
Cost: < 1 CPU-h. · Tools: Rust.

## Lean obligation
`LevelStructure.lean`: the N-division polynomial vanishes at x(R) exactly when N R = O (for N = 3: the standard cubic identity).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
