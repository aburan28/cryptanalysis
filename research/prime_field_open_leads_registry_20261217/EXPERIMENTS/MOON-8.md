# Experiment MOON-8 — Unsupervised U^2-energy maximisation in a learned feature span (MOON-8 / F1)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_moon8_u2_learning_20261217/`
**Origin:** Atlas MOON-8 (unexamined): 'Native quartic-moment sketch plus power iteration at 2^20/2^32/2^48, <= 8 CPU-h, reusing the F3 controls.'
**Depends on:** #2796 and #2829 for controls.

## Question
Does a label-free maximisation of U^2 energy over a span of coordinate features (bits, cells, residues, character samples) separate the discrete-log image of a factor base from a relabelled-group null?

## Mechanism
Features phi_j(k) on the log image A = log_G(V) (unknown labels are not needed: use point coordinates through the feature map, which is label-free on the curve); compute the quartic moment matrix M = E[phi phi^T] restricted to A and run power iteration for the top U^2 direction; compare the top eigenvalue with the null from random negation-closed relabellings.

## Instances (frozen before any measurement)
p = 65537, 262147, 1047297 (16-20 bits); x-interval base at beta in {0.3, 0.5}; 40 nulls.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
feature spans: bits of x; 4x4 cells; Legendre samples; all three.

## Metrics
top U^2 eigenvalue, z vs null.

## Pre-registered predictions
- P1: |z| < 3 in every cell (consistent with the flat U^2 results of #2796).

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- |z| >= 3 on two primes.

## Decision rule
Closure or lead.

## Cost and tools
Cost: <= 8 CPU-h. · Tools: Rust.

## Lean obligation
`U2Energy.lean`: the U^2 norm squared equals the largest eigenvalue of the moment operator for a finite feature family (finite-dimensional spectral lemma in matrix form).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
