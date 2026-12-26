# Experiment L13 — Powered ML null on curve coordinates (L13)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l13_powered_ml_null_20261217/`
**Origin:** L13: '>= 10^5 labelled points per curve; gradient-boosted classifier on coordinate features; group split by isogeny class; AUC <= 0.52 closes.'
**Depends on:** #2796's MI screen as the methodological reference.

## Question
With power, does any coordinate feature set predict three-term decomposability of a point?

## Mechanism
Label 1_{S_3} by MITM for all affine points of 3 curves (>= 10^5 points each); features: x, y, cells, residues mod small primes, Legendre samples; a Rust gradient-boosted tree implementation or a simple logistic model with the same protocol; grouped CV by isogeny class; dummy control.

## Instances (frozen before any measurement)
p in {100003, 131071, 199999} (one isogeny class each).
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
feature sets; dummy.

## Metrics
held-out AUC with bootstrap CIs.

## Pre-registered predictions
- P1: AUC <= 0.52 with the 95 % CI containing 0.5 for every feature set.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- AUC >= 0.60 with a CI excluding 0.55.

## Decision rule
Closure of the ML route or a lead.

## Cost and tools
Cost: <= 4 CPU-h. · Tools: Rust (own small GBDT or logistic trainer).

## Lean obligation
none (statistical screen); state the power calculation in REPORT.md.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
