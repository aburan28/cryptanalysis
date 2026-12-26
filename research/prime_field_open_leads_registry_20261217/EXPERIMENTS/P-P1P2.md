# Experiment P-P1P2 — Kummer penultimate quotient law and free-extension lift, k = 15-18 (LEAD-P-P1, LEAD-P-P2); GPU lane

**Lane:** atlas (blocked) · **Status:** blocked · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_kummer_penultimate_quotient_20261217/`
**Origin:** Atlas: 'Stage 2: direct D = 6 closure at k = 15 (predicted q = 167,665) on a rented H200-class GPU (about 6 GPU-hours).' The local RTX PRO 6000 (96 GB) is fully occupied by other sessions.
**Depends on:** the Kummer tower lane (other session).

## Question
Does the predicted penultimate-quotient count q = 167,665 hold at k = 15, and does the free-extension lift reproduce V_6(15) from V_6(14)?

## Mechanism
The lab's CUDA closure code (research/pkm_tower_m8_* / two_sylow_search) on a free GPU; hash the bases; compare.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: q matches.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- q differs.

## Decision rule
Instrument result.

## Cost and tools
Cost: ~6 GPU-h. · Tools: BLOCKED: a free H200-class GPU (local GPUs busy).

## Lean obligation
none.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
