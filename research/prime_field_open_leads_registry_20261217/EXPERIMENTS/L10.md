# Experiment L10 — Decoder transport across curve models and across an isogeny class (L10)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l10_decoder_transport_20261217/`
**Origin:** L10: 'fix S_m; run the incumbent decoder in short Weierstrass, Edwards and Montgomery coordinates, and on three curves in one isogeny class; measure charged T_D ratios; close if every ratio in [0.9, 1.1].'
**Depends on:** none.

## Question
Does the presentation (model or isogenous curve) change the charged decomposition cost at fixed smooth set?

## Mechanism
Incumbent m = 3 MITM decoder; three models; three 2-isogenous curves at p = 131071 and 262147; identical targets transported by the isogeny.

## Instances (frozen before any measurement)
p = 131071, 262147.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
models x isogeny class.

## Metrics
T_D ratios.

## Pre-registered predictions
- P1: ratios in [0.9, 1.1].

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a model >= 2x cheaper end-to-end.

## Decision rule
Closure or lead.

## Cost and tools
Cost: < 2 CPU-h. · Tools: Rust.

## Lean obligation
`DecoderTransport.lean`: Edwards and short Weierstrass addition laws agree under the standard birational map for one addition (state and prove for affine points away from the exceptional set).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
