# Experiment SUBEXP1-A — Conjecture A-prime: straight-line-program complexity in place of geometric degree (SUBEXP-1 remainder)

**Lane:** atlas (desk) · **Status:** desk · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_subexp1_conjecture_aprime_20261217/`
**Origin:** crypto research/subexp_vanishing_morphism_20261213 closes Lemma A with deg(f) < N/2; maps built from Frobenius (degree >= p) are not covered.
**Depends on:** crypto research/subexp_vanishing_morphism_20261213.

## Question
Does the vanishing-morphism bound hold with SLP complexity (T operations over F_p, Frobenius free) in place of degree?

## Mechanism
Desk: formulate the statement over SLPs with Frobenius gates; test the smallest cases (anomaly maps) in Rust; attempt the proof or name the obstruction.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: holds with bound N/2 replaced by O(T) for T < N^{1/2}/log N (a conjecture, not a claim).

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- an SLP of complexity o(N) that is additive on E(F_p) without being a homomorphism (that would be an attack primitive).

## Decision rule
Desk.

## Cost and tools
Cost: Desk. · Tools: none.

## Lean obligation
statement only.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
