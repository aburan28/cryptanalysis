# Experiment TORSOR-DECK — Torsor/deck period: a rational target-compatible section of a nontrivial cover, or its obstruction (LEAD-EXO-torsor-deck-period)

**Lane:** atlas · **Status:** desk · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_torsor_deck_period_20261217/`
**Origin:** Atlas: 'only the 2-descent bit; five cheap selectors show 0 strong cells over 20 curves; the only homomorphic selector is Legendre(y); construct a rational target-compatible section of a nontrivial cover on paper; no cheap compute test exists.'
**Depends on:** none.

## Question
Is there a nontrivial cover of E (over Q or F_p(t)) with a rational section compatible with every target, i.e. a homomorphic selector beyond Legendre(y)?

## Mechanism
Desk proof: sections of the k-torsion torsor E/H_k correspond to homomorphisms E(F_p) -> E/H_k (F_p-points), classified by the k-torsion structure of E(F_p); for prime order N coprime to k the only sections are the trivial one and those factoring through the 2-descent bit when k = 2.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: no such section exists for k >= 3 (a closure of the lead).

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- an explicit section.

## Decision rule
Desk closure.

## Cost and tools
Cost: Desk. · Tools: none.

## Lean obligation
`TorsorDeck.lean`: for a group homomorphism from a group of prime order N to a group of order dividing k with gcd(N, k) = 1, the homomorphism is trivial (Lagrange); axioms audit.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
