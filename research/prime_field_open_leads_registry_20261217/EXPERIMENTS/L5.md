# Experiment L5 — Box transport by translation: is the small-x box stable under a group translation? (L5)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l5_box_transport_20261217/`
**Origin:** L5: 'for 200 random S compute the minimum number of F_p-intervals covering x(V + S); close if min_S c(S) >= 1/2.'
**Depends on:** none.

## Question
Is there a translation S for which the x-image of the small-x factor base is again interval-like?

## Mechanism
V = x < p^{1/3}; 200 random S; x(V + S) computed exactly; greedy interval cover (exact for the small sets); c(S) = cover/B.

## Instances (frozen before any measurement)
p = 100003, 131071, 199999.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
translations S; control: random points.

## Metrics
c(S), min and median.

## Pre-registered predictions
- P1: min_S c(S) >= 1/2.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- c(S) <= 1/10 for some S (iterate the transport and price it).

## Decision rule
Closure or lead.

## Cost and tools
Cost: < 1 CPU-h. · Tools: Rust.

## Lean obligation
`BoxTransport.lean`: the x-coordinate of P + S is a fractional-linear function of (x_P, y_P, x_S, y_S) when x_P != x_S (the addition formula), so the image of an interval under a translation is the image of an interval under a Mobius-like map composed with the sign choice; record the exact statement proved.

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
