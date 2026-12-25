# Experiment CONSTR-NF — Construction normal form over the PFDR/PATH proposal list (LEAD-ICP-construction-normal-form)

**Lane:** atlas · **Status:** desk · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_construction_normal_form_20261217/`
**Origin:** Atlas: 'the 11-10 run tests only a stand-in (x-interval FB dispersion across isomorphic copies: R = 1.273, A/A 0.929; dedup 40 vs 1); compute the H-PFDR-6189d0 normal form over the PFDR/PATH proposal list; desk plus local script.'
**Depends on:** the proposal list in the atlas record.

## Question
Do the PFDR/PATH proposals coincide as constructions once isomorphism (PGL_2 on x, curve isomorphism, sign) is factored out?

## Mechanism
Desk: list every proposal's construction; compute the normal form (a-invariant, b-invariant up to the sixth-power scaling, x-map class); deduplicate; a Rust checker for the finite coincidences.

## Instances (frozen before any measurement)
— (see origin; desk or blocked lead)
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
— (see origin; desk or blocked lead)

## Metrics
— (see origin; desk or blocked lead)

## Pre-registered predictions
- P1: the list collapses to at most 3 distinct constructions.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- two proposals with distinct normal forms and distinct measured yield (then both stay).

## Decision rule
Desk result.

## Cost and tools
Cost: Desk + < 1 CPU-h check. · Tools: Rust.

## Lean obligation
`NormalForm.lean`: two short Weierstrass curves over an algebraically closed field are isomorphic iff their j-invariants coincide (state; prove only the direction used, for the scaling isomorphism).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
