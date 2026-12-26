# Experiment L1E — Decoder ladder at the operational arity, including the structured 3-SUM/FFT decoder (L1 arm e)

**Lane:** atlas · **Status:** runnable · **Repository:** isogeny-labs/crypto · **Directory:** `research/prime_field_l1e_decoder_ladder_20261217/`
**Origin:** L1: 'five decoders on the same targets ... (e) the algebraic shortcut that could void the k-SUM picture - FFT convolution over Z/N and the known structured-3SUM algorithms. Close: every decoder >= 10x the benchmark at every size and the charged per-attempt cost exponent c >= (m-1)/2.'
**Depends on:** S4 (arm d).

## Question
Does any exact m = 3 / m = 4 decoder reach the benchmark T_D <= N^((m-2)/(2m))/m!, and what is its charged per-attempt exponent c?

## Mechanism
Decoders: (a) enumerate B^{m-1}; (b) pair-table MITM; (c) msolve F4 on the QRS system; (d) CDCL (S4 arm B); (e) FFT convolution over Z/N of the FB indicator, then a lookup per target (count the one-off N log N against the number of targets served); charged with every group and field op.

## Instances (frozen before any measurement)
m = 3 at B = p^{1/3}, m = 4 at B = p^{1/4}, p in {100003, 131071, 199999}.
Ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (smallest `b`, `n != p`, `j != 0, 1728`) at the toy primes of the merged studies (`p in {1279, 2017, 3329, 8191, 12289, 65537, 262147}` as the cell needs); frozen `SEEDS.json` (experiment-seeds/v1) before any measurement; 10 seeds per cell unless stated; every arm compared on identical targets and factor bases.

## Arms
as listed.

## Metrics
T_D / T_benchmark; fitted c.

## Pre-registered predictions
- P1: every decoder >= 10x the benchmark at both arities; P2: c >= (m-1)/2 for all decoders.

## Falsifiers (a fired falsifier is a lead, not a failure; say so and stop)
- a decoder with c < (m-1)/2 at two sizes.

## Decision rule
Closure of L1 (the benchmark is unreachable by known decoders) or a lead.

## Cost and tools
Cost: <= 3 CPU-h. · Tools: Rust; msolve; cadical.

## Lean obligation
`FftDecoder.lean`: the cyclic convolution of the indicator of V with itself counts, at each group element s, the number of ordered pairs in V x V summing to s (exact counting identity over Z/N).

## Standing and rules
Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted without a coordinate-input evaluator; data files over the policy threshold go to `isogeny-labs/artifacts` (S3 is not relied on); Rust only; cost unit charged in the same binary for candidate and reference (group ops, and field mul/inv separately); 1 thread, `taskset` off CPUs 0-3/32-35, < 4 GB RSS.
Retrospective/exploratory if protocol and results are first published together; every timeout and censored cell is retained.
