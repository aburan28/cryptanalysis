# Pre-registration: Picard plane-quartic fold scaling (2026-12-09)

Study ID: `picard-fold-scaling-20261209`.
Status before measurement: frozen protocol; no pilot, fresh-seed run, or
outcome has been observed for this study. All results are `[pcc:unverified]`.

## Question and scope

How does the already-implemented order-3 automorphism fold change measured
scaling relative to the matched unfolded index-calculus pipeline on
Picard curves `y^3 = x^4 + a`? These are smooth genus-3 plane quartics
`Y^3 Z = X^4 + a Z^4`. This is a held-out scaling validation of the landed
`--no-fold` switch, not a new algorithm, a prime-field ECDLP transfer, or a
comparison against Pollard rho. Only public synthetic Jacobi-sum instances are
used.

## Frozen source and matched arms

- Repository branch: `research/genus3-cover-obstruction-20261209` (the
  registered genus-3 cover thread; follow-up to merged PR #2570); the exact
  source commit and binary SHA-256 are recorded by the harness before runs.
- Binary: release `ca-ic`, single process, no explicit worker parallelism.
- Arm F: `hec run --model picard --source jacobi --json` (default fold).
- Arm N: the same command with `--no-fold`.
- Both arms use the identical curve seed, run seed, planted instance and
  public inputs. The fold deliberately changes the relation stream and
  matrix by quotienting place orbits; all production costs remain included.
- No rho run is part of the timing comparison. No timeout exclusion, seed
  replacement, or post-hoc size selection is allowed.

## Sizes, independent seeds, and repetitions

Requested subgroup lower bounds: `18, 21, 24, 27` bits; the CLI upper bound
stays `56` as in the historical baseline. Three independent cells per size,
with replicate IDs `r0, r1, r2`. Five timing repetitions per arm and cell.
A repetition reuses the cell's frozen inputs and seeds: it measures runtime
noise and is not an independent mathematical replicate.

Master seed (32-byte hexadecimal, domain-separated public deterministic
seed): `MASTER_SEED_HEX` in `seeds.json`, generated as
`SHA256("isogeny-labs/picard-fold-scaling-20261209/master/v1")`.
For `stream in {curve, run}`, the unsigned 64-bit seed is the first eight
bytes, big-endian, of

```
SHA256(master_seed_bytes || "picard-fold-scaling-20261209/v1\0" ||
       stream || "\0" || requested_nbits || "/" || replicate_id)
```

reduced modulo `2^63` to keep CLI and JSON representations unambiguous.
The curve/instance stream is passed as `--seed`; the relation stream as
`--run-seed`. Both are shared by F and N. The complete derived panel and
duplicate check are frozen in `seeds.json`; `StdRng` is the repository's
pinned Rust `rand` implementation, with the lockfile and toolchain recorded
in the run environment. Python's SHA-256 is FIPS hashlib, not a PRNG.

## Schedule and environment

For each size and replicate, repetitions are counterbalanced: F then N when
`(replicate_index + repetition_index) mod 2 = 0`, otherwise N then F. Cells
run in frozen order `(18,r0..r2), (21,r0..r2), ...`; no scheduling randomness
or worker-dependent stream exists. External wall time surrounds the whole
CLI process; the engine's `seconds_total` is retained separately. Each
command has a 300-second external timeout. Failures and timeouts remain in
the raw record and are not rerun as replacements.

Record host/kernel/CPU, online CPUs, thread environment, source status,
compiler and dependency lock hashes, binary hash, exact argv, start time,
exit status, stderr, external nanoseconds and the full JSON report for every
trial. Timing is semantic-replay comparable, not bitwise comparable.

## Metrics and correctness gates

For every run require exit 0, `index_calculus.verified == true`, and the
expected fold state. Retain actual subgroup order/bits, factor-base size,
representative columns, IC group operations, linear-algebra mulmods and
seconds, engine total seconds, and external wall seconds. A/A noise is the
ratio of N-arm medians from even and odd repetition indices within each
cell; it is a timing control, not an independent sample. `[pcc:unverified]`

For each cell and arm, take the median over five repetitions for timing and
the unique deterministic value for counts. For each size, report every
seed's N/F ratio and the ratio of geometric means of the three cell
medians. Fit ordinary least squares to `log(metric)` against `log(N)` over
the four size-level geometric means, separately for F and N, for external
wall, engine total, IC group operations and LA mulmods. Report slopes,
`fold_slope - nofold_slope`, and leave-one-seed-out slope ranges as a
sensitivity analysis (not a confidence interval). A lower fitted exponent
is an observed toy-regime slope difference, not a proved asymptotic theorem;
a ratio below 1 with equal slopes is only a constant-factor effect.
`[pcc:unverified]`

## Frozen predictions and interpretation

- P1: F applies in every cell and uses approximately one third of N's
  columns; every recovered logarithm verifies. `[pcc:unverified]`
- P2: deterministic LA mulmods decrease materially at every size.
  `[pcc:unverified]`
- P3: F's external-wall and engine-total ratios are below 1 at every size,
  exceeding the within-cell A/A noise at the largest two sizes.
  `[pcc:unverified]`
- P4: the four-size fits estimate whether the historical single-size gain
  grows with N. No directional slope prediction is made; P4 is descriptive
  and cannot by itself establish an asymptotic exponent change.
  `[pcc:unverified]`

The primary answer requires all 120 mathematical runs to be present and
verified. If any fail, the report is incomplete and says so. A representative
F/N pair at 21 bits, replicate r0, is replayed after the campaign; identical
mathematical outputs and counts are required, while timings may differ.
`[pcc:unverified]`
