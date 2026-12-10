# Pre-registration: folded relation target on Picard plane quartics

Study ID: `picard-fold-relations-20261210`. All results are
`[pcc:unverified]`. No fresh study cell has been run.

## Hypothesis and prior corpus

The completed fold/no-fold study found that both arms collect
`unfolded_factor_base + 24` relations despite the folded matrix having about
one third as many columns. The new `--fold-relations` arm instead targets
`2 * representative_columns + 24`, with one solve round intended. The factor
two was selected on the historical 21-bit seeds 1, 2 and 3, where the reduced
arm solved in one round with 1280/1152/1152 rows. Those historical outcomes
are tuning evidence, not this study's validation. `[pcc:unverified]`

The question is whether this opt-in relation target lowers measured end-to-end
cost relative to the current default fold on fresh Picard plane-quartic
instances. Picard curves `y^3 = x^4 + a` are genus-3 plane quartics. Only
public synthetic Jacobi-sum instances are used. `[pcc:unverified]`

## Frozen arms and source

- Source branch `research/genus3-cover-obstruction-20261209`, code commit
  `179f1124e`; the exact campaign HEAD and binary SHA-256 are recorded.
- Baseline B: default fold, `hec run --model picard --source jacobi`.
- Candidate C: the same command plus `--fold-relations`.
- Both arms add `--fb-cap 30000`, use the same curve seed, run seed, planted
  instance, factor base and 300-second external timeout. The candidate alone
  changes the relation target and resulting relation stream; all production
  and solve costs are included. `[pcc:unverified]`

## Fresh seeds and schedule

Requested subgroup lower bounds are 18, 21, 24 and 27 bits, with CLI upper
bound 56. Three independent cells per size (`r0`, `r1`, `r2`) and five timing
repetitions per arm give 120 runs. Repetitions reuse frozen inputs and are not
independent mathematical replicates. `[pcc:unverified]`

The 32-byte master seed is
`SHA256("isogeny-labs/picard-fold-relations-20261210/master/v1")`.
For `stream in {curve, run}`, the unsigned 64-bit seed is the first eight
big-endian bytes of

```
SHA256(master_seed_bytes || "picard-fold-relations-20261210/v1\0" ||
       stream || "\0" || requested_nbits || "/" || replicate_id)
```

reduced modulo 2^63. Curve/instance uses `--seed`; relation generation uses
`--run-seed`. B and C share both. The complete panel and duplicate check are
in `seeds.json`. Rust `StdRng`, the dependency lock and toolchain are pinned
in the environment record. `[pcc:unverified]`

Cells run in size/replicate order. B then C when
`(replicate_index + repetition_index) mod 2 = 0`, else C then B. No scheduling
randomness or worker-dependent stream exists. External wall surrounds the
whole process; engine `seconds_total` is separate. Failures and timeouts are
retained without replacement or seed rerolls. `[pcc:unverified]`

## Metrics, fits and correctness

Require exit 0, `index_calculus.verified == true`, `matches_planted == true`,
and an applied fold in both arms. Retain actual N, relation rows and rounds,
factor-base size, LA columns and mulmods, IC group operations, engine seconds
and external seconds. A/A noise is the even/odd repetition ratio within each
baseline cell. `[pcc:unverified]`

For each cell and arm, timing uses the median of five repetitions and counts
must be identical across repetitions. Report every seed's B/C ratio and each
size's ratio of geometric means. Fit OLS to log(metric) against log(N) over
four size-level geometric means for external wall, engine total, relation
rows, IC group operations and LA mulmods. Report C minus B slopes and
leave-one-seed-out ranges as sensitivity, not confidence intervals or an
asymptotic proof. `[pcc:unverified]`

## Frozen predictions and gates

- R1: C solves in one LA round in every cell and has fewer relation rows than
  B. `[pcc:unverified]`
- R2: every recovered logarithm verifies and all deterministic counts replay.
  `[pcc:unverified]`
- R3: B/C external-wall and engine-total ratios exceed 1 at 21, 24 and 27
  bits, including every seed at 24 and 27 bits. `[pcc:unverified]`
- R4: the four-size fits describe whether the gain persists or grows. No
  directional exponent prediction is made; equal slopes with B/C above 1 are
  only a constant-factor effect. `[pcc:unverified]`

The primary result requires all 120 runs present and verified. Replay the
21-bit and 27-bit r0 B/C pairs; semantic reports and deterministic counts
must match while timings and observational checkout metadata may differ.
The campaign runs under a new benchrec record from its first process.
`[pcc:unverified]`
