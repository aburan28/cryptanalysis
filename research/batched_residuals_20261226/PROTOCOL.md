# Montgomery-batched candidate residuals: protocol v1

Date: 2026-12-26. Branch: `research/batched-residuals-20261226`, stacked on PR #3626.
Public synthetic prime-field curves only; `docs/ACTIVE.md` untouched. All results are
`[pcc:unverified]`.

## Question

Can one Montgomery batch inversion per walk state replace the B independent denominator inversions
used to evaluate `R-P_i` for every factor-base point, while preserving identical residuals, rank,
relations, and target recovery?

This is known constant-factor engineering. No novelty, asymptotic, wall-time, or sub-rho claim is
preregistered.

## Frozen arms

- **D0/P8:** corrected full-replay baselines from PR #3590 with independent residual evaluation.
- **D0B/P8B:** identical streams and independent replay, but compute all `R-P_i` for one walk state
  using Montgomery prefix products and one inverse for the nonzero denominators.

For each nonzero denominator `d_i=x(R)-x(P_i)`, evaluate
`lambda_i=(y(R)-y(P_i))/d_i`, `x_i=lambda_i^2-x(R)-x(P_i)`, and
`y_i=lambda_i(x(R)-x_i)-y(R)`. Handle infinity and equal-abscissa cases through the existing
`sub_point` path. Every field operation and every filter step must be charged.

The candidate arm must produce byte-identical replay documents and identical rank/recovery semantics
to the baseline. Independent replay work must be identical; only candidate-generation work may change.
The planted scalar remains in evaluator custody.

## Controls and required identities

Differential controls must compare every residual with the existing `sub_point` implementation,
including infinity, equal points, inverse points, repeated base points, and all nonzero scalars on a
small control subgroup. Require at most one inverse per batch and exact denominator products.

D0/P8 must exactly reproduce corrected producer, independent replay, and total counters from analysis
SHA-256 `54d0dcd76c7ad2763875872f63abb69c0ceb41245c4135a3ec2a9fc95a8c8f31`.
D0B/P8B must have byte-identical replay documents and identical independent replay work, but their
producer work is allowed to differ. Any point, verdict, or recovery mismatch suppresses comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, B=ceil(r^(1/3)), L=ceil(B^1.10),
inversion weight 16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots.
Every cell needs two clean invocations, raw mathematical stdout/replay equality, rank B+1, correct
coordinate-only target, complete full relation/partial/extra/target replay, nonzero exact work, and
total complete work <=100,000,000. CPU cap 120 seconds and memory cap 2 GiB per process.

Admission requires exact corrected full replay in every arm. Report all cap-censored rows and any
transition separately.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0B/D0 and P8B/P8 on
identical admitted cells. Report producer/replay/total work, batch count and inverse count, other
field-op counters, saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests,
and matched aggregate ratios. A lower median and aggregate with exact correctness is a toy
engineering reduction only. Finite fits cannot establish asymptotic or sub-rho behavior.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/batched-residuals-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review.
Package the result in `isogeny-labs/artifacts` with a scoped verifier.

## Sources checked

- Corrected replay-accounting study at `6d77baefd4`, independent full-panel audit, and analysis
  `54d0dcd76c7ad2763875872f63abb69c0ceb41245c4135a3ec2a9fc95a8c8f31`.
- Atlas `LEAD-RHO-batched-inversion-shared-pm`: Montgomery simultaneous inversion is `closed_known`
  with a Lean proof; no novelty is claimed for applying it to residual candidates.
- The research-KB CLI had no executable; no prior-art absence is inferred from that tool failure.

## Pre-ladder gate

Run differential arithmetic controls and a 12-bit four-arm smoke. Independent review must verify the
batch formulas, exceptional cases, exact counter coverage, and baseline reproduction before the full
96-cell ladder. Do not infer outcomes from operation-count estimates alone.

## Pre-outcome instrumentation amendment

The report includes `candidate_batches`, incremented once for each non-infinity walk state sent to
`sub_points_batch`; it is zero in D0/P8. The one-inverse bound applies to the shared nonzero-denominator
batch. Equal-abscissa exceptional cases remain on the existing `sub_point` path, so subtraction of an
inverse point can additionally perform the existing affine doubling inversion. The differential control
therefore allows one shared inverse plus one for each such doubling exception and checks exact points for
every scalar on the control subgroup. This amendment adds diagnostics only and changes no arm, cap,
admission rule, or endpoint.
