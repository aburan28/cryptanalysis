# Jacobian closed-relation replay: protocol v1

Date: 2026-12-26. Branch: `research/projective-replay-20261226`, stacked on PR #3600.
Public synthetic prime-field curves only; `docs/ACTIVE.md` untouched. All results are
`[pcc:unverified]`.

## Question

Charged inversions are 51.8% of D0C work and 52.4% of P8C work in the reviewed closed-replay panel.
Can Jacobian scalar multiplication eliminate those inversions in fresh closed-relation/target replay
without changing producer work, relation semantics, or target correctness?

This is an engineering comparison of known coordinate representations. No novelty, asymptotic,
wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0C/P8C:** reviewed affine closed-relation baselines from PR #3600. Rebuild base/pool and replay
  every closed relation and the target with affine counted arithmetic.
- **D0J/P8J:** identical producer streams/documents and the same admission rule, but fresh replay
  uses Jacobian double-and-add arithmetic for every closed relation and target. Test relation and
  target identities through the projective infinity representation `Z=0`; do not normalize merely
  to test infinity.

Base/pool reconstruction, every structural check, all scalar arithmetic, and every field operation
remain charged. The producer still checks every partial before graph insertion. Unclosed partials
receive no rank credit; every emitted relation and target is freshly checked before admission.

## Controls

Implement Jacobian formulas with exact counted F_p operations and differential tests against the
existing affine evaluator. Cover infinity, zero and nonzero scalars, doubling, distinct addition,
P=Q, P=-P, and all nonzero scalars on a small control subgroup. Verify that projective infinity is
exactly `Z=0` and that every replay document produces the same relation/target verdicts as affine.

Require no inverse operation in the Jacobian relation/target path; any unavoidable exceptional branch
must be reported and charged rather than hidden. D0C/P8C must exactly reproduce reviewed producer,
independent replay, and total counters from analysis SHA-256
`25bd5f0bb5791cde35e76115565128436edc8572346b5719b6a2b619dfa9996e`.
D0J/P8J must have byte-identical replay documents and componentwise identical producer work to
D0C/P8C. Any producer or verdict mismatch suppresses comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, B=ceil(r^(1/3)), L=ceil(B^1.10),
inversion weight 16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots.
Every cell needs two clean invocations, raw mathematical stdout/replay equality, rank B+1, correct
coordinate-only target, fresh replay of every closed relation and target, nonzero exact replay work,
and total complete work <=100,000,000. CPU cap 120 seconds and memory cap 2 GiB per process.
The evaluator alone holds the planted scalar.

Admission follows the reviewed closed-relation rule in both coordinate systems. Full-arm partial
replay is not part of this comparison. Report all cap-censored rows and any transition separately.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0J/D0C and P8J/P8C on
identical admitted cells. Report producer/replay/total work, inverse count, other field-op counters,
saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests, and matched aggregate
ratios. A lower median and aggregate with exact correctness is a toy engineering reduction only.
Finite fits are secondary and cannot establish asymptotic or sub-rho behavior.

Archive smoke, raw logs/rows/replay documents/manifests, all failures, and analysis under
`gs://clyde-frog/artifacts/projective-replay-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review.
Package the result in `isogeny-labs/artifacts` with a scoped verifier.

## Sources checked

- Reviewed closed-replay study at `5355ed41c8`, independent audit, and analysis
  `25bd5f0bb5791cde35e76115565128436edc8572346b5719b6a2b619dfa9996e`.
- Atlas `LEAD-RHO-batched-inversion-shared-pm`: Montgomery batch inversion is `closed_known`;
  this lane uses ordinary Jacobian formulas rather than claiming a new batching mechanism.
- The research-KB CLI had no executable; no prior-art absence is inferred from that tool failure.

## Pre-ladder gate

Run differential arithmetic controls and a 12-bit four-arm smoke. Independent review must verify the
projective formulas, infinity semantics, exact counter coverage, and baseline reproduction before
the full 96-cell ladder. Do not infer outcomes from operation-count estimates alone.
