# Fixed-window repeated-base replay: protocol v1

Date: 2026-12-26. Branch: `research/windowed-replay-20261226`, stacked on PR #3610.
Public synthetic prime-field curves only; `docs/ACTIVE.md` untouched. All results are
`[pcc:unverified]`.

## Question

Can width-4 precomputed tables for the repeatedly used generator G and target Q reduce fresh
closed-relation/target replay work beyond binary Jacobian double-and-add?

This is an engineering comparison of a known repeated-base technique. No novelty, asymptotic,
wall-time, or sub-rho claim is preregistered.

## Frozen arms

- **D0J/P8J:** reviewed binary Jacobian baselines from PR #3610.
- **D0W/P8W:** identical producer streams/documents, with width-4 tables `[0]P,[1]P,...,[15]P`
  built once each for G and Q per replay document. Process scalar nibbles from most to least
  significant, applying four Jacobian doublings followed by the table entry for each digit.

Build both tables exactly once per document and charge every table addition and all setup work.
Other relation coefficients use the reviewed binary Jacobian path. Target recovery reuses the G
table. No scalar information beyond public relation coefficients and the recovered candidate is used.

Both modes preserve closed-relation admission: every emitted relation and target is freshly checked,
unclosed partials receive no rank credit, and producer-side partial checks remain mandatory.
Projective infinity is `Z=0`; no normalization is needed for the identity test.

## Controls and required identities

Differential controls must cover every scalar on the 12-bit subgroup, zero, infinity, P=Q, P=-P,
window boundaries, replay mutation, and target recovery. Require zero replay inversions in both
modes and exact verdict parity on every document.

D0J/P8J must exactly reproduce reviewed producer, independent replay, and total counters from
analysis SHA-256 `ee46e8fc012288b0c687b3371308b9e583544eb25b413a1b69c42205fc5b8307`.
D0W/P8W must have byte-identical replay documents and componentwise identical producer work to
D0J/P8J. Record table-construction counts separately. Any producer or verdict mismatch suppresses
all comparisons.

## Panel and admission

Use bits 12/14/16/18/20/22/24/26, seeds 11/23/37, B=ceil(r^(1/3)), L=ceil(B^1.10),
inversion weight 16 and sensitivities 0/32. Four arms give 96 cells and 192 invocation slots.
Every cell needs two clean invocations, raw mathematical stdout/replay equality, rank B+1, correct
coordinate-only target, fresh replay of every closed relation and target, nonzero exact replay work,
and total complete work <=100,000,000. CPU cap 120 seconds and memory cap 2 GiB per process.
The evaluator alone holds the planted scalar.

Admission follows the reviewed closed-relation rule. Report all cap-censored rows and transitions.

## Analysis and evidence

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0W/D0J and P8W/P8J
on identical admitted cells. Report producer/replay/total work, table setup, inverse count, other
field-op counters, saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests,
and matched aggregate ratios. A lower median and aggregate with exact correctness is a toy
engineering reduction only. Finite fits cannot establish asymptotic or sub-rho behavior.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/windowed-replay-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review.
Package the result in `isogeny-labs/artifacts` with a scoped verifier.

## Sources checked

- Reviewed Jacobian study at `fab9d9b3d9`, independent audit, and analysis
  `ee46e8fc012288b0c687b3371308b9e583544eb25b413a1b69c42205fc5b8307`.
- Atlas `LEAD-ICP-prime-ic-constant-engineering`: fixed-window repeated-base generation is
  established engineering with measured gains and losses by pair; this lane makes no novelty claim.
- The research-KB CLI had no executable; no prior-art absence is inferred from that tool failure.

## Pre-ladder gate

Run full-subgroup differential controls and a 12-bit four-arm smoke. Independent review must verify
window decomposition, table setup accounting, infinity semantics, exact counter coverage, and
baseline reproduction before the full 96-cell ladder. Do not infer outcomes from estimates alone.
