# Width-8 repeated-base replay: protocol v1

Date: 2026-12-26. Branch: `research/wide-window-replay-20261226`, stacked on PR #3620.
Public synthetic prime-field curves only; `docs/ACTIVE.md` untouched. All results are
`[pcc:unverified]`.

## Question

Does increasing the repeated-base table from width 4 to width 8 reduce fresh closed-relation/target
replay work after charging the larger setup? This is a known engineering tradeoff, not a novelty,
asymptotic, wall-time, or sub-rho claim.

## Frozen arms

- **D0W/P8W:** reviewed width-4 baselines from PR #3620.
- **D0X/P8X:** identical producer streams/documents, with width-8 tables
  `[0]P,[1]P,...,[255]P` built once each for G and Q per replay document. Process scalar octets from
  most to least significant, applying eight Jacobian doublings followed by the table entry.

Each document performs **508 table additions** (254 per base) with every operation charged. Other
coefficients use the reviewed binary Jacobian path. Target recovery reuses the G table. No scalar
information beyond public relation coefficients and the recovered candidate is used.

Both modes preserve closed-relation admission: every emitted relation and target is freshly checked,
unclosed partials receive no rank credit, and producer-side partial checks remain mandatory.
Projective infinity is `Z=0`; both use zero inversions.

## Controls and required identities

Differential controls must cover every G/Q scalar on the 12-bit subgroup, zero, infinity, octet and
window boundaries, replay mutation, and target recovery. Require exact verdict parity and zero
inversions in both modes.

D0W/P8W must exactly reproduce reviewed producer, independent replay, and total counters from
analysis SHA-256 `36e7894f7e6852556c100ac328e73d00f3042961f212633d90fcad550adfcd7f`.
D0X/P8X must have byte-identical replay documents and componentwise identical producer work to
D0W/P8W. Record table-construction counts separately. Any producer or verdict mismatch suppresses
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

Primary endpoint: total charged work to rank B+1 and correct target. Compare D0X/D0W and P8X/P8W
on identical admitted cells. Report producer/replay/total work, table setup, inverse count, other
field-op counters, saved work, paired medians/ranges/win-loss counts, exact two-sided sign tests,
and matched aggregate ratios. A lower median and aggregate with exact correctness is a toy
engineering reduction only. Finite fits cannot establish asymptotic or sub-rho behavior.

Archive smoke, raw logs/rows/replay documents/manifests, failures, and analysis under
`gs://clyde-frog/artifacts/wide-window-replay-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent arithmetic, semantic, and measurement review.
Package the result in `isogeny-labs/artifacts` with a scoped verifier.

## Sources checked

- Reviewed width-4 study at `d61018a9cd`, independent audit, and analysis
  `36e7894f7e6852556c100ac328e73d00f3042961f212633d90fcad550adfcd7f`.
- Atlas `LEAD-ICP-prime-ic-constant-engineering`: fixed-window repeated-base engineering and the
  measured batching knee are established; this lane tests only the charged width-8 tradeoff.
- The research-KB CLI had no executable; no prior-art absence is inferred from that tool failure.

## Pre-ladder gate

Run full-subgroup differential controls and a 12-bit four-arm smoke. Independent review must verify
octet decomposition, table setup accounting, infinity semantics, exact counter coverage, and
baseline reproduction before the full 96-cell ladder. Do not infer outcomes from estimates alone.

## Pre-ladder amendment 2026-12-26: actual table additions

Independent review caught that assigning `[1]P` directly is not an addition. Each table therefore
performs 254 actual `jacobian_add` calls for indices 2..255, not 255. The frozen count and
implementation are corrected from 510 to **508 actual additions per document**. This changes only
the reported counter; it does not change field work or the measured smoke regressions. No full-ladder
cell has run.
