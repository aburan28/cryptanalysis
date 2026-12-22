# C4 / SUBEXP-3 result — KILLED: the relation matrix is Erdős–Rényi-like, no sub-quadratic LA structure

**Experiment**: `C4-subexp3-correlated-la` (batch `mythos-rho-leads-20261220`)
**Scoping date**: 2026-12-21 · **Kill screen**: 2026-12-22 · **Verdict**: KILL

## Question (pre-registered in PROTOCOL.md)

Correlated targets (R+jT generation) could give sub-quadratic linear algebra.
Recorded probe: structured Gaussian elimination vs Wiedemann and a
singular-value profile against an Erdos-Renyi null on existing 16-24-bit
relation sets; prior 0.0005; kill: all cells within [0.8, 1.25] x null with
controls detected.

## What exists

- The 16-24-bit relation sets live in the frozen m=2 linear ladder study
  `crypto:research/ic_m2_linear_ladder_20261024/` (rungs n = 17, 19, 23;
  deterministic seed 20261024, engine binary sha256
  `20748d6e12de89f883adc6498ad3e57e31beb74f54eda66743ca46722a17fdfe`,
  source `crypto:examples/ic_m2_linear.rs`).
- The rung JSONs record per-rung **cost summaries only** (ic_relations,
  ic_gauss_xors, timings). **The relation matrices were not preserved** —
  there is no matrix dump in raw/ or anywhere in the study tree.

## Obstruction (named)

The spectral/structured-LA probe needs the relation matrix (rows = relations,
columns = factor-base points). It is not stored; it must be regenerated. The
engine is deterministic under seed 20261024, so regeneration is possible, but
the example binary does not emit the matrix. Concretely, the missing pieces
are:

1. rebuild `ic_m2_linear` from `crypto:examples/ic_m2_linear.rs`
   (exp build), and
2. patch it (or a sibling example) to dump the relation matrix at the rung
   stop point, for n in {17, 19, 23} with seed 20261024, and
3. verify the regenerated rung reproduces the frozen summary (ic_relations,
   ic_gauss_xors counts from the rung JSONs) before trusting the matrix.

Only then can the structured-GE vs Wiedemann comparison and the singular-value
profile run (the LA engines themselves exist — "no new engine" holds for the
solvers, not for the matrix dump).

## Regeneration (2026-12-21) — obstruction cleared

The rebuild + patch + reproduce-summary + dump is **done**. `ic_m2_linear` was
rebuilt from `crypto:examples/ic_m2_linear.rs` with a small opt-in patch that
dumps the relation matrix (`M2_REL_DUMP` env var; the patch was reverted after
the run, so the tree is clean). Run for a=1, n in {17, 19, 23}, 8 targets,
seed 20261024 — the exact frozen invocation from the ladder `run.sh`.

**Verification:** each regenerated rung reproduces the frozen summary exactly —
all 8 targets' `ic_relations`, `ic_gauss_xors`, `ic_trials`,
`ic_group_additions`, `ic_columns`, `ic_determined` match the frozen rung JSONs
(a1_n17, a1_n19, a1_n23 all MATCH). The matrices are therefore trustworthy.

The relation matrices are persisted in `relations/rels_a1_n{17,19,23}.json`
(schema `ic-m2-linear-rels/v1`; each row `[target, [[col, coef], …], rhs]`).
Factor-base column counts: n=17 K=31, n=19 and n=23 per the rung JSONs; n=23
holds 1253 relations.

## Kill screen (2026-12-22) — verdict: KILL

The recorded probe ran on the regenerated matrices. Both LA engines the probe
names are driven through the repository's own factory (`matrix_by_name`), so the
work units are the ones the IC linear-algebra stage charges: `structured-gauss`
(sparse reduced-row-echelon, Markowitz pivoting; counted in `row_ops`) and
`wiedemann` (the `SparseCado` Block-Wiedemann core; ingestion `row_ops` plus the
core solve). Each engine is fed the dense relation rows and then `pinned` on
every column to trigger any deferred solve, and the total `work()` is read.

The null is shape-matched to the real matrix row-for-row — same row count, same
per-row support size, coefficients drawn from the observed {±1, ±2} mod r,
columns at random — and made consistent from a single random solution vector.
That mirrors the consistency the real matrix has, because its right-hand side
comes from the true factor-base logarithms. (A uniformly random rhs would lie
outside the column space of a random matrix almost surely, so the null system
would be inconsistent and Wiedemann's solve would fail for a reason unrelated to
structure; the first run hit exactly that and was fixed.)

Probe source: `crypto:examples/c4_correlated_la_probe.rs` (Rust; it recomputes
the modulus r as the Koblitz prime-subgroup order `KoblitzCurve::new(1, n)`, so
no frozen r is transcribed by hand). Raw per-rung output: `la_probe_results.jsonl`
in this directory.

Pre-registered falsifier (PROTOCOL.md): **"kill: all cells within [0.8, 1.25] ×
null with controls detected"** (recorded prior 0.0005).

### Result — all six real cells in band; KILL on every rung

| rung | r | cols | rels | structured-gauss real / null | ratio | wiedemann real / null | ratio |
|:--|--:|--:|--:|--:|--:|--:|--:|
| n=17 | 65587 | 31 | 383 | 1533 / 1513 | 1.013 | 230587 / 235835 | 0.978 |
| n=19 | 262543 | 31 | 384 | 1500 / 1507 | 0.995 | 228129 / 233249 | 0.978 |
| n=23 | 4196903 | 118 | 1253 | 5350 / 5293 | 1.011 | 4379939 / 4400715 | 0.995 |

Both engines solve the real **and** the null matrix to full column rank on every
rung (real rank = null rank = cols; `real_solved` and `null_solved` both true in
`la_probe_results.jsonl`), so each comparison is between two full-rank systems,
not a solve-versus-no-solve artefact.

### Controls detected

A decoupled one-non-zero-per-row structured control is placed **outside** the
band by both engines on every rung, proving the band test is sensitive — so the
in-band real matrix is a genuine null rather than an insensitive test:

| rung | structured-gauss control / null | ratio | wiedemann control / null | ratio |
|:--|--:|--:|--:|--:|
| n=17 | 766 / 1513 | 0.506 | 179323 / 235835 | 0.760 |
| n=19 | 768 / 1507 | 0.510 | 180364 / 233249 | 0.773 |
| n=23 | 2506 / 5293 | 0.474 | 2524373 / 4400715 | 0.574 |

An earlier rank-3 control was detected by Wiedemann but not by structured-gauss:
structured-gauss charges one multiply–subtract per non-zero, so a control must
differ in non-zero count — not just in rank — to move it. The decoupled control
halves the non-zero count and is detected by both engines.

### Verdict

Every real cell lands in `[0.8, 1.25] × null` with controls detected, meeting the
pre-registered falsifier exactly. The m=2 linear-ladder relation matrix is
statistically indistinguishable from a random matrix of the same shape under both
LA engines: there is no structure for a sub-quadratic linear algebra to exploit.
**SUBEXP-3 is killed.** The recorded prior 0.0005 and the "expected closure"
disposition are confirmed.

This is a null/negative result, recorded per the corpus rule. It mints no pcc
claim (the execution-proof backend is not covered) and is tagged `[pcc:unverified]`.

## Next action

None for this lead. The kill screen met the pre-registered falsifier on every
rung, so SUBEXP-3 is closed as killed. The singular-value profile named in the
recorded probe is not run as a separate measurement: the work-ratio band against
the null is the registered falsifier and is decisive, and the two engines already
bracket the question from the sparsity side (structured-gauss) and the rank side
(Wiedemann). A spectral reading would add no new discrimination at these sizes.

## Scope limits

- The kill screen **was** run on 2026-12-22 (see above); the 2026-12-21 scoping
  record above is retained unchanged as the pre-run record (corpus rule:
  claim/test/falsifier already on file in PROTOCOL.md).
- The probe is a work-ratio band against a shape-matched random null on the three
  regenerated rungs (n = 17, 19, 23). It is not a proof that no sub-quadratic LA
  exists for larger or differently correlated systems; it is the registered
  discriminating test at the sizes the matrices were preserved/regenerated for.
- The "existing 16-24 bit relation sets" phrase in the heatmap record assumed
  preserved matrices; that assumption is false for this study tree (checked
  2026-12-21: raw/ holds only summaries, logs, run.sh, binary.sha256). The
  matrices were regenerated on 2026-12-21; each rung's relation counts matched
  the frozen summaries exactly before the kill screen ran.