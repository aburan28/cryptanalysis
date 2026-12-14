# Resume: cryptanalysis @ research/prime-weak-class-instruments-20261214

## Goal
Answer the frozen question of PR #2883: can any coordinate statistic computed from at most
`T` sampled points separate anomalous, small-trace or supersingular prime-field curves from
ordinary ones with useful power at 16-18 bits, and how does the detectable effect scale with
`T` and `p`? It matters because the lab's structure instruments ("no signal" rows) have
never been calibrated against curves whose ECDLP is actually easy, so their null results have
had no measured dynamic range.

## Lead / hypothesis
`crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-weak-class-instrument-calibration.yaml`
(research-kb `source:cd7d59f24a01b474392467035036f2a1`). Its `next_action` closes the
2026-11-04 round (36 curves per class, `p <= 2^14`, no detection, minimum detectable shift
about 0.13 in `u` at 50% power) and leaves open exactly one step: "a larger-p calibration with
a non-saturated QTT size, and natural weak classes ... at more curves per class". This run is
that step at 16-18 bits with 200 curves per class.
H1 (opens the lead): some instrument separates class `A`/`K1`/`S` from `O` at Holm p < 0.01.
H0 (expected): blind, with the deliverable being the measured sensitivity `delta_min(T, p)`.

## Spec
- Protocol: `research/prime_field_weak_class_instruments_20261214/PROTOCOL.md` (frozen
  2026-12-14 before any measurement; `AMENDMENT-20261214.md` for prime admissibility).
- Predictions: `PREDICTIONS.md` (P1-P7 of the protocol) and the lead brief's P1-P3.
- Seeds: `SEEDS.json`, schema `experiment-seeds/v1`, root
  `037fdf140894c0a88710f3d3d30d19542cd74fc8420080cfe4c271613c6b904a`.
- Frozen panel: `PRIMES.json` (24 primes) and `INSTANCES.json` (3600 curves),
  `panel_digest_sha256 = 514ac280a6213b76482823d2387be15313433a847f86d09172e4a45ca812658f`.
- Implementation: `research/prime_field_weak_class_instruments_20261214/native/weakclass`
  (Rust, zero dependencies): `selftest`, `freeze-primes`, `freeze-curves`, `measure`,
  `analyse` (replay check + post-hoc reading), `rho-reference`.
- Lean: `lean/WeakClassTilt.lean`, `lean/WeakClassPower.lean`, `lean/lean-receipt.json`
  (`lake build`, standard axioms only, 0 sorry).

## State
- Finished. `REPORT.md` carries the decision word (open lead, diagnosed post hoc as a
  subgroup-order artefact), `SOURCES.md` the quoted source lines, `AUC.svg` the AUC-vs-T
  figure. Raw rows `per-curve-readings.jsonl` are in the `isogeny-labs/artifacts` store
  (tracked pointer `.artifacts.json`).
- The first WIP measurement (commit `8a788871c`) paired readings with the wrong instances;
  `measure` was fixed and the four derived tables recomputed (raw rows unchanged).

## Next steps
Only the PR workflow remains if this file is read again: push, `gh pr ready 2883`,
`gh pr merge 2883 --auto --merge`, confirm the merge. Scientific follow-up is the lead
owner's call: a protocol that matches the subgroup order `r` between classes.

## Runs in flight
none.

## Stop and success conditions
As in `PROTOCOL.md` §10; the frozen verdict is `positive` (17 Holm detections, all in class
`A`; A/A clean; positive control passes), which by the lead brief's rule opens the lead.

## Open questions
- Whether the lead wants the `r`-matched re-run recommended in `REPORT.md` §5.
- The MNT embedding-degree cell of the original lead remains outside this frozen question.
- No `PCC-*` id is minted: every number is `[pcc:unverified]`.
