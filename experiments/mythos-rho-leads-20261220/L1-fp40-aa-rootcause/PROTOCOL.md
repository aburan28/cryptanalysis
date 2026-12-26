# LEDGER open item — fp40 A/A: isolate the systematic rho per-copy effect

**Lead**: `LEDGER.md` Open items, first bullet (`mythos-run-rho/LEDGER.md` §R4 + Open items)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open` — root cause unresolved; fp40 cold row stays unresolved

## Claim

The rho A/A panel re-runs the same seed, so per-pair work is identical by construction
(64/64 identical-work pairs in each session), yet the second invocation is consistently
faster (pooled ratio 0.9255, permutation p = 0.004). Session-dependent magnitude with a
consistent direction is the signature of warm-up state (allocator/page-cache reuse or
frequency ramp), not an implementation asymmetry. Mechanism not certified.

## Cheapest discriminating test

Isolate the candidate factors in turn (allocation/pre-touch, frequency, DP storage), then
run the admission path pinned. Same-host replicates are NOT the fix: they tighten
within-session estimates without identifying the factor.

## Pre-registered falsifier

If the effect persists under pinned frequency governor + pre-touched allocations, the
warm-up hypothesis is wrong and the implementation-asymmetry branch reopens.

## Cost and hardware

One host; the admission path needs the IsoLab EKS admission protocol (frozen
blocked-bsgs-rho-wall/v1, fp24 cell: one cold target, full table charged).

## Launch

1. Reproduce the A/A receipt: `mythos-run-rho/aa_repl.py fp40` and `aa_null.py fp40`
   (verifiers copied reference: `mythos-run-rho/`).
2. Factor-isolation panel: pre-touch vs not, pinned vs unpinned, governor noted.
3. Admission session per PROTOCOL.md section 7.

## Artifacts and evidence

- `mythos-run-rho/LEDGER.md` §R4 (full correction history); §Environment notes.
- Raw: `research/blocked_bsgs_rho_wall_20261126/raw/{cold,aa}.jsonl` (+ session 1-4 files).
- Verifiers: `mythos-run-rho/{rho_gate.py,wall_report.py,aa_repl.py,aa_null.py}`.
