# LEAD-EXO-weak-class-instrument-calibration — weak-class: instruments blind

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `open`; recorded disposition: open_next_step)
**Tier**: live (open) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W4 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `open` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Calibrate statistical instruments against anomalous / small-embedding-degree weak classes.

## Why this verdict (as recorded)

No instrument detects anomalous or small-k curves at 36 per class, p<=2^14 (min detectable ~0.13 in u at 50% power) (crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md); sweep toy AUC 0.518 and 0.368 (p=0.824, 0.060) with planted control AUC 1.0 (research/lead_sweep_20261110/LEAD-EXO-weak-class-instrument-calibration/RESULT.md). It weakens every toy null in this corpus (quadratic phase, character sum) rather than testing a mechanism.

## Cheapest next test (as recorded)

Repeat with 200 per class at p ~2^16..2^18 on local CPU.

## Exponent delta / distance to rho (as recorded)

n/a (methodology) / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-EXO-weak-class-instrument-calibration/RESULT.md
- research-kb MCP and ecdb not available in this container (grep only)

## Notes (as recorded)

Methodological caveat for all null verdicts at toy size.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: open; reason: Open BARRIER control is right; it bounds the power of every null in the corpus rather than testing a mechanism.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
