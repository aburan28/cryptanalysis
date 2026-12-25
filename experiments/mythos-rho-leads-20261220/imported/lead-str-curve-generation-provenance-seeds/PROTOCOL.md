# LEAD-STR-curve-generation-provenance-seeds — Curve generation provenance / seeds

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: exhausted_at_scale)
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: measured ·
**pcc**: unverified · **worker**: W3 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

A manipulated generation of standard prime curves (NIST seeds, Brainpool, BN) hides a weak class.

## Why this verdict (as recorded)

All ten NIST prime seeds explained; 21 public weak-class screens null; a hidden class would need density >= ~2^-30 and stay invisible to those screens (survey line 54). Sweep toy at 221 s: public screens are blind to an independent hidden class, positive control fails 150/150 on the planted class (RESULT.md). Revisit only if historical generator code or logs are recovered (atlas reopen rule), a resource that cannot be produced here.

## Cheapest next test (as recorded)

Recover historical generator code/logs or a new publicly testable weakness, no compute cell applies.

## Exponent delta / distance to rho (as recorded)

not applicable (provenance, not an algorithm) / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-STR-curve-generation-provenance-seeds/RESULT.md
- not available: research-kb MCP, ecdb (grep used)

## Notes (as recorded)

A clean screen bounds only visible weaknesses. Scale numbers second-hand via survey. research-kb MCP and ecdb not available in this container (grep only); atlas YAML vault-encrypted, so atlas text read only through the 2026-11-07 survey. Sweep RESULT.md files are single stdlib toy runs by subagents (research/lead_sweep_20261110/SWEEP_REPORT.md says weak evidence, triage only).

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: blocked; reason: Blocked on unrecoverable historical generator records is accurate (atlas_survey.md line 152, exhausted_at_scale); BARRIER column right. Not an IC mechanism; no change.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
