# LEAD-STR-automorphism-quotient-rho — Rho on E/Aut

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: closed_known)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: measured ·
**pcc**: unverified · **worker**: W3 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Rho on the quotient by negation and CM automorphisms.

## Why this verdict (as recorded)

Constant sqrt|Aut| is achieved and not exceeded; the matched negation rho already includes it, so it is baseline accounting, not an improvement over IC (survey line 54; negation re-measure raised the rho reference, crypto:research/negation_remeasure_20261113/RESULTS.md). Sweep run was inconclusive: positive control tripped by a real-vs-ideal k=1 baseline mismatch, ratios sit at or near 1/sqrt(k) (RESULT.md).

## Cheapest next test (as recorded)

Reopen only with canonicalisation cost kappa < 1 group operation (atlas rule); none known.

## Exponent delta / distance to rho (as recorded)

0 (ceiling sqrt|Aut|: sqrt2 / sqrt4 / sqrt6, already in the matched rho) / ratio-to-ceiling 1.0043 (j=0), 1.0442 (j=1728), p=100057, 20 seeds (EV-ENDO-10109d, via survey)

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/negation_remeasure_20261113/RESULTS.md
- crypto:research/lead_sweep_20261110/LEAD-STR-automorphism-quotient-rho/RESULT.md
- not available: research-kb MCP, ecdb (grep used)

## Notes (as recorded)

Agrees with closed_known. research-kb MCP and ecdb not available in this container (grep only); atlas YAML vault-encrypted, so atlas text read only through the 2026-11-07 survey. Sweep RESULT.md files are single stdlib toy runs by subagents (research/lead_sweep_20261110/SWEEP_REPORT.md says weak evidence, triage only).

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
