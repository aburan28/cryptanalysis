# LEAD-STR-class-representative-ic-selection — Isogenous model with cheapest IC

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: open_next_step)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: TRANSFER · **Evidence strength**: measured ·
**pcc**: unverified · **worker**: W3 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Pick the floor/crater isogenous curve or isomorphic model that minimises charged IC cost.

## Why this verdict (as recorded)

Volcano floor/crater yield 0.942 [0.928,0.956], S 1.045 [1.023,1.067] at 24 bits; closure degree 5.8-7.2% (survey line 51, lane_P_prime.md line 300). Mean yield is class-invariant, and floor/crater IC 0.975 / 1.127 shows no separation (survey D3). Sweep toy flagged 'falsified' on a marginal exceedance (S_obs 0.2895 vs null q99 0.2861, 20 reps) and the session log reads it as an artefact (crypto:docs/session-logs/2026-11-10.md line 1070).

## Cheapest next test (as recorded)

Three-arm preregistered ecbench study (floor / crater with transport charged / best-of-K isomorphic models) at 24-32 prime bits, l=2 depth 3, isolab-eks x86.

## Exponent delta / distance to rho (as recorded)

0 (~4% S constant; model effect tau 7.2%) / IC/matched rho 17x-170x remaining (v2.1, via survey line 51)

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/leads_20261112/lanes/lane_P_prime.md
- crypto:docs/session-logs/2026-11-10.md
- crypto:research/lead_sweep_20261110/LEAD-STR-class-representative-ic-selection/RESULT.md
- not available: research-kb MCP, ecdb (grep used)

## Notes (as recorded)

Constant factor at most, and below matched-rho gap by 1-2 orders. Evidence second-hand via survey. research-kb MCP and ecdb not available in this container (grep only); atlas YAML vault-encrypted, so atlas text read only through the 2026-11-07 survey. Sweep RESULT.md files are single stdlib toy runs by subagents (research/lead_sweep_20261110/SWEEP_REPORT.md says weak evidence, triage only).

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
