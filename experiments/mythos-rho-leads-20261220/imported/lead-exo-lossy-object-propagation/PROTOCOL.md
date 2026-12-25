# LEAD-EXO-lossy-object-propagation — lossy objects: signal fades by 2^20

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: open_next_step)
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W4 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Lossy tracked objects (coordinate projections) propagated through scalar multiplication, rigidity and belief propagation.

## Why this verdict (as recorded)

One-step doubling dependence: max z=16.9 at 16 bits, all 9 cells at 16 bits z>4, 1 at 18 bits, none at 20 or 22 bits (z -2.1..2.1) (research/lead_sweep_20261110/LEAD-EXO-lossy-object-propagation/RESULT.md). The atlas next step is the disjoint projection panel of IDEA-20260817-84755b in the probabilistic regime, whose definition is vaulted (crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md).

## Cheapest next test (as recorded)

Run the real projection panel at 2^22 with multi-step chains; needs the vaulted idea record.

## Exponent delta / distance to rho (as recorded)

unknown / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-EXO-lossy-object-propagation/RESULT.md
- research-kb MCP and ecdb not available in this container (grep only)

## Notes (as recorded)

run.py verdict 'falsified' applies the preregistered rule literally; the decay with size suggests a small-p artifact (hypothesis, untested). Blocked on the panel definition.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: blocked; reason: Blocked on the vaulted IDEA-20260817-84755b panel is accurate; the toy dependence vanishes by 20 bits (RESULT.md), which already leans closed.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
