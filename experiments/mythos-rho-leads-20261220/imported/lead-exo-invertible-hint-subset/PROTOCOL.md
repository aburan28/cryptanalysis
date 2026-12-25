# LEAD-EXO-invertible-hint-subset — invertible hint subset: paper unread

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: open_next_step)
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W4 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Dense, cheaply recognizable and cheaply invertible subsets of E(F_p).

## Why this verdict (as recorded)

Atlas: first read the Lange-Winterhof theorem statements, zero compute so far (crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md). Sweep toy: RANSAC low-degree (d<=3) agreement with the half-log graph shows z -0.93, 0.18, 0.01 vs null, planted 25% recovered (104 of 414) (research/lead_sweep_20261110/LEAD-EXO-invertible-hint-subset/RESULT.md); null result at p~10^3 says nothing asymptotic.

## Cheapest next test (as recorded)

Read Lange-Winterhof COCOON 2002 LNCS 2387 and record the theorem; desk.

## Exponent delta / distance to rho (as recorded)

unknown / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-EXO-invertible-hint-subset/RESULT.md
- research-kb MCP and ecdb not available in this container (grep only)

## Notes (as recorded)

Blocked on a missing paper; RESULT.json 'arms' is empty so per-arm data is not dumped.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: blocked; reason: Blocked pending the Lange-Winterhof statements is accurate; the RANSAC null at p~10^3 says nothing asymptotic. Expect closure (L-W are lower bounds, recalled).

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
