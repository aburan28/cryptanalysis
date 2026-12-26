# LEAD-ICP-full-width-arity-grid — 50-63 bit arity grid m=2..8

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: open_blocked)
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: BARRIER · **Evidence strength**: toy ·
**pcc**: unverified · **worker**: W2 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Run complete-solve index calculus at m=2..8 on 50-63 bit prime-coset/small-x bases to measure the arity ladder.

## Why this verdict (as recorded)

Atlas survey (item 15, line 29) records blocked on launcher admission and RSS monitor repair; no mathematical obstruction. The newest repo mention (research/leads_20261112/README.md line 178) names M1 as the nearest measured arity row at m=3. The sweep toy (lead_sweep_20261110/LEAD-ICP-full-width-arity-grid/RESULT.md) only checks sumset coverage of small-x bases against random sets (max deviation 2.6% at p=65521 m=3, z up to 2.75, below the 5% threshold). Real 63-bit panel H-ICPERF-05021b is not run.

## Cheapest next test (as recorded)

Run the approved 63-bit three-base m=2..8 panel (H-ICPERF-05021b) via isolab-eks after RSS monitor repair.

## Exponent delta / distance to rho (as recorded)

0 (measures, does not beat; survey: 'generic model predicts the gap widens') / not quantified

## Sources checked (as recorded)

- crypto:research/lead_sweep_20261110/LEAD-ICP-full-width-arity-grid/RESULT.md
- crypto:research/leads_20261112/README.md
- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- research-kb MCP and ecdb NOT available in this container; grep used instead

## Notes (as recorded)

Toy shows a mild same-sign positive z (1.9-2.7) at p=65521, the only hint of non-genericity; n=3 curves cannot decide.

## Redteam (as recorded)

redteam reviewed: True; change: True; prior verdict: blocked; reason: Blocked on launcher admission is accurate, but column FB is wrong: the panel measures the generic arity ladder and the atlas says 'measures rather than beats; generic model predicts the gap widens' (atlas_survey.md line 96). It is a control/measurement (BARRIER), not a factor-base family with an exponent upside.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
