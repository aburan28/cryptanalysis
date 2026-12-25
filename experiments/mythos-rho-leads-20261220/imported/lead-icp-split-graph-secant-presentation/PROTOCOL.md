# LEAD-ICP-split-graph-secant-presentation — split-graph / secant presentation

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: open_next_step)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: desk ·
**pcc**: unverified · **worker**: W1 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Use a split-graph secant presentation of the Semaev system so first-vanishing degree is d+1 instead of 2d+1 for the same base.

## Why this verdict (as recorded)

Survey: degree d+1 vs 2d+1 is real on F83/F101/F127 panels but the complete toy candidate used more rows than its own dense presentation (/home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md, item 4). Coverage proxy: graph base matches random (max |z|=1.76; positive control |z|>=105) (/home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-split-graph-secant-presentation/RESULT.md), which says nothing about degree or extraction. Decisive piece (native FGLM / triangular extractor plus 3-cell prospective panel) not done. Leaning closure, but evidence does not decide.

## Cheapest next test (as recorded)

Implement the native triangular-factorization extractor and run the 3-cell prospective panel against the dense presentation on a local 4-core host, all work charged.

## Exponent delta / distance to rho (as recorded)

unknown (degree d+1 vs 2d+1 is a presentation constant; no complete-cost gain shown) / not quantified

## Sources checked (as recorded)

- /home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md
- /home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-split-graph-secant-presentation/RESULT.md
- /home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-split-graph-secant-presentation/PROTOCOL.md
- /home/user/crypto/research/lead_sweep_20261110/leads.json
- research-kb MCP and ecdb not available in this container; grep only

## Notes (as recorded)

Atlas row has empty title in leads.json; title taken from the survey. low_x control |z|=3.13 on one curve noted by the sweep.

## Redteam (as recorded)

redteam reviewed: True; change: True; prior verdict: open; reason: The lever is a first-vanishing degree d+1 vs 2d+1 at fixed low graph degree d (3-5), which is p-independent, so at most a constant, the same argument that closes CL-A9/BKK (/home/user/crypto/research/prime_field_ic_closure_20261112/closure-ledger.md row A9). The atlas itself says 'lower degree alone is not enough' and the complete toy used more rows than its own dense presentation (/home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md line 18); base yield is conserved for every base (atlas line 139, KN-FIND-007). The prospective panel can only move a constant.

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
