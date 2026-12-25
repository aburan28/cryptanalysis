# LEAD-ICP-prime-ic-constant-engineering — IC constant-factor engineering

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `engineering`; recorded disposition: open_next_step)
**Tier**: adjacent (engineering) — imported live record; not curated by mythos-run-rho
**Column**: ENG · **Evidence strength**: measured ·
**pcc**: unverified · **worker**: W1 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `engineering` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Native arithmetic, batching, blocked pair-table, generator, LA filter and planner lower the constant of prime-field IC.

## Why this verdict (as recorded)

Only lead with a measured improvement over the in-repo IC baseline: 20-bit holdout 0.818 [0.773,0.866], second-host replay 0.836 [0.806,0.866] over 240 pairs, all 1,008 records reproduced (/home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md, item 9; no claims/*.json record, progress-fidelity unqualified). Counted batching ratios 0.754/0.470/0.272 at c=5/10/20 are analytic by construction (/home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-prime-ic-constant-engineering/RESULT.md). Exponent unchanged, gap to rho remains.

## Cheapest next test (as recorded)

Resolve N>45 at 20 bits (PR #2823) and file a pcc claim for the holdout; isolab-eks, small cell.

## Exponent delta / distance to rho (as recorded)

0 (field-size-independent constant, spread 0.0 across cells) / single-target: gap 9.47x -> 7.75x [6.92,8.70] at N=32->45, 20-bit (research/prime_ic_leads_20261110/README.md s1); Table B 5.47x-13.5x (survey). Multi-target holdout: IC 6-16% dearer at h=0, 20-29% cheaper at h=1 (research/mt_fieldops_v5_20261112/RESULTS.md)

## Sources checked (as recorded)

- /home/user/crypto/research/prime_field_lead_assessment_20261107/atlas_survey.md
- /home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-prime-ic-constant-engineering/RESULT.md
- /home/user/crypto/research/lead_sweep_20261110/LEAD-ICP-prime-ic-constant-engineering/PROTOCOL.md
- /home/user/crypto/research/lead_sweep_20261110/leads.json
- research-kb MCP and ecdb not available in this container; grep only
- /home/user/crypto/research/mt_fieldops_v5_20261112/RESULTS.md
- /home/user/crypto/research/prime_ic_leads_20261110/README.md

## Notes (as recorded)

Holdout figures are survey-quoted and not independently re-read; atlas says no pcc record, so they are unverified assertions. The 11-10 toy verdict 'inconclusive' is wall-clock noise only. Validation gate (VALIDATION.json) not checked.

## Redteam (as recorded)

redteam: none recorded

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
