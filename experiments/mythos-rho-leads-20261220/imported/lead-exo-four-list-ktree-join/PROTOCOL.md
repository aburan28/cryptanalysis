# LEAD-EXO-four-list-ktree-join — four-list join: O2 kernel unseen

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `blocked`; recorded disposition: open_next_step)
**Tier**: adjacent (blocked) — imported live record; not curated by mythos-run-rho
**Column**: ORACLE · **Evidence strength**: none ·
**pcc**: unverified · **worker**: W4 ·
**PR**: None (None)
**Converted**: 2026-12-20
**Status**: `blocked` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

Wagner k-tree / four-list joins with cheap sum-compatible filters on the Semaev agreement kernel O2.

## Why this verdict (as recorded)

Atlas next step: measure the relative bucket variance W of the O2 agreement kernel (H-ECDLP-2ade73), whose definition is in the vaulted atlas (crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md). The sweep toy used x mod B as a stand-in: r_p 0.958..1.219, null slope -0.481, but it is not a sum-compatible filter so it does not test the lead (research/lead_sweep_20261110/LEAD-EXO-four-list-ktree-join/RESULT.md).

## Cheapest next test (as recorded)

Obtain the O2 kernel definition from the vaulted atlas, then measure W at p ~2^20.

## Exponent delta / distance to rho (as recorded)

unknown / not quantified

## Sources checked (as recorded)

- crypto:research/prime_field_lead_assessment_20261107/atlas_survey.md
- crypto:research/lead_sweep_20261110/leads.json
- crypto:research/lead_sweep_20261110/LEAD-EXO-four-list-ktree-join/RESULT.md
- research-kb MCP and ecdb not available in this container (grep only)

## Notes (as recorded)

Bucket-averaged barrier for sum-compatible and character filters is recorded in the atlas; unverified here.

## Redteam (as recorded)

redteam reviewed: True; change: False; prior verdict: blocked; reason: Blocked on the vaulted O2 kernel definition with evidence none is accurate; the x mod B stand-in does not test the lead (RESULT.md).

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
